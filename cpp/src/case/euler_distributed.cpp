#include "case/euler_drivers.hpp"

#include <stdexcept>

#ifdef WASL_ENABLE_MPI

#include <algorithm>
#include <cstddef>
#include <vector>

#include <mpi.h>

#include "case/boundary_resolution.hpp"
#include "case/distributed_case.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/periodic_triangle_trace.hpp"
#include "wasl/case/euler_diagnostics.hpp"
#include "wasl/case/initial_state.hpp"
#include "wasl/communication/host_staged_mpi.hpp"
#include "wasl/dg/euler/triangle_residual.hpp"
#include "wasl/flux/hllc.hpp"
#include "wasl/mesh/prepared/mesh_from_prepared.hpp"
#include "wasl/time/cfl_timestep.hpp"

namespace wasl {
namespace {

// U[variable][mode][element] resized along its element axis. Shrinking drops
// the ghosts behind the owned elements; growing leaves new entries zero.
std::vector<double> resize_elements(const std::vector<double> &source, std::size_t source_count,
                                    std::size_t target_count) {
  const auto component_count = source.size() / source_count;
  const auto copied = std::min(source_count, target_count);
  std::vector<double> target(component_count * target_count, 0.0);
  for (std::size_t component = 0; component < component_count; ++component)
    for (std::size_t element = 0; element < copied; ++element)
      target[component * target_count + element] = source[component * source_count + element];
  return target;
}

} // namespace

// Rank-local periodic 2D Euler on exactly two ranks.
//
// Local arrays hold owned elements, then ghosts. Ghosts are refreshed before
// every residual and, because the limiter reads its neighbors' unlimited
// polynomials, once more before every limiting pass. One ghost layer serves
// both, and owned elements see the same operands in the same order as in a
// serial run.
SimulationSummary run_distributed_triangle_euler(const EulerCase &config, const CaseMesh &mesh) {
  if (!all_periodic(config.boundaries))
    throw std::runtime_error("simulation: MPI Euler boundaries must be periodic");
  resolve_triangle_boundaries(mesh.prepared, config.boundaries);
  ensure_mpi_initialized();
  require_two_ranks("simulation: MPI Euler driver");

  const int order = config.polynomial_order;
  const Euler equation{config.heat_capacity_ratio};
  const auto global = triangle_mesh_from_prepared(mesh.prepared);
  const auto global_trace = periodic_triangle_trace(global, order);
  const auto decomposition = decompose_mesh(
      mesh.prepared, global, periodic_links(global, global_trace), world_rank(), world_size());
  const auto &local = decomposition.local;
  const auto trace = rank_local_trace(global_trace, local);
  const auto owned_mesh = owned_elements(decomposition);
  const auto local_count = local.mesh.num_elements();
  const auto owned_count = local.owned_count;
  const ModalLayout layout{triangle_mode_count(order), local_count};
  const auto altitude = minimum_altitude(global);

  HostStagedHaloExchange exchange(MPI_COMM_WORLD, decomposition.schedule, euler_halo_layout(layout),
                                  local.global_to_local);
  const auto refresh_ghosts = [&](std::vector<double> &state) {
    exchange.start(state.data());
    exchange.finish(state.data());
  };
  const auto stencil = make_euler_limiter_stencil(local.mesh, order, trace);
  const auto limit_local = euler_stage_limiter(config, equation, stencil);
  const StateFunction limit = [&](std::vector<double> &state) {
    if (!config.limiting)
      return;
    refresh_ghosts(state);
    run_collectively(world_agree, [&] { limit_local(state); });
  };
  const ResidualFunction residual = [&](std::vector<double> &stage, std::vector<double> &rhs) {
    refresh_ghosts(stage);
    const auto exterior = periodic_triangle_euler_exterior(
        trace, stage, local_count, layout.mode_count, local.mesh.faces.size());
    euler_triangle_residual(local.mesh, equation, hllc_flux, order, stage.data(), exterior.data(),
                            rhs.data());
  };

  CaseModel model;
  model.variable_count = Euler::variable_count;
  model.mode_count = layout.mode_count;
  model.to_checkpoint = [&](const CaseModel::State &state) {
    return resize_elements(state, local_count, owned_count);
  };
  model.from_checkpoint = [&](const CaseModel::State &stored) {
    return resize_elements(stored, owned_count, local_count);
  };
  model.initial_state = [&] {
    auto state = initial_coefficients(local.mesh, config, equation);
    limit(state);
    return state;
  };
  model.mass = [&](const CaseModel::State &state) {
    return world_sum(euler_density_mass(owned_mesh, model.to_checkpoint(state)));
  };
  model.cell_averages = [&](const CaseModel::State &state) {
    return euler_averages(model.to_checkpoint(state), owned_count, layout.mode_count);
  };
  model.stable_time_step = [&](const CaseModel::State &state) {
    double speed = 0.0;
    run_collectively(world_agree, [&] {
      speed = euler_maximum_speed(equation, model.to_checkpoint(state), owned_count,
                                  layout.mode_count, 2);
    });
    return euler_cfl_limit(altitude, world_max(speed), order, config.cfl);
  };
  model.advance = [&](double time_step, CaseModel::State &state, SspRk3Workspace &workspace) {
    ssp_rk3_step(time_step, residual, limit, state, workspace);
  };
  return run_case(config.files, config.run, mesh.path,
                  case_share(decomposition, global.num_elements()), model);
}

} // namespace wasl

#else

namespace wasl {

SimulationSummary run_distributed_triangle_euler(const EulerCase &, const CaseMesh &) {
  throw std::runtime_error("simulation: bridge was built without MPI support");
}

} // namespace wasl

#endif
