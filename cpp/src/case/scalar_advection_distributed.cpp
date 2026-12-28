#include "case/scalar_advection_drivers.hpp"

#include <stdexcept>

#ifdef WASL_ENABLE_MPI

#include <cstddef>
#include <cstdint>
#include <vector>

#include <mpi.h>

#include "case/boundary_resolution.hpp"
#include "case/distributed_case.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/line_exterior.hpp"
#include "wasl/case/initial_state.hpp"
#include "wasl/case/scalar_coefficient_layout.hpp"
#include "wasl/case/scalar_diagnostics.hpp"
#include "wasl/communication/host_staged_mpi.hpp"
#include "wasl/dg/scalar_advection/line_residual.hpp"
#include "wasl/mesh/prepared/mesh_from_prepared.hpp"
#include "wasl/time/cfl_timestep.hpp"

namespace wasl {

// Rank-local periodic 1D scalar advection on exactly two ranks.
//
// Each rank owns a contiguous block and imports its face-adjacent ghosts plus
// the periodic endpoint ghost across the domain. Local arrays hold owned
// elements, then ghosts, and ghosts are refreshed at every SSP-RK3 stage.
SimulationSummary run_distributed_line_scalar_advection(const ScalarAdvectionCase &config,
                                                        const CaseMesh &mesh) {
  if (!all_periodic(config.boundaries))
    throw std::runtime_error("simulation: MPI scalar-advection boundaries must be periodic");
  ensure_mpi_initialized();
  require_two_ranks("simulation: MPI scalar-advection driver");

  const int order = config.polynomial_order;
  const ScalarAdvection equation{config.wavespeed};
  const auto mode_count = line_mode_count(order);
  const auto global = line_mesh_from_prepared(mesh.prepared);
  resolve_line_boundaries(mesh.prepared, global, config.boundaries);
  const auto decomposition =
      decompose_mesh(mesh.prepared, global, periodic_links(global), world_rank(), world_size());
  const auto &local = decomposition.local;
  const auto owned_mesh = owned_elements(decomposition);
  const auto owned_count = local.owned_count;
  const auto first = static_cast<std::size_t>(local.global_to_local.at(0));
  const auto last = static_cast<std::size_t>(
      local.global_to_local.at(static_cast<std::int32_t>(global.num_elements() - 1)));

  // Boundary faces of the local mesh take the periodic neighbor's trace.
  const auto exterior = make_line_exterior(
      local.mesh, order, [&](const std::vector<double> &stage, const LineFace &face) {
        return face.outward_normal < 0.0 ? line_element_trace(stage, last, order, 1.0)
                                         : line_element_trace(stage, first, order, -1.0);
      });
  HostStagedHaloExchange exchange(MPI_COMM_WORLD, decomposition.schedule,
                                  scalar_halo_layout(mode_count), local.global_to_local);
  const ResidualFunction residual = [&](std::vector<double> &stage, std::vector<double> &rhs) {
    exchange.start(stage.data());
    exchange.finish(stage.data());
    const auto traces = exterior(stage);
    scalar_advection_residual(local.mesh, equation, order, stage.data(), traces.data(), rhs.data());
  };
  const auto cfl_step = advection_cfl_timestep(global, equation, order, config.cfl);

  CaseModel model;
  model.variable_count = 1;
  model.mode_count = mode_count;
  model.initial_state = [&] { return initial_coefficients(local.mesh, config); };
  model.from_checkpoint = [&](const CaseModel::State &stored) {
    auto state = solver_coefficients(stored, owned_count, mode_count);
    state.resize(local.mesh.num_elements() * mode_count, 0.0);
    return state;
  };
  // U[element][mode] keeps owned elements in front, so the leading entries are
  // exactly the owned state.
  model.to_checkpoint = [&](const CaseModel::State &state) {
    const std::vector<double> owned(
        state.begin(), state.begin() + static_cast<std::ptrdiff_t>(owned_count * mode_count));
    return checkpoint_coefficients(owned, owned_count, mode_count);
  };
  model.mass = [&](const CaseModel::State &state) {
    return world_sum(scalar_mass(owned_mesh, state, mode_count));
  };
  model.cell_averages = [&](const CaseModel::State &state) {
    return scalar_cell_averages(state, owned_count, mode_count);
  };
  model.stable_time_step = [cfl_step](const CaseModel::State &) { return cfl_step; };
  model.advance = [&](double time_step, CaseModel::State &state, SspRk3Workspace &workspace) {
    ssp_rk3_step(time_step, residual, state, workspace);
  };
  return run_case(config.files, config.run, mesh.path,
                  case_share(decomposition, global.num_elements()), model);
}

} // namespace wasl

#else

namespace wasl {

SimulationSummary run_distributed_line_scalar_advection(const ScalarAdvectionCase &,
                                                        const CaseMesh &) {
  throw std::runtime_error("simulation: bridge was built without MPI support");
}

} // namespace wasl

#endif
