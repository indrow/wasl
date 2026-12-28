#include "case/euler_drivers.hpp"

#include "case/boundary_resolution.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/periodic_triangle_trace.hpp"
#include "wasl/boundaries/triangle_euler_exterior.hpp"
#include "wasl/case/initial_state.hpp"
#include "wasl/dg/euler/triangle_residual.hpp"
#include "wasl/flux/hllc.hpp"
#include "wasl/mesh/prepared/mesh_from_prepared.hpp"
#include "wasl/time/cfl_timestep.hpp"

namespace wasl {

SimulationSummary run_triangle_euler(const EulerCase &config, const CaseMesh &mesh) {
  const auto conditions = resolve_triangle_boundaries(mesh.prepared, config.boundaries);
  const bool periodic = all_periodic(config.boundaries);
  const auto triangles = triangle_mesh_from_prepared(mesh.prepared);
  const Euler equation{config.heat_capacity_ratio};
  const auto mode_count = triangle_mode_count(config.polynomial_order);
  const auto trace = periodic ? periodic_triangle_trace(triangles, config.polynomial_order)
                              : PeriodicTriangleTrace{};
  const auto stencil = make_euler_limiter_stencil(triangles, config.polynomial_order, trace);
  const auto limit = euler_stage_limiter(config, equation, stencil);
  const ResidualFunction residual = [&](std::vector<double> &stage, std::vector<double> &rhs) {
    const auto exterior =
        periodic ? periodic_triangle_euler_exterior(trace, stage, triangles.num_elements(),
                                                    mode_count, triangles.faces.size())
                 : triangle_euler_exterior(triangles, equation, config.polynomial_order, conditions,
                                           stage);
    euler_triangle_residual(triangles, equation, hllc_flux, config.polynomial_order, stage.data(),
                            exterior.data(), rhs.data());
  };

  CaseModel model;
  model.variable_count = Euler::variable_count;
  model.mode_count = mode_count;
  add_euler_state_operations(model, triangles);
  model.initial_state = [&] {
    auto state = initial_coefficients(triangles, config, equation);
    limit(state);
    return state;
  };
  model.stable_time_step = [&](const CaseModel::State &state) {
    return euler_cfl_timestep(triangles, equation, state, mode_count, config.polynomial_order,
                              config.cfl);
  };
  model.advance = [&](double time_step, CaseModel::State &state, SspRk3Workspace &workspace) {
    ssp_rk3_step(time_step, residual, limit, state, workspace);
  };
  return run_case(config.files, config.run, mesh, model);
}

} // namespace wasl
