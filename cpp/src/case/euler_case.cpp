#include "wasl/case/euler_case.hpp"

#include <stdexcept>

#include "case/euler_drivers.hpp"
#include "wasl/case/case_validation.hpp"

namespace wasl {

SimulationSummary run_euler_case(const EulerCase &config) {
  validate_euler_case(config);
  const auto mesh = load_case_mesh(config.files.prepared_mesh, config.dimensions);
  if (config.dimensions == 2)
    return config.mpi ? run_distributed_triangle_euler(config, mesh)
                      : run_triangle_euler(config, mesh);
  if (config.mpi)
    throw std::runtime_error("simulation: 1D Euler case-level MPI is not implemented");
  return run_line_euler(config, mesh);
}

} // namespace wasl
