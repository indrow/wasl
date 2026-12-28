// Ideal-gas Euler case: configuration and entry point.

#pragma once

#include <vector>

#include "wasl/case/case_files.hpp"
#include "wasl/case/named_boundary.hpp"
#include "wasl/case/run_control.hpp"
#include "wasl/case/simulation_summary.hpp"
#include "wasl/equations/euler/euler.hpp"

namespace wasl {

// A primitive state over a region. The first region containing a point wins and
// the default region fills the rest. Two shapes cover the whole domain:
//   sine    (1D) adds amplitude * sin(2 pi x) to the density of value.
//   vortex  (2D) superposes an isentropic vortex on the free stream value. With
//           r = |x - center| / radius, its swirl speed is
//           amplitude / (2 pi) * r exp((1 - r^2) / 2), counterclockwise, and
//           entropy is uniform, so it is an exact solution that translates with
//           the free stream.
struct EulerRegion {
  enum class Shape { default_region, interval, circle, sine, vortex };
  Shape shape = Shape::default_region;
  double lower = 0.0;
  double upper = 0.0;
  double center_x = 0.0;
  double center_y = 0.0;
  double radius = 0.0;
  EulerPrimitive value{};
  double amplitude = 0.0;
};

struct EulerCase {
  CaseFiles files;
  RunControl run;
  bool mpi = false;
  bool limiting = false;
  double sensor_threshold = 1e-3;
  double density_floor = 1e-10;
  double pressure_floor = 1e-10;
  int dimensions = 1;
  int polynomial_order = 0;
  double heat_capacity_ratio = 1.4;
  double cfl = 0.0;
  std::vector<EulerRegion> initial_regions;
  // Empty means periodic. MPI runs support periodic boundaries only.
  NamedBoundaries boundaries;
};

// Euler with the HLLC flux on a prepared 1D or 2D mesh. 2D cases may run on two
// MPI ranks when built with MPI support.
SimulationSummary run_euler_case(const EulerCase &config);

} // namespace wasl
