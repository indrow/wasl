// Linear scalar-advection case: configuration and entry point.

#pragma once

#include <vector>

#include "wasl/case/case_files.hpp"
#include "wasl/case/named_boundary.hpp"
#include "wasl/case/run_control.hpp"
#include "wasl/case/simulation_summary.hpp"

namespace wasl {

struct ScalarInterval {
  double lower;
  double upper;
  double value;
};

// A flat disc holds value; a cone falls linearly from value at its center to
// initial_default at its rim.
struct ScalarCircle {
  enum class Profile { flat, cone };
  double center_x;
  double center_y;
  double radius;
  double value;
  Profile profile = Profile::flat;
};

// The initial state is a sine wave when initial_sine is set, sin(2 pi x) in 1D
// and sin(2 pi x) sin(2 pi y) in 2D, times the amplitude; otherwise the first
// containing interval (1D) or circle (2D), else initial_default.
struct ScalarAdvectionCase {
  CaseFiles files;
  RunControl run;
  bool mpi = false;
  int dimensions = 1;
  int polynomial_order = 0;
  double wavespeed = 0.0; // x velocity
  double velocity_y = 0.0;
  double angular_velocity = 0.0; // 2D solid-body rotation about the center below
  double rotation_center_x = 0.0;
  double rotation_center_y = 0.0;
  double cfl = 0.0;
  double initial_default = 0.0;
  bool initial_sine = false;
  double initial_sine_amplitude = 0.0;
  std::vector<ScalarInterval> initial_intervals;
  std::vector<ScalarCircle> initial_circles;
  // Empty means periodic. Inflow and outflow are supported on serial 1D runs.
  NamedBoundaries boundaries;
};

// Scalar advection on a prepared 1D or 2D mesh. Periodic 1D cases may run on
// two MPI ranks when built with MPI support.
SimulationSummary run_scalar_advection_case(const ScalarAdvectionCase &config);

} // namespace wasl
