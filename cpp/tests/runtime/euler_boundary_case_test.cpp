// Case-level inflow, outflow, and slip-wall boundaries for 1D and 2D Euler.
//
// On an irregular unit interval whose ends are the physical points "left" and
// "right":
//   - a uniform moving state with outflow ends is preserved to 1e-12, with and
//     without limiting;
//   - in the Sod shock tube both ends are at rest, so while the waves are far
//     from them the mass flux through the outflow ends is zero and total
//     density mass is conserved to round-off at every step.
//
// On an irregular unit box whose sides are the physical curves "left", "right",
// "bottom", and "top":
//   - a uniform stream along x through a channel with inflow, outflow, and two
//     slip walls is preserved to 1e-12, with and without limiting;
//   - a pressure disc inside four slip walls conserves mass to 1e-12 while its
//     waves reflect, because no mass crosses a wall;
//   - an inflow without a state and a mix of periodic and other conditions are
//     rejected.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "wasl/boundaries/line_boundary_conditions.hpp"
#include "wasl/case/euler_case.hpp"
#include "wasl/equations/euler/primitive.hpp"
#include "wasl/io/checkpoint_file.hpp"
#include "wasl/io/prepared_mesh_file.hpp"
#include "wasl/mesh/prepared/prepare_mesh.hpp"

#include "named_box_mesh.hpp"
#include "named_line_mesh.hpp"

namespace fs = std::filesystem;

namespace {

// Round-off for O(1) states over a few hundred steps.
constexpr double kTolerance = 1e-12;

wasl::NamedBoundaries outflow_ends() {
  const wasl::BoundaryCondition outflow{wasl::BoundaryKind::outflow, 0.0};
  return {{"left", outflow}, {"right", outflow}};
}

wasl::NamedBoundary inflow(const std::string &name, const wasl::EulerPrimitive &state) {
  return {name, {wasl::BoundaryKind::inflow, 0.0, state}};
}

wasl::NamedBoundary boundary(const std::string &name, wasl::BoundaryKind kind) {
  return {name, {kind}};
}

wasl::EulerCase base_case(const fs::path &mesh, const fs::path &output, bool limiting) {
  wasl::EulerCase config;
  config.files = {mesh, output, {}};
  config.run = {0.0, 0.2, 100000, 1, 100000, 100000, 1};
  config.limiting = limiting;
  config.polynomial_order = 2;
  config.cfl = 0.2;
  config.boundaries = outflow_ends();
  return config;
}

constexpr wasl::EulerPrimitive kStream{1.0, 0.5, 0.0, 1.0};

double free_stream_deviation(wasl::EulerCase config) {
  const wasl::Euler equation{1.4};
  config.initial_regions = {{wasl::EulerRegion::Shape::default_region, 0, 0, 0, 0, 0, kStream}};
  const auto checkpoint = wasl::read_checkpoint(wasl::run_euler_case(config).checkpoint);
  const auto conserved = wasl::conserved(equation, kStream);
  double deviation = 0.0;
  for (std::size_t variable = 0; variable < checkpoint.variable_count; ++variable) {
    for (std::size_t mode = 0; mode < checkpoint.mode_count; ++mode) {
      for (std::size_t element = 0; element < checkpoint.element_count; ++element) {
        const double expected =
            mode == 0
                ? wasl::euler_component(conserved, static_cast<int>(variable)) * std::sqrt(2.0)
                : 0.0;
        const double actual =
            checkpoint
                .coefficients[(variable * checkpoint.mode_count + mode) * checkpoint.element_count +
                              element];
        deviation = std::max(deviation, std::fabs(actual - expected));
      }
    }
  }
  return deviation;
}

// Largest deviation of any history mass from the initial one.
double mass_drift(const wasl::EulerCase &config) {
  wasl::run_euler_case(config);
  std::ifstream history(config.files.output_directory / "history.csv");
  std::string line;
  std::getline(history, line); // header
  double initial = std::nan("");
  double drift = 0.0;
  while (std::getline(history, line)) {
    const double mass = std::stod(line.substr(line.rfind(',') + 1));
    if (std::isnan(initial))
      initial = mass;
    drift = std::max(drift, std::fabs(mass - initial));
  }
  return drift;
}

// The DG precursors ahead of the shock and the rarefaction head decay a fixed
// factor per element. At t = 0.05 the waves are still 0.4 of the domain from
// the ends and the drift is 4e-15; it passes 1e-12 near t = 0.11 and reaches
// 1e-8 by t = 0.2 on this 40-element mesh.
constexpr double kSodConservationEnd = 0.05;

double sod_mass_drift(const fs::path &mesh, const fs::path &root) {
  auto config = base_case(mesh, root / "sod", true);
  config.run.end_time = kSodConservationEnd;
  config.initial_regions = {
      {wasl::EulerRegion::Shape::default_region, 0, 0, 0, 0, 0, {1.0, 0.0, 0.0, 1.0}},
      {wasl::EulerRegion::Shape::interval, 0.5, 1.0, 0, 0, 0, {0.125, 0.0, 0.0, 0.1}}};
  return mass_drift(config);
}

wasl::EulerCase channel_case(const fs::path &mesh, const fs::path &output, bool limiting) {
  auto config = base_case(mesh, output, limiting);
  config.dimensions = 2;
  config.run.end_time = 0.05;
  config.boundaries = {inflow("left", kStream), boundary("right", wasl::BoundaryKind::outflow),
                       boundary("bottom", wasl::BoundaryKind::slip_wall),
                       boundary("top", wasl::BoundaryKind::slip_wall)};
  return config;
}

// The disc's pressure wave leaves r = 0.2 at the sound speed, so it reaches the
// walls near t = 0.25 and reflects before the end.
double closed_box_mass_drift(const fs::path &mesh, const fs::path &root) {
  auto config = base_case(mesh, root / "closed", true);
  config.dimensions = 2;
  config.polynomial_order = 1;
  config.run.end_time = 0.4;
  config.boundaries.clear();
  for (const auto *name : {"left", "right", "bottom", "top"})
    config.boundaries.push_back(boundary(name, wasl::BoundaryKind::slip_wall));
  config.initial_regions = {
      {wasl::EulerRegion::Shape::default_region, 0, 0, 0, 0, 0, {1.0, 0.0, 0.0, 1.0}},
      {wasl::EulerRegion::Shape::circle, 0, 0, 0.5, 0.5, 0.2, {1.5, 0.0, 0.0, 2.0}}};
  return mass_drift(config);
}

bool fails_naming(wasl::EulerCase config, const std::string &expected) {
  config.initial_regions = {{wasl::EulerRegion::Shape::default_region, 0, 0, 0, 0, 0, kStream}};
  try {
    wasl::run_euler_case(config);
  } catch (const std::exception &error) {
    return std::string(error.what()).find(expected) != std::string::npos;
  }
  return false;
}

} // namespace

int main() {
  const auto root = fs::temp_directory_path() / "wasl-euler-boundary-case-test";
  fs::remove_all(root);
  fs::create_directories(root);
  const auto mesh = root / "line.h5";
  wasl::write_prepared_mesh(mesh, wasl::prepare_mesh(wasl_test::named_line(40)));

  const auto box = root / "box.h5";
  wasl::write_prepared_mesh(box, wasl::prepare_mesh(wasl_test::named_box(5)));

  auto streaming = base_case(mesh, root / "inflow", false);
  streaming.boundaries = {inflow("left", kStream), boundary("right", wasl::BoundaryKind::outflow)};
  auto stateless = streaming;
  stateless.boundaries[0] = inflow("left", {});
  auto mixed = channel_case(box, root / "mixed", false);
  mixed.boundaries[3] = boundary("top", wasl::BoundaryKind::periodic);

  const std::vector<std::pair<const char *, double>> deviations = {
      {"1D outflow free stream", free_stream_deviation(base_case(mesh, root / "free", false))},
      {"1D limited free stream", free_stream_deviation(base_case(mesh, root / "limited", true))},
      {"1D inflow free stream", free_stream_deviation(streaming)},
      {"Sod mass drift", sod_mass_drift(mesh, root)},
      {"channel free stream", free_stream_deviation(channel_case(box, root / "channel", false))},
      {"limited channel free stream",
       free_stream_deviation(channel_case(box, root / "channel-limited", true))},
      {"closed box mass drift", closed_box_mass_drift(box, root)}};
  bool ok = fails_naming(stateless, "boundary left: Euler inflow") &&
            fails_naming(mixed, "periodic conditions cannot be combined");
  for (const auto &[name, deviation] : deviations) {
    std::printf("%s %.3e\n", name, deviation);
    ok = ok && deviation <= kTolerance;
  }
  fs::remove_all(root);
  return ok ? 0 : 1;
}
