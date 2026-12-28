// Case-level solid-body rotation for 2D scalar advection.
//
// The coordinates x and y are continuous P1 test functions, so for a rotating
// velocity the DG scheme moves the center of mass exactly as the flow does:
// d/dt (integral of u x) = integral of u v_x. The center of a cone must therefore
// turn by exactly the rotation angle, up to the SSP-RK3 error and the cone's
// numerical tail at the boundary, where x and y jump by a period. The sign and the
// magnitude of the rotation, its center, and its entry into both volume and face
// terms are all covered by that one property. Periodic sides see equal normal
// velocities, so mass is conserved to round-off.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numbers>
#include <vector>

#include "wasl/basis/dubiner_triangle.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/case/scalar_advection_case.hpp"
#include "wasl/io/checkpoint.hpp"
#include "wasl/io/checkpoint_file.hpp"
#include "wasl/io/prepared_mesh_file.hpp"
#include "wasl/mesh/prepared/prepare_mesh.hpp"
#include "wasl/mesh/triangle/triangle_mesh.hpp"
#include "wasl/quadrature/triangle_volume_rule.hpp"

#include "named_box_mesh.hpp"

namespace fs = std::filesystem;

namespace {

constexpr int kOrder = 2;

struct Moments {
  double mass = 0.0;
  double x = 0.0;
  double y = 0.0;
};

Moments moments(const wasl::TriangleMesh &mesh, const wasl::Checkpoint &checkpoint) {
  const auto rule = wasl::triangle_volume_rule(kOrder + 1);
  std::vector<double> basis(wasl::triangle_mode_count(kOrder));
  Moments result;
  for (std::size_t element = 0; element < mesh.num_elements(); ++element) {
    const auto map = wasl::element_map(mesh, element);
    for (int point = 0; point < rule.size(); ++point) {
      wasl::dubiner_basis(rule.xi[point], rule.eta[point], kOrder, basis.data());
      double value = 0.0;
      for (std::size_t mode = 0; mode < basis.size(); ++mode)
        value += checkpoint.coefficients[mode * checkpoint.element_count + element] * basis[mode];
      double x = 0.0, y = 0.0;
      map.reference_to_physical(rule.xi[point], rule.eta[point], x, y);
      const double weight = rule.weights[point] * map.jacobian_determinant() * value;
      result.mass += weight;
      result.x += weight * x;
      result.y += weight * y;
    }
  }
  return result;
}

} // namespace

int main() {
  const auto root = fs::temp_directory_path() / "wasl-rotating-advection-case-test";
  fs::remove_all(root);
  fs::create_directories(root);
  const auto mesh = wasl_test::named_box(10);
  wasl::write_prepared_mesh(root / "box.h5", wasl::prepare_mesh(mesh));

  wasl::ScalarAdvectionCase config;
  config.files = {root / "box.h5", root / "turned", {}};
  config.run = {0.0, 0.05, 100000, 1000, 100000, 100000, 1};
  config.dimensions = 2;
  config.polynomial_order = kOrder;
  config.cfl = 0.2;
  config.angular_velocity = 2.0 * std::numbers::pi;
  config.rotation_center_x = 0.5;
  config.rotation_center_y = 0.5;
  config.initial_circles = {{0.4, 0.5, 0.2, 1.0, wasl::ScalarCircle::Profile::cone}};
  // A run too short for the profile to move holds the initial projection.
  auto start = config;
  start.files.output_directory = root / "start";
  start.run.end_time = 1e-12;

  const auto initial =
      moments(mesh, wasl::read_checkpoint(wasl::run_scalar_advection_case(start).checkpoint));
  const auto final =
      moments(mesh, wasl::read_checkpoint(wasl::run_scalar_advection_case(config).checkpoint));
  fs::remove_all(root);

  // Counterclockwise rotation of the offset by the turned angle.
  const double angle = config.angular_velocity * config.run.end_time;
  const double dx = initial.x / initial.mass - 0.5;
  const double dy = initial.y / initial.mass - 0.5;
  const double x = 0.5 + dx * std::cos(angle) - dy * std::sin(angle);
  const double y = 0.5 + dx * std::sin(angle) + dy * std::cos(angle);
  const double error = std::hypot(final.x / final.mass - x, final.y / final.mass - y);
  const double mass_drift = std::fabs(final.mass - initial.mass);
  std::printf("initial offset (%.4f, %.4f), centroid error %.3e, mass drift %.3e\n", dx, dy, error,
              mass_drift);
  // The tail leaves 2.2e-7 here, independent of the time step, against a center
  // displacement of 3e-2.
  return std::fabs(dx + 0.1) < 1e-2 && error < 1e-6 && mass_drift < 1e-13 ? 0 : 1;
}
