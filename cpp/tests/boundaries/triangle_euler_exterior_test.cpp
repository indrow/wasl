// Euler exterior states on the boundary faces of a triangle mesh: inflow faces
// return the prescribed state, outflow faces their owner's trace, and slip
// walls mirror the normal momentum so the numerical flux carries no mass.

#include <cmath>
#include <cstddef>
#include <vector>

#include "wasl/basis/dubiner_triangle.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/triangle_euler_exterior.hpp"
#include "wasl/dg/modal_layout.hpp"
#include "wasl/equations/euler/primitive.hpp"
#include "wasl/flux/hllc.hpp"
#include "wasl/mesh/msh/msh_document.hpp"
#include "wasl/mesh/triangle/build_triangle_mesh.hpp"
#include "wasl/quadrature/triangle_edge_rules.hpp"

namespace {

constexpr double kTolerance = 1e-13;
constexpr int kOrder = 2;
constexpr wasl::Euler kEquation{1.4};

// Two skewed triangles, so wall normals are not axis aligned.
wasl::TriangleMesh skewed_pair() {
  wasl::MshDocument document;
  document.surface_entities.push_back({1, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, {1}, {}});
  document.nodes = {{1, 2, 1, 0.0, 0.0, 0.0},
                    {2, 2, 1, 1.0, 0.2, 0.0},
                    {3, 2, 1, 1.1, 1.0, 0.0},
                    {4, 2, 1, -0.1, 0.8, 0.0}};
  document.elements = {{1, 2, 1, 2, {1, 2, 3}}, {2, 2, 1, 2, {1, 3, 4}}};
  return wasl::build_triangle_mesh(document);
}

bool close(const wasl::EulerConserved &left, const wasl::EulerConserved &right) {
  for (int variable = 0; variable < wasl::Euler::variable_count; ++variable)
    if (std::fabs(wasl::euler_component(left, variable) - wasl::euler_component(right, variable)) >
        kTolerance)
      return false;
  return true;
}

} // namespace

int main() {
  const auto mesh = skewed_pair();
  const wasl::ModalLayout layout{wasl::triangle_mode_count(kOrder), mesh.num_elements()};
  const auto background = wasl::conserved(kEquation, {1.0, 0.6, -0.3, 1.0});
  std::vector<double> coefficients(wasl::Euler::variable_count * layout.mode_count *
                                   layout.element_count);
  for (int variable = 0; variable < wasl::Euler::variable_count; ++variable)
    for (std::size_t mode = 0; mode < layout.mode_count; ++mode)
      for (std::size_t element = 0; element < layout.element_count; ++element)
        coefficients[layout.index(static_cast<std::size_t>(variable), mode, element)] =
            mode == 0 ? std::sqrt(2.0) * wasl::euler_component(background, variable)
                      : 0.01 * static_cast<double>((3 * variable + mode + element) % 5);

  const wasl::EulerPrimitive prescribed{1.4, 2.5, 0.1, 1.0};
  std::size_t checked = 0;
  for (const auto kind :
       {wasl::BoundaryKind::inflow, wasl::BoundaryKind::outflow, wasl::BoundaryKind::slip_wall}) {
    const std::vector<wasl::BoundaryCondition> conditions(mesh.faces.size(),
                                                          {kind, 0.0, prescribed});
    const auto exterior =
        wasl::triangle_euler_exterior(mesh, kEquation, kOrder, conditions, coefficients);
    const auto rules = wasl::triangle_edge_rules(kOrder);
    std::vector<double> basis(layout.mode_count);
    for (std::size_t face_index = 0; face_index < mesh.faces.size(); ++face_index) {
      const auto &face = mesh.faces[face_index];
      for (std::size_t point = 0; point <= kOrder; ++point) {
        wasl::EulerConserved actual{};
        for (int variable = 0; variable < wasl::Euler::variable_count; ++variable)
          wasl::euler_component(actual, variable) =
              exterior[(static_cast<std::size_t>(variable) * mesh.faces.size() + face_index) *
                           (kOrder + 1) +
                       point];
        if (!face.is_boundary()) {
          if (!close(actual, {}))
            return 1;
          continue;
        }
        const auto &rule = rules[static_cast<std::size_t>(face.left_local_edge)];
        wasl::dubiner_basis(rule.xi[point], rule.eta[point], kOrder, basis.data());
        const auto interior = wasl::evaluate_euler_state(
            layout, coefficients.data(), static_cast<std::size_t>(face.left_element), basis.data());
        const auto flux = wasl::hllc_flux(kEquation, interior, actual, face.outward_normal_x,
                                          face.outward_normal_y);
        ++checked;
        if (kind == wasl::BoundaryKind::inflow &&
            !close(actual, wasl::conserved(kEquation, prescribed)))
          return 1;
        if (kind == wasl::BoundaryKind::outflow && !close(actual, interior))
          return 1;
        if (kind == wasl::BoundaryKind::slip_wall &&
            (std::fabs(flux.density) > kTolerance || std::fabs(flux.total_energy) > kTolerance))
          return 1;
      }
    }
  }
  return checked == 3 * 4 * (kOrder + 1) ? 0 : 1;
}
