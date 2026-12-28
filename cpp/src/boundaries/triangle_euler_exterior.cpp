#include "wasl/boundaries/triangle_euler_exterior.hpp"

#include <cstddef>
#include <stdexcept>

#include "wasl/basis/dubiner_triangle.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/euler_exterior_state.hpp"
#include "wasl/dg/modal_layout.hpp"
#include "wasl/quadrature/triangle_edge_rules.hpp"

namespace wasl {

std::vector<double> triangle_euler_exterior(const TriangleMesh &mesh, const Euler &equation,
                                            int polynomial_order,
                                            const std::vector<BoundaryCondition> &face_conditions,
                                            const std::vector<double> &coefficients) {
  if (face_conditions.size() != mesh.faces.size())
    throw std::invalid_argument("triangle Euler exterior: one condition per face is required");
  const ModalLayout layout{triangle_mode_count(polynomial_order), mesh.num_elements()};
  const auto rules = triangle_edge_rules(polynomial_order);
  const auto face_count = mesh.faces.size();
  const auto point_count = static_cast<std::size_t>(polynomial_order + 1);

  std::vector<double> basis(layout.mode_count);
  std::vector<double> exterior(Euler::variable_count * face_count * point_count, 0.0);
  for (std::size_t face_index = 0; face_index < face_count; ++face_index) {
    const auto &face = mesh.faces[face_index];
    if (!face.is_boundary())
      continue;
    const auto &rule = rules[static_cast<std::size_t>(face.left_local_edge)];
    for (std::size_t point = 0; point < point_count; ++point) {
      dubiner_basis(rule.xi[point], rule.eta[point], polynomial_order, basis.data());
      const auto interior = evaluate_euler_state(
          layout, coefficients.data(), static_cast<std::size_t>(face.left_element), basis.data());
      const auto state = euler_exterior_state(equation, face_conditions[face_index], interior,
                                              face.outward_normal_x, face.outward_normal_y);
      for (int variable = 0; variable < Euler::variable_count; ++variable)
        exterior[(static_cast<std::size_t>(variable) * face_count + face_index) * point_count +
                 point] = euler_component(state, variable);
    }
  }
  return exterior;
}

} // namespace wasl
