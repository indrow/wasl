#include "wasl/boundaries/line_euler_exterior.hpp"

#include <cstddef>

#include "wasl/basis/legendre.hpp"
#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/euler_exterior_state.hpp"
#include "wasl/dg/modal_layout.hpp"

namespace wasl {

std::vector<double> line_euler_exterior(const LineMesh &mesh, const Euler &equation,
                                        int polynomial_order,
                                        const LineBoundaryConditions &conditions,
                                        const std::vector<double> &coefficients) {
  const ModalLayout layout{line_mode_count(polynomial_order), mesh.num_elements()};
  std::vector<double> left_basis(layout.mode_count), right_basis(layout.mode_count);
  legendre_basis(-1.0, polynomial_order, left_basis.data());
  legendre_basis(1.0, polynomial_order, right_basis.data());

  std::vector<double> exterior(Euler::variable_count * mesh.faces.size(), 0.0);
  for (std::size_t face = 0; face < mesh.faces.size(); ++face) {
    const auto &value = mesh.faces[face];
    if (!value.is_boundary())
      continue;
    const bool left_end = value.outward_normal < 0.0;
    const auto &condition = left_end ? conditions.left : conditions.right;
    EulerConserved state{};
    if (condition.kind == BoundaryKind::periodic) {
      const auto donor = left_end ? layout.element_count - 1 : 0;
      state = evaluate_euler_state(layout, coefficients.data(), donor,
                                   left_end ? right_basis.data() : left_basis.data());
    } else {
      const auto interior = evaluate_euler_state(layout, coefficients.data(),
                                                 static_cast<std::size_t>(value.left_element),
                                                 left_end ? left_basis.data() : right_basis.data());
      state = euler_exterior_state(equation, condition, interior, value.outward_normal, 0.0);
    }
    for (int variable = 0; variable < Euler::variable_count; ++variable)
      exterior[static_cast<std::size_t>(variable) * mesh.faces.size() + face] =
          euler_component(state, variable);
  }
  return exterior;
}

} // namespace wasl
