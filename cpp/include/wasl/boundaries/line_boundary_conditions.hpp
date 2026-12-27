// Per-end boundary conditions of a line mesh, and their scalar-advection
// exterior.
//
// A line mesh has exactly two boundary faces: the left end (outward normal -1)
// and the right end (outward normal +1). Periodic conditions apply to both ends
// together. The exterior is recomputed from each stage's coefficients, so
// boundary values are applied at every SSP-RK3 stage.

#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "wasl/boundaries/boundary_condition.hpp"
#include "wasl/boundaries/line_exterior.hpp"

namespace wasl {

struct LineBoundaryConditions {
  BoundaryCondition left;
  BoundaryCondition right;
};

inline ExteriorFunction make_line_boundary_exterior(const LineMesh &mesh, int polynomial_order,
                                                    LineBoundaryConditions conditions) {
  if (conditions.left.kind == BoundaryKind::slip_wall ||
      conditions.right.kind == BoundaryKind::slip_wall)
    throw std::invalid_argument("line scalar exterior: slip walls need a momentum");
  return make_line_exterior(
      mesh, polynomial_order,
      [&mesh, polynomial_order, conditions](const std::vector<double> &coefficients,
                                            const LineFace &face) {
        const bool left_end = face.outward_normal < 0.0;
        const BoundaryCondition &condition = left_end ? conditions.left : conditions.right;
        switch (condition.kind) {
        case BoundaryKind::inflow:
          return condition.value;
        case BoundaryKind::outflow:
          return line_element_trace(coefficients, static_cast<std::size_t>(face.left_element),
                                    polynomial_order, left_end ? -1.0 : 1.0);
        case BoundaryKind::periodic:
        default:
          return left_end ? line_element_trace(coefficients, mesh.num_elements() - 1,
                                               polynomial_order, 1.0)
                          : line_element_trace(coefficients, 0, polynomial_order, -1.0);
        }
      });
}

} // namespace wasl
