// Exterior Euler state at one point of a non-periodic boundary.

#pragma once

#include <stdexcept>

#include "wasl/boundaries/boundary_condition.hpp"
#include "wasl/boundaries/inflow.hpp"
#include "wasl/boundaries/outflow.hpp"
#include "wasl/boundaries/slip_wall.hpp"
#include "wasl/equations/euler/primitive.hpp"

namespace wasl {

// interior is the owner's trace and (normal_x, normal_y) the outward unit
// normal. Periodic faces have no local exterior state and throw.
inline EulerConserved euler_exterior_state(const Euler &equation,
                                           const BoundaryCondition &condition,
                                           const EulerConserved &interior, double normal_x,
                                           double normal_y) {
  switch (condition.kind) {
  case BoundaryKind::inflow:
    return euler_inflow_state(conserved(equation, condition.state));
  case BoundaryKind::outflow:
    return euler_outflow_state(interior);
  case BoundaryKind::slip_wall:
    return slip_wall_state(interior, normal_x, normal_y);
  case BoundaryKind::periodic:
    break;
  }
  throw std::invalid_argument("Euler exterior state: periodic faces need a donor element");
}

} // namespace wasl
