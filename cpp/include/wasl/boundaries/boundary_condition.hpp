// The condition applied at a boundary face, shared by every equation and
// element type.
//
//   periodic   wraps to the trace on the opposite side of the domain.
//   inflow     prescribes a fixed exterior state. Where the wind blows outward
//              the upwind flux selects the interior trace, so the state is
//              unused there.
//   outflow    copies the owner's own trace (zero gradient), so waves leave
//              freely.
//   slip_wall  mirrors the normal momentum (Euler only), so no mass crosses.

#pragma once

#include "wasl/equations/euler/euler.hpp"

namespace wasl {

enum class BoundaryKind { periodic, inflow, outflow, slip_wall };

struct BoundaryCondition {
  BoundaryKind kind = BoundaryKind::periodic;
  double value = 0.0;     // scalar inflow state; unused otherwise
  EulerPrimitive state{}; // Euler inflow state; unused otherwise
};

} // namespace wasl
