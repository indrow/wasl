// Resolve named case boundaries to the boundary faces of a prepared mesh.

#pragma once

#include <vector>

#include "wasl/boundaries/boundary_condition.hpp"
#include "wasl/boundaries/line_boundary_conditions.hpp"
#include "wasl/case/named_boundary.hpp"
#include "wasl/mesh/line/line_mesh.hpp"
#include "wasl/mesh/prepared/prepared_mesh.hpp"

namespace wasl {

// One condition per prepared face; interior faces keep the default. Every
// boundary face's physical name must name a configured boundary and every
// configured boundary must match a boundary face. An empty configuration means
// periodic. Throws naming the offending boundary.
std::vector<BoundaryCondition> resolve_boundary_faces(const PreparedMesh &prepared,
                                                      const NamedBoundaries &boundaries);

// The two ends of a line mesh rebuilt from prepared. Periodic ends come in
// pairs.
LineBoundaryConditions resolve_line_boundaries(const PreparedMesh &prepared, const LineMesh &mesh,
                                               const NamedBoundaries &boundaries);

// Per-face conditions of a 2D mesh. Periodic boundaries wrap a whole box, so
// they cannot be combined with other conditions.
std::vector<BoundaryCondition> resolve_triangle_boundaries(const PreparedMesh &prepared,
                                                           const NamedBoundaries &boundaries);

// True when every configured boundary is periodic.
bool all_periodic(const NamedBoundaries &boundaries);

} // namespace wasl
