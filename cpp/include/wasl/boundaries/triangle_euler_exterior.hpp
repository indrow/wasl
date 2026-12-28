// Exterior Euler states on the non-periodic boundary faces of a triangle mesh.

#pragma once

#include <vector>

#include "wasl/boundaries/boundary_condition.hpp"
#include "wasl/equations/euler/euler.hpp"
#include "wasl/mesh/triangle/triangle_mesh.hpp"

namespace wasl {

// Exterior per [variable][face][edge quadrature point] from
// U[variable][mode][element]; interior entries stay zero. face_conditions has
// one entry per mesh face, read on boundary faces only, none of them periodic.
std::vector<double> triangle_euler_exterior(const TriangleMesh &mesh, const Euler &equation,
                                            int polynomial_order,
                                            const std::vector<BoundaryCondition> &face_conditions,
                                            const std::vector<double> &coefficients);

} // namespace wasl
