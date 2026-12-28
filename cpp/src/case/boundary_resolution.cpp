#include "case/boundary_resolution.hpp"

#include <algorithm>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>

#include "wasl/mesh/mesh_index.hpp"
#include "wasl/mesh/prepared/prepared_physical_names.hpp"

namespace wasl {
namespace {

std::string face_location(const PreparedMesh &prepared, std::size_t face) {
  const auto coordinate = [&](std::size_t axis) {
    const auto first = static_cast<std::size_t>(prepared.face_nodes[face * 2]);
    const auto second = static_cast<std::size_t>(prepared.face_nodes[face * 2 + 1]);
    return std::to_string(0.5 *
                          (prepared.points[first * 3 + axis] + prepared.points[second * 3 + axis]));
  };
  return prepared.dimension == 1 ? "x = " + coordinate(0)
                                 : "(" + coordinate(0) + ", " + coordinate(1) + ")";
}

std::string boundary_face_name(const PreparedMesh &prepared, const PhysicalNames &names,
                               std::size_t face) {
  const auto tag = prepared.face_physical_tags[face];
  const auto found = names.find({prepared.dimension - 1, tag});
  if (tag == invalid_physical || found == names.end())
    throw std::runtime_error("boundaries: the boundary face at " + face_location(prepared, face) +
                             " has no physical name");
  return found->second;
}

const NamedBoundary &configured(const NamedBoundaries &boundaries, const std::string &name) {
  const auto found = std::find_if(boundaries.begin(), boundaries.end(),
                                  [&](const NamedBoundary &value) { return value.name == name; });
  if (found == boundaries.end())
    throw std::runtime_error("boundaries." + name + ": the mesh boundary has no condition");
  return *found;
}

} // namespace

bool all_periodic(const NamedBoundaries &boundaries) {
  return std::all_of(boundaries.begin(), boundaries.end(), [](const NamedBoundary &value) {
    return value.condition.kind == BoundaryKind::periodic;
  });
}

std::vector<BoundaryCondition> resolve_boundary_faces(const PreparedMesh &prepared,
                                                      const NamedBoundaries &boundaries) {
  std::vector<BoundaryCondition> conditions(prepared.face_count());
  if (boundaries.empty())
    return conditions;
  const auto names = prepared_physical_names(prepared);
  std::set<std::string> used;
  for (std::size_t face = 0; face < prepared.face_count(); ++face) {
    if (prepared.face_elements[face * 2 + 1] != invalid_element)
      continue;
    const auto name = boundary_face_name(prepared, names, face);
    used.insert(name);
    conditions[face] = configured(boundaries, name).condition;
  }
  for (const auto &boundary : boundaries) {
    if (!used.contains(boundary.name))
      throw std::runtime_error("boundaries." + boundary.name +
                               ": no boundary face has this physical name");
  }
  return conditions;
}

LineBoundaryConditions resolve_line_boundaries(const PreparedMesh &prepared, const LineMesh &mesh,
                                               const NamedBoundaries &boundaries) {
  const auto face_conditions = resolve_boundary_faces(prepared, boundaries);
  LineBoundaryConditions conditions;
  for (std::size_t face = 0; face < mesh.faces.size(); ++face) {
    if (mesh.faces[face].is_boundary())
      (mesh.faces[face].outward_normal < 0.0 ? conditions.left : conditions.right) =
          face_conditions.at(face);
  }
  if ((conditions.left.kind == BoundaryKind::periodic) !=
      (conditions.right.kind == BoundaryKind::periodic))
    throw std::runtime_error("boundaries: periodic conditions must be applied to both line ends");
  return conditions;
}

std::vector<BoundaryCondition> resolve_triangle_boundaries(const PreparedMesh &prepared,
                                                           const NamedBoundaries &boundaries) {
  const bool any_periodic =
      std::any_of(boundaries.begin(), boundaries.end(), [](const NamedBoundary &value) {
        return value.condition.kind == BoundaryKind::periodic;
      });
  if (any_periodic && !all_periodic(boundaries))
    throw std::runtime_error(
        "boundaries: 2D periodic conditions cannot be combined with other types");
  return resolve_boundary_faces(prepared, boundaries);
}

} // namespace wasl
