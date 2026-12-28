#include "wasl/mesh/partition/rank_local_mesh.hpp"

#include "wasl/mesh/line/line_mesh.hpp"
#include "wasl/mesh/triangle/triangle_mesh.hpp"

namespace wasl {

template <typename Mesh>
RankLocalMesh<Mesh> rank_local_mesh(const Mesh &global, const std::vector<std::int32_t> &owned,
                                    const std::vector<std::int32_t> &ghosts) {
  RankLocalMesh<Mesh> result;
  result.owned_count = owned.size();
  std::int32_t local = 0;
  for (const auto *elements : {&owned, &ghosts}) {
    for (const auto global_element : *elements) {
      result.mesh.elements.push_back(global.elements.at(static_cast<std::size_t>(global_element)));
      result.global_to_local[global_element] = local++;
    }
  }
  const auto is_owned = [&](std::int32_t element) {
    return static_cast<std::size_t>(element) < result.owned_count;
  };
  for (std::size_t face_index = 0; face_index < global.faces.size(); ++face_index) {
    auto face = global.faces[face_index];
    const auto left = result.global_to_local.find(face.left_element);
    if (left == result.global_to_local.end())
      continue;
    bool touches_owned = is_owned(left->second);
    face.left_element = left->second;
    if (!face.is_boundary()) {
      const auto right = result.global_to_local.find(face.right_element);
      if (right == result.global_to_local.end())
        continue;
      touches_owned = touches_owned || is_owned(right->second);
      face.right_element = right->second;
    }
    if (!touches_owned)
      continue;
    result.mesh.faces.push_back(face);
    result.global_faces.push_back(face_index);
  }
  return result;
}

template RankLocalMesh<LineMesh> rank_local_mesh(const LineMesh &,
                                                 const std::vector<std::int32_t> &,
                                                 const std::vector<std::int32_t> &);
template RankLocalMesh<TriangleMesh> rank_local_mesh(const TriangleMesh &,
                                                     const std::vector<std::int32_t> &,
                                                     const std::vector<std::int32_t> &);

} // namespace wasl
