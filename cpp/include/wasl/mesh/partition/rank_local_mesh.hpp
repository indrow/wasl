// A rank's local view of a global mesh.

#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <vector>

namespace wasl {

// Local elements are the owned elements followed by the ghost elements, so the
// residual reads a ghost neighbor exactly as an owned one. A face is kept, in
// global order and renumbered to local indices, when it touches an owned element
// and all of its elements are local; no owned element misses a face. Ghost
// residuals are therefore incomplete and must never be read.
template <typename Mesh> struct RankLocalMesh {
  Mesh mesh;
  std::map<std::int32_t, std::int32_t> global_to_local;
  std::vector<std::size_t> global_faces; // [local face]
  std::size_t owned_count = 0;
};

// Defined for LineMesh and TriangleMesh.
template <typename Mesh>
RankLocalMesh<Mesh> rank_local_mesh(const Mesh &global, const std::vector<std::int32_t> &owned,
                                    const std::vector<std::int32_t> &ghosts);

} // namespace wasl
