// One rank's share of a periodic or open global mesh: its owned elements, the
// ghosts it imports, and the matching halo schedule.
//
// Ghosts are the face-adjacent layer of partition.hpp plus the off-rank donors
// of periodic boundary faces. Everything follows from topology, so each rank
// derives its own share and the shares agree without communication.

#pragma once

#include <cstdint>
#include <vector>

#include "wasl/boundaries/periodic_triangle_trace.hpp"
#include "wasl/communication/halo_schedule.hpp"
#include "wasl/mesh/line/line_mesh.hpp"
#include "wasl/mesh/partition/rank_local_mesh.hpp"
#include "wasl/mesh/prepared/prepared_mesh.hpp"
#include "wasl/mesh/triangle/triangle_mesh.hpp"

namespace wasl {

// The element of a periodic boundary face and the element across the period
// whose trace it reads.
struct PeriodicLink {
  std::int32_t element;
  std::int32_t donor;
};

std::vector<PeriodicLink> periodic_links(const LineMesh &mesh);
std::vector<PeriodicLink> periodic_links(const TriangleMesh &mesh,
                                         const PeriodicTriangleTrace &trace);

template <typename Mesh> struct RankDecomposition {
  int rank = 0;
  int rank_count = 1;
  std::vector<std::int32_t> owned; // global indices, ascending
  RankLocalMesh<Mesh> local;
  HaloSchedule schedule;
  PreparedMesh owned_mesh; // owned elements only, for rank-local output
};

// Defined for LineMesh and TriangleMesh. global must be rebuilt from prepared.
template <typename Mesh>
RankDecomposition<Mesh> decompose_mesh(const PreparedMesh &prepared, const Mesh &global,
                                       const std::vector<PeriodicLink> &links, int rank,
                                       int rank_count);

// The global trace restricted to a rank-local mesh, with local donor indices.
PeriodicTriangleTrace rank_local_trace(const PeriodicTriangleTrace &global,
                                       const RankLocalMesh<TriangleMesh> &local);

} // namespace wasl
