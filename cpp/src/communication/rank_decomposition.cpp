#include "wasl/communication/rank_decomposition.hpp"

#include <algorithm>
#include <cstddef>

#include "wasl/mesh/mesh_index.hpp"
#include "wasl/mesh/partition/partition.hpp"
#include "wasl/mesh/prepared/owned_mesh_slice.hpp"

namespace wasl {

std::vector<PeriodicLink> periodic_links(const LineMesh &mesh) {
  const auto last = static_cast<std::int32_t>(mesh.num_elements() - 1);
  return {{0, last}, {last, 0}};
}

std::vector<PeriodicLink> periodic_links(const TriangleMesh &mesh,
                                         const PeriodicTriangleTrace &trace) {
  std::vector<PeriodicLink> links;
  const auto point_count = static_cast<std::size_t>(trace.point_count);
  for (std::size_t index = 0; index < trace.elements.size(); ++index) {
    if (trace.elements[index] != invalid_element)
      links.push_back({mesh.faces[index / point_count].left_element, trace.elements[index]});
  }
  return links;
}

template <typename Mesh>
RankDecomposition<Mesh> decompose_mesh(const PreparedMesh &prepared, const Mesh &global,
                                       const std::vector<PeriodicLink> &links, int rank,
                                       int rank_count) {
  RankDecomposition<Mesh> result;
  result.rank = rank;
  result.rank_count = rank_count;
  const auto partition = partition_mesh(prepared, rank_count);
  result.owned = rank_owned_elements(partition, rank);
  result.schedule = build_halo_schedule(prepared, partition, rank);

  auto ghosts = rank_ghost_elements(prepared, partition, rank);
  for (const auto &link : links) {
    const auto reader = partition.element_owners.at(static_cast<std::size_t>(link.element));
    const auto donor = partition.element_owners.at(static_cast<std::size_t>(link.donor));
    if (reader == donor)
      continue;
    if (reader == rank) {
      add_halo_recv(result.schedule, donor, link.donor);
      ghosts.push_back(link.donor);
    } else if (donor == rank) {
      add_halo_send(result.schedule, reader, link.donor);
    }
  }
  std::sort(ghosts.begin(), ghosts.end());
  ghosts.erase(std::unique(ghosts.begin(), ghosts.end()), ghosts.end());
  result.local = rank_local_mesh(global, result.owned, ghosts);

  auto partitioned = prepared;
  assign_partition(partitioned, partition);
  result.owned_mesh = owned_mesh_slice(partitioned, rank);
  return result;
}

template RankDecomposition<LineMesh> decompose_mesh(const PreparedMesh &, const LineMesh &,
                                                    const std::vector<PeriodicLink> &, int, int);
template RankDecomposition<TriangleMesh> decompose_mesh(const PreparedMesh &, const TriangleMesh &,
                                                        const std::vector<PeriodicLink> &, int,
                                                        int);

PeriodicTriangleTrace rank_local_trace(const PeriodicTriangleTrace &global,
                                       const RankLocalMesh<TriangleMesh> &local) {
  PeriodicTriangleTrace result;
  result.point_count = global.point_count;
  result.period_x = global.period_x;
  result.period_y = global.period_y;
  const auto point_count = static_cast<std::size_t>(global.point_count);
  const auto mode_count = global.basis.size() / global.elements.size();
  for (const auto face : local.global_faces) {
    for (std::size_t point = face * point_count; point < (face + 1) * point_count; ++point) {
      const auto donor = global.elements[point];
      result.elements.push_back(donor == invalid_element ? invalid_element
                                                         : local.global_to_local.at(donor));
      const auto basis = global.basis.begin() + static_cast<std::ptrdiff_t>(point * mode_count);
      result.basis.insert(result.basis.end(), basis,
                          basis + static_cast<std::ptrdiff_t>(mode_count));
    }
  }
  return result;
}

} // namespace wasl
