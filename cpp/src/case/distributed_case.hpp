// Pieces shared by the MPI case drivers. Only compiled with WASL_ENABLE_MPI.

#pragma once

#ifdef WASL_ENABLE_MPI

#include <cstddef>
#include <vector>

#include "communication/mpi_session.hpp"
#include "wasl/case/case_runner.hpp"
#include "wasl/communication/rank_decomposition.hpp"

namespace wasl {

template <typename Mesh>
CaseShare case_share(const RankDecomposition<Mesh> &decomposition, std::size_t global_elements) {
  CaseShare share;
  share.rank = decomposition.rank;
  share.rank_count = decomposition.rank_count;
  share.owned_mesh = &decomposition.owned_mesh;
  share.global_element_count = global_elements;
  share.element_indices.assign(decomposition.owned.begin(), decomposition.owned.end());
  share.agree = world_agree;
  return share;
}

// The owned elements as a mesh without faces, for diagnostics.
template <typename Mesh> Mesh owned_elements(const RankDecomposition<Mesh> &decomposition) {
  Mesh owned;
  const auto &elements = decomposition.local.mesh.elements;
  owned.elements.assign(elements.begin(), elements.begin() + static_cast<std::ptrdiff_t>(
                                                                 decomposition.local.owned_count));
  return owned;
}

} // namespace wasl

#endif
