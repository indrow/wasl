#include "wasl/communication/in_process_halo_exchange.hpp"

#include <cstddef>
#include <stdexcept>

namespace wasl {

void exchange_halos_in_process(
    const std::vector<HaloSchedule> &schedules, const std::vector<HaloLayout> &rank_layouts,
    const std::vector<double *> &rank_coefficients,
    const std::vector<std::map<std::int32_t, std::int32_t>> &rank_global_to_local) {
  const auto rank_count = schedules.size();
  if (rank_layouts.size() != rank_count || rank_coefficients.size() != rank_count ||
      rank_global_to_local.size() != rank_count)
    throw std::runtime_error("halo exchange: per-rank array size mismatch");

  // The global element index pairs each send with its receive slot.
  for (std::size_t sender = 0; sender < rank_count; ++sender) {
    for (const auto &send : schedules[sender].sends) {
      const auto receiver = static_cast<std::size_t>(send.to_rank);
      const auto &source_layout = rank_layouts[sender];
      const auto &target_layout = rank_layouts.at(receiver);
      if (source_layout.component_count != target_layout.component_count)
        throw std::runtime_error("halo exchange: component count mismatch");
      const auto &receiver_slots = rank_global_to_local[receiver];
      for (const auto global : send.elements) {
        const auto source = static_cast<std::size_t>(rank_global_to_local[sender].at(global));
        const auto slot = receiver_slots.find(global);
        if (slot == receiver_slots.end())
          throw std::runtime_error("halo exchange: send has no matching recv");
        const auto target = static_cast<std::size_t>(slot->second);
        for (std::size_t component = 0; component < source_layout.component_count; ++component)
          rank_coefficients[receiver][target_layout.index(component, target)] =
              rank_coefficients[sender][source_layout.index(component, source)];
      }
    }
  }
}

} // namespace wasl
