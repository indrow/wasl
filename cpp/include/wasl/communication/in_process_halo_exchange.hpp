// In-process halo exchange: the deterministic oracle the MPI transport must
// reproduce, runnable in the default CPU CI without MPI.

#pragma once

#include <cstdint>
#include <map>
#include <vector>

#include "wasl/communication/halo_layout.hpp"
#include "wasl/communication/halo_schedule.hpp"

namespace wasl {

// Copy every rank's owned coefficients into the matching ghost slots of the
// receiving ranks. Each rank's array has its element axis laid out as owned
// elements then ghosts and is addressed through its own HaloLayout; component
// counts agree across ranks. rank_global_to_local[r] maps every global element
// rank r touches to its local index. Throws when a send has no matching receive
// slot.
void exchange_halos_in_process(
    const std::vector<HaloSchedule> &schedules, const std::vector<HaloLayout> &rank_layouts,
    const std::vector<double *> &rank_coefficients,
    const std::vector<std::map<std::int32_t, std::int32_t>> &rank_global_to_local);

} // namespace wasl
