// The case loop: restart, CFL stepping, and scheduled output.
//
// Each case type describes itself as a CaseModel. The runner owns time, step
// counting, history, snapshots, and checkpoint rotation; the model owns the
// state layout and the numerical advance. A serial run is rank 0 of 1. A
// distributed run gives every rank its own CaseShare and a model whose mass and
// time step are already reduced over all ranks, so the loop itself is transport
// independent. Runtime polymorphism stays at this orchestration level
// (ARCHITECTURE.md).

#pragma once

#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <functional>
#include <stdexcept>
#include <vector>

#include "wasl/case/case_files.hpp"
#include "wasl/case/case_mesh.hpp"
#include "wasl/case/run_control.hpp"
#include "wasl/case/simulation_summary.hpp"
#include "wasl/mesh/prepared/prepared_mesh.hpp"
#include "wasl/time/ssp_rk3.hpp"

namespace wasl {

// State is the solver array of this rank, ghosts included. Checkpoints and
// averages cover owned elements only.
struct CaseModel {
  using State = std::vector<double>;

  std::size_t variable_count = 0;
  std::size_t mode_count = 0;
  std::function<State()> initial_state;                  // fresh starts only
  std::function<State(const State &)> from_checkpoint;   // persisted -> solver layout
  std::function<State(const State &)> to_checkpoint;     // solver -> persisted layout
  std::function<double(const State &)> mass;             // global history diagnostic
  std::function<State(const State &)> cell_averages;     // packed [element][variable]
  std::function<double(const State &)> stable_time_step; // global; <= 0 means unrestricted
  std::function<void(double, State &, SspRk3Workspace &)> advance;
};

// True on every rank only when ok is true on every rank. Collective, so it also
// orders one rank's file writes before another rank refers to them.
using Agreement = std::function<bool(bool ok)>;

// Run a rank-local action. When it throws on any rank, every rank throws, so no
// rank waits in an exchange its peer never joins.
template <typename Action> void run_collectively(const Agreement &agree, Action action) {
  std::exception_ptr error;
  try {
    action();
  } catch (...) {
    error = std::current_exception();
  }
  if (agree(!error))
    return;
  if (error)
    std::rethrow_exception(error);
  throw std::runtime_error("simulation: another MPI rank failed");
}

// This rank's part of the case output.
struct CaseShare {
  int rank = 0;
  int rank_count = 1;
  const PreparedMesh *owned_mesh = nullptr; // non-owning; outlives the run
  std::uint64_t global_element_count = 0;
  std::vector<std::int64_t> element_indices; // global index per owned element
  Agreement agree = [](bool ok) { return ok; };
};

// One rank owning the whole mesh.
SimulationSummary run_case(const CaseFiles &files, const RunControl &run, const CaseMesh &mesh,
                           const CaseModel &model);

// One rank of a distributed case. Ranks write "-rank-NNNNNN" VTU and checkpoint
// pieces; rank 0 also writes the PVTU manifests, PVD, and history.
SimulationSummary run_case(const CaseFiles &files, const RunControl &run,
                           const std::filesystem::path &mesh_path, const CaseShare &share,
                           const CaseModel &model);

} // namespace wasl
