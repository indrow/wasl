#include "wasl/case/case_runner.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <numeric>
#include <string>
#include <utility>

#include "wasl/io/checkpoint_file.hpp"
#include "wasl/io/history_csv.hpp"
#include "wasl/io/output_names.hpp"
#include "wasl/io/pvd_writer.hpp"
#include "wasl/io/pvtu_writer.hpp"
#include "wasl/io/vtu_writer.hpp"

namespace wasl {
namespace {

using State = CaseModel::State;

struct RunPosition {
  std::uint64_t step = 0;
  double time = 0.0;
};

// Load this rank's restart checkpoint, rejecting one written for another
// layout, partition, or mesh.
State restore(const std::filesystem::path &restart, const std::filesystem::path &mesh_path,
              const CaseShare &share, const CaseModel &model, RunPosition &position) {
  const auto checkpoint =
      read_checkpoint(share.rank_count == 1 ? restart : rank_checkpoint_path(restart, share.rank));
  if (checkpoint.variable_count != model.variable_count ||
      checkpoint.mode_count != model.mode_count || checkpoint.partition_rank != share.rank ||
      checkpoint.partition_rank_count != share.rank_count ||
      checkpoint_global_element_count(checkpoint) != share.global_element_count ||
      checkpoint_element_indices(checkpoint) != share.element_indices ||
      std::filesystem::weakly_canonical(checkpoint.prepared_mesh) != mesh_path)
    throw std::runtime_error("simulation restart: checkpoint layout or mesh provenance mismatch");
  position.step = checkpoint.step;
  position.time = checkpoint.time;
  return model.from_checkpoint(checkpoint.coefficients);
}

void require_in_range(const RunControl &run, const RunPosition &position) {
  if (!std::isfinite(position.time) || position.time < run.start_time ||
      position.time > run.end_time || position.step > run.max_steps)
    throw std::runtime_error("simulation restart: checkpoint is outside the configured run range");
}

// Collects history and snapshots, and rotates checkpoints on disk.
class CaseOutput {
public:
  CaseOutput(const CaseFiles &files, const std::filesystem::path &mesh_path, const CaseShare &share,
             const CaseModel &model, std::uint64_t keep_checkpoints)
      : files_(files), mesh_path_(mesh_path), share_(share), model_(model),
        keep_checkpoints_(keep_checkpoints) {
    std::filesystem::create_directories(files_.output_directory);
  }

  void record_history(const RunPosition &position, double time_step, const State &state) {
    history_.push_back({position.step, position.time, time_step, model_.mass(state)});
  }

  void write_snapshot(const RunPosition &position, const State &state) {
    const auto base = numbered_step_name("solution", position.step, "");
    run_collectively(share_.agree, [&] {
      write_vtu(files_.output_directory / rank_file(base, share_.rank, ".vtu"), *share_.owned_mesh,
                model_.cell_averages(state), model_.variable_count);
    });
    if (share_.rank_count == 1) {
      snapshots_.emplace_back(position.time, base + ".vtu");
      return;
    }
    run_collectively(share_.agree, [&] {
      if (share_.rank != 0)
        return;
      std::vector<std::string> pieces;
      for (int rank = 0; rank < share_.rank_count; ++rank)
        pieces.push_back(rank_file(base, rank, ".vtu"));
      write_pvtu(files_.output_directory / (base + ".pvtu"), pieces, model_.variable_count);
    });
    snapshots_.emplace_back(position.time, base + ".pvtu");
  }

  void write_restart(const RunPosition &position, const State &state) {
    const auto path =
        files_.output_directory /
        rank_file(numbered_step_name("checkpoint", position.step, ""), share_.rank, ".h5");
    Checkpoint checkpoint;
    checkpoint.time = position.time;
    checkpoint.step = position.step;
    checkpoint.variable_count = model_.variable_count;
    checkpoint.mode_count = model_.mode_count;
    checkpoint.element_count = share_.element_indices.size();
    checkpoint.prepared_mesh = mesh_path_.string();
    checkpoint.coefficients = model_.to_checkpoint(state);
    checkpoint.partition_rank = share_.rank;
    checkpoint.partition_rank_count = share_.rank_count;
    checkpoint.global_element_count = share_.global_element_count;
    checkpoint.element_indices = share_.element_indices;
    // Older checkpoints go only after every rank holds the new one, so a full
    // set always remains on disk.
    run_collectively(share_.agree, [&] { write_checkpoint(path, checkpoint); });
    checkpoints_.push_back(path);
    if (checkpoints_.size() > keep_checkpoints_) {
      std::filesystem::remove(checkpoints_.front());
      checkpoints_.pop_front();
    }
    last_checkpoint_ = path;
  }

  void finish() const {
    if (share_.rank != 0)
      return;
    write_csv_history(files_.output_directory / "history.csv", history_);
    write_pvd(files_.output_directory / "solution.pvd", snapshots_);
  }

  const std::filesystem::path &last_checkpoint() const { return last_checkpoint_; }

private:
  std::string rank_file(const std::string &base, int rank, const std::string &extension) const {
    return share_.rank_count == 1 ? base + extension : rank_piece_name(base, rank, extension);
  }

  const CaseFiles &files_;
  const std::filesystem::path &mesh_path_;
  const CaseShare &share_;
  const CaseModel &model_;
  std::uint64_t keep_checkpoints_;
  std::vector<HistoryRow> history_;
  std::vector<std::pair<double, std::string>> snapshots_;
  std::deque<std::filesystem::path> checkpoints_;
  std::filesystem::path last_checkpoint_;
};

// The CFL step, clipped so the run lands exactly on end_time.
double next_time_step(const RunControl &run, double time, double stable_step) {
  const double remaining = run.end_time - time;
  const double time_step = std::min(stable_step > 0.0 ? stable_step : remaining, remaining);
  if (time_step <= 0.0 || time + time_step == time)
    throw std::runtime_error("simulation: timestep cannot advance time");
  return time_step;
}

} // namespace

SimulationSummary run_case(const CaseFiles &files, const RunControl &run, const CaseMesh &mesh,
                           const CaseModel &model) {
  CaseShare share;
  share.owned_mesh = &mesh.prepared;
  share.global_element_count = mesh.prepared.element_count();
  share.element_indices.resize(mesh.prepared.element_count());
  std::iota(share.element_indices.begin(), share.element_indices.end(), 0);
  return run_case(files, run, mesh.path, share, model);
}

SimulationSummary run_case(const CaseFiles &files, const RunControl &run,
                           const std::filesystem::path &mesh_path, const CaseShare &share,
                           const CaseModel &model) {
  RunPosition position{0, run.start_time};
  State state;
  if (files.restart_checkpoint.empty())
    state = model.initial_state();
  else
    run_collectively(share.agree, [&] {
      state = restore(files.restart_checkpoint, mesh_path, share, model, position);
      require_in_range(run, position);
    });

  CaseOutput output(files, mesh_path, share, model, run.keep_checkpoints);
  output.record_history(position, 0.0, state);
  output.write_snapshot(position, state);

  SspRk3Workspace workspace;
  while (position.time < run.end_time && position.step < run.max_steps) {
    const double time_step = next_time_step(run, position.time, model.stable_time_step(state));
    model.advance(time_step, state, workspace);
    position.time += time_step;
    ++position.step;

    const bool final = position.time >= run.end_time || position.step == run.max_steps;
    if (position.step % run.history_interval == 0 || final)
      output.record_history(position, time_step, state);
    if (position.step % run.visualization_interval == 0 || final)
      output.write_snapshot(position, state);
    if (position.step % run.checkpoint_interval == 0 || final)
      output.write_restart(position, state);
  }
  if (position.time < run.end_time)
    throw std::runtime_error("simulation: max_steps reached before end_time");
  if (output.last_checkpoint().empty())
    output.write_restart(position, state);
  output.finish();
  return {position.step, position.time, output.last_checkpoint()};
}

} // namespace wasl
