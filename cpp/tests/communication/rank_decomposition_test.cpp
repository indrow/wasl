// A periodic triangle mesh split over two and three ranks reproduces the serial
// limited Euler stage, without MPI.
//
// Every rank takes one forward-Euler stage followed by limiting on its local
// mesh, exchanging ghosts through the in-process oracle before the residual and
// again before the limiter. Owned elements see the serial operands in the serial
// order, so they must match to round-off. The initial jump crosses partition and
// periodic faces and triggers the limiter.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

#include "wasl/basis/mode_count.hpp"
#include "wasl/boundaries/periodic_triangle_trace.hpp"
#include "wasl/case/initial_state.hpp"
#include "wasl/communication/halo_layout.hpp"
#include "wasl/communication/in_process_halo_exchange.hpp"
#include "wasl/communication/rank_decomposition.hpp"
#include "wasl/dg/euler/triangle_residual.hpp"
#include "wasl/flux/hllc.hpp"
#include "wasl/limiting/euler_limiter_stencil.hpp"
#include "wasl/limiting/euler_modal_limiter.hpp"
#include "wasl/mesh/prepared/prepare_mesh.hpp"

#include "../runtime/named_box_mesh.hpp"

namespace {

constexpr int kOrder = 2;
constexpr double kTimeStep = 1e-3;
constexpr double kSensorThreshold = 1e-4;
constexpr double kFloor = 1e-10;
constexpr wasl::Euler kEquation{1.4};
constexpr double kTolerance = 1e-14;

// The residual and the limiter on one mesh, serial or rank-local.
struct Stage {
  const wasl::TriangleMesh &mesh;
  wasl::PeriodicTriangleTrace trace;
  wasl::EulerLimiterStencil stencil;
  std::vector<double> state;

  Stage(const wasl::TriangleMesh &mesh_, wasl::PeriodicTriangleTrace trace_,
        const wasl::EulerCase &config)
      : mesh(mesh_), trace(std::move(trace_)),
        stencil(wasl::make_euler_limiter_stencil(mesh, kOrder, trace)),
        state(wasl::initial_coefficients(mesh, config, kEquation)) {}

  void advance() {
    const auto exterior = wasl::periodic_triangle_euler_exterior(
        trace, state, mesh.num_elements(), wasl::triangle_mode_count(kOrder), mesh.faces.size());
    std::vector<double> rhs(state.size());
    wasl::euler_triangle_residual(mesh, kEquation, wasl::hllc_flux, kOrder, state.data(),
                                  exterior.data(), rhs.data());
    for (std::size_t index = 0; index < state.size(); ++index)
      state[index] += kTimeStep * rhs[index];
  }

  void limit() {
    wasl::limit_euler_modal(stencil, kEquation, kSensorThreshold, kFloor, kFloor, state);
  }
};

double split_difference(const wasl::TriangleMesh &mesh, const wasl::EulerCase &config,
                        int rank_count, const std::vector<double> &serial) {
  const auto prepared = wasl::prepare_mesh(mesh);
  const auto trace = wasl::periodic_triangle_trace(mesh, kOrder);
  const auto links = wasl::periodic_links(mesh, trace);
  std::vector<wasl::RankDecomposition<wasl::TriangleMesh>> parts;
  for (int rank = 0; rank < rank_count; ++rank)
    parts.push_back(wasl::decompose_mesh(prepared, mesh, links, rank, rank_count));

  const auto mode_count = wasl::triangle_mode_count(kOrder);
  std::vector<Stage> stages;
  std::vector<wasl::HaloSchedule> schedules;
  std::vector<wasl::HaloLayout> layouts;
  std::vector<std::map<std::int32_t, std::int32_t>> maps;
  for (const auto &part : parts) {
    stages.emplace_back(part.local.mesh, wasl::rank_local_trace(trace, part.local), config);
    schedules.push_back(part.schedule);
    layouts.push_back(wasl::euler_halo_layout({mode_count, part.local.mesh.num_elements()}));
    maps.push_back(part.local.global_to_local);
    // Ghosts must come from the exchange, not from the shared initial state.
    auto &state = stages.back().state;
    for (std::size_t component = 0; component < layouts.back().component_count; ++component)
      for (std::size_t local = part.local.owned_count; local < part.local.mesh.num_elements();
           ++local)
        state[layouts.back().index(component, local)] = std::nan("");
  }
  const auto exchange = [&] {
    std::vector<double *> arrays;
    for (auto &stage : stages)
      arrays.push_back(stage.state.data());
    wasl::exchange_halos_in_process(schedules, layouts, arrays, maps);
  };
  exchange();
  for (auto &stage : stages)
    stage.advance();
  exchange();
  for (auto &stage : stages)
    stage.limit();

  double difference = 0.0;
  std::size_t owned_total = 0;
  const wasl::HaloLayout global = wasl::euler_halo_layout({mode_count, mesh.num_elements()});
  for (int rank = 0; rank < rank_count; ++rank) {
    const auto &part = parts[static_cast<std::size_t>(rank)];
    owned_total += part.owned.size();
    for (std::size_t local = 0; local < part.owned.size(); ++local)
      for (std::size_t component = 0; component < global.component_count; ++component) {
        const double actual =
            stages[static_cast<std::size_t>(rank)]
                .state[layouts[static_cast<std::size_t>(rank)].index(component, local)];
        const double expected =
            serial[global.index(component, static_cast<std::size_t>(part.owned[local]))];
        // Written so a NaN from a missing ghost fails.
        if (!(std::fabs(actual - expected) <= difference))
          difference = std::isnan(actual) ? HUGE_VAL : std::fabs(actual - expected);
      }
  }
  return owned_total == mesh.num_elements() ? difference : HUGE_VAL;
}

} // namespace

int main() {
  const auto mesh = wasl_test::named_box(6);
  wasl::EulerCase config;
  config.dimensions = 2;
  config.polynomial_order = kOrder;
  config.initial_regions = {
      {wasl::EulerRegion::Shape::default_region, 0, 0, 0, 0, 0, {1.0, 0.3, 0.2, 1.0}},
      {wasl::EulerRegion::Shape::circle, 0, 0, 0.1, 0.5, 0.35, {0.4, 0.0, 0.0, 0.3}}};

  Stage serial(mesh, wasl::periodic_triangle_trace(mesh, kOrder), config);
  serial.advance();
  const auto unlimited = serial.state;
  serial.limit();
  const bool limited = serial.state != unlimited;
  const double two = split_difference(mesh, config, 2, serial.state);
  const double three = split_difference(mesh, config, 3, serial.state);
  std::printf("limiter active %d, difference on 2 ranks %.3e, on 3 ranks %.3e\n", limited, two,
              three);
  return limited && two <= kTolerance && three <= kTolerance ? 0 : 1;
}
