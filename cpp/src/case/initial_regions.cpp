#include "case/initial_regions.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace wasl {
namespace {

bool inside_circle(double x, double y, double center_x, double center_y, double radius) {
  const auto dx = x - center_x;
  const auto dy = y - center_y;
  return dx * dx + dy * dy <= radius * radius;
}

EulerPrimitive density_wave(const EulerRegion &region, double x) {
  auto state = region.value;
  state.density += region.amplitude * std::sin(2.0 * std::numbers::pi * x);
  return state;
}

// Radial balance dp/dr = rho u_theta^2 / r with uniform entropy gives
//   T / T_inf = 1 - (gamma - 1) / (2 c_inf^2) (amplitude / 2 pi)^2 exp(1 - r^2).
EulerPrimitive isentropic_vortex(const EulerRegion &region, double heat_capacity_ratio, double x,
                                 double y) {
  const auto &free_stream = region.value;
  const auto dx = (x - region.center_x) / region.radius;
  const auto dy = (y - region.center_y) / region.radius;
  const auto swirl =
      region.amplitude / (2.0 * std::numbers::pi) * std::exp(0.5 * (1.0 - dx * dx - dy * dy));
  const auto sound_speed_squared = heat_capacity_ratio * free_stream.pressure / free_stream.density;
  const auto temperature =
      1.0 - (heat_capacity_ratio - 1.0) / (2.0 * sound_speed_squared) * swirl * swirl;
  const auto density_ratio = std::pow(temperature, 1.0 / (heat_capacity_ratio - 1.0));
  return {free_stream.density * density_ratio, free_stream.velocity_x - swirl * dy,
          free_stream.velocity_y + swirl * dx, free_stream.pressure * density_ratio * temperature};
}

} // namespace

double scalar_initial_value(const ScalarAdvectionCase &config, double x) {
  if (config.initial_sine)
    return config.initial_sine_amplitude * std::sin(2.0 * std::numbers::pi * x);
  for (const auto &region : config.initial_intervals) {
    if (x >= region.lower && x <= region.upper)
      return region.value;
  }
  return config.initial_default;
}

double scalar_initial_value(const ScalarAdvectionCase &config, double x, double y) {
  if (config.initial_sine)
    return config.initial_sine_amplitude * std::sin(2.0 * std::numbers::pi * x) *
           std::sin(2.0 * std::numbers::pi * y);
  for (const auto &region : config.initial_circles) {
    if (!inside_circle(x, y, region.center_x, region.center_y, region.radius))
      continue;
    if (region.profile == ScalarCircle::Profile::flat)
      return region.value;
    const auto distance = std::hypot(x - region.center_x, y - region.center_y);
    return region.value + (config.initial_default - region.value) * distance / region.radius;
  }
  return config.initial_default;
}

// The first containing interval or circle wins; the default fills the rest.
EulerPrimitive euler_initial_value(const EulerCase &config, double x, double y) {
  const EulerRegion *fallback = nullptr;
  for (const auto &region : config.initial_regions) {
    switch (region.shape) {
    case EulerRegion::Shape::default_region:
      fallback = &region;
      break;
    case EulerRegion::Shape::interval:
      if (x >= region.lower && x <= region.upper)
        return region.value;
      break;
    case EulerRegion::Shape::circle:
      if (inside_circle(x, y, region.center_x, region.center_y, region.radius))
        return region.value;
      break;
    case EulerRegion::Shape::sine:
      return density_wave(region, x);
    case EulerRegion::Shape::vortex:
      return isentropic_vortex(region, config.heat_capacity_ratio, x, y);
    }
  }
  if (fallback == nullptr)
    throw std::runtime_error("simulation: Euler initial state requires a default region");
  return fallback->value;
}

} // namespace wasl
