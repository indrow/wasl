// Where one element's values live in a rank-local coefficient array, so one
// exchange serves both the scalar and the Euler layouts.

#pragma once

#include <cstddef>

#include "wasl/dg/modal_layout.hpp"
#include "wasl/equations/euler/euler.hpp"

namespace wasl {

// Component c of local element e is at index c * component_stride +
// e * element_stride. A component is one mode of one variable.
struct HaloLayout {
  std::size_t component_count;
  std::size_t component_stride;
  std::size_t element_stride;

  std::size_t index(std::size_t component, std::size_t element) const noexcept {
    return component * component_stride + element * element_stride;
  }
};

// U[element][mode]
inline HaloLayout scalar_halo_layout(std::size_t mode_count) noexcept {
  return {mode_count, 1, mode_count};
}

// U[variable][mode][element]
inline HaloLayout euler_halo_layout(const ModalLayout &layout) noexcept {
  return {Euler::variable_count * layout.mode_count, layout.element_count, 1};
}

} // namespace wasl
