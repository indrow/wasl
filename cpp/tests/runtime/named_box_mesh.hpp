// An irregular unit-box triangle mesh whose sides are the physical curves
// "left", "right", "bottom", and "top", shared by the case-level tests.

#pragma once

#include <cmath>
#include <cstdint>

#include "wasl/mesh/msh/msh_document.hpp"
#include "wasl/mesh/triangle/build_triangle_mesh.hpp"
#include "wasl/mesh/triangle/triangle_mesh.hpp"

namespace wasl_test {

inline wasl::TriangleMesh named_box(int n) {
  constexpr int left = 2, right = 3, bottom = 4, top = 5;
  wasl::MshDocument document;
  document.physical_names = {
      {1, left, "left"}, {1, right, "right"}, {1, bottom, "bottom"}, {1, top, "top"}};
  for (const int side : {left, right, bottom, top})
    document.curve_entities.push_back({side, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, {side}, {}});
  document.surface_entities.push_back({1, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, {1}, {}});
  const auto id = [n](int i, int j) { return static_cast<std::int64_t>(j * (n + 1) + i + 1); };
  for (int j = 0; j <= n; ++j) {
    for (int i = 0; i <= n; ++i) {
      double x = static_cast<double>(i) / n;
      double y = static_cast<double>(j) / n;
      if (i > 0 && i < n && j > 0 && j < n) {
        x += 0.2 / n * std::sin(3.0 * i + 5.0 * j);
        y += 0.2 / n * std::cos(2.0 * i - 7.0 * j);
      }
      document.nodes.push_back({id(i, j), 2, 1, x, y, 0.0});
    }
  }
  std::int64_t tag = 1;
  const auto add_edge = [&](int side, std::int64_t a, std::int64_t b) {
    document.elements.push_back({tag++, 1, side, wasl::msh_line_element, {a, b}});
  };
  const auto add_triangle = [&](std::int64_t a, std::int64_t b, std::int64_t c) {
    document.elements.push_back({tag++, 2, 1, wasl::msh_triangle_element, {a, b, c}});
  };
  for (int k = 0; k < n; ++k) {
    add_edge(bottom, id(k, 0), id(k + 1, 0));
    add_edge(top, id(k, n), id(k + 1, n));
    add_edge(left, id(0, k), id(0, k + 1));
    add_edge(right, id(n, k), id(n, k + 1));
  }
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      if ((i + j) % 2 == 0) {
        add_triangle(id(i, j), id(i + 1, j), id(i + 1, j + 1));
        add_triangle(id(i, j), id(i + 1, j + 1), id(i, j + 1));
      } else {
        add_triangle(id(i, j), id(i + 1, j), id(i, j + 1));
        add_triangle(id(i + 1, j), id(i + 1, j + 1), id(i, j + 1));
      }
    }
  }
  return wasl::build_triangle_mesh(document);
}

} // namespace wasl_test
