#pragma once
#include "tgs/geometry.hpp"
#include <cstdint>
#include <limits>
#include <queue>
#include <set>
#include <stdexcept>

namespace tgs {
struct MappingMask {
  size_t width = 0, height = 0;
  std::vector<uint8_t> cells;
  MappingMask() = default;
  MappingMask(size_t w, size_t h, bool value = false) : width(w), height(h) {
    if (w > static_cast<size_t>(std::numeric_limits<long>::max()) ||
        h > static_cast<size_t>(std::numeric_limits<long>::max()) ||
        (w && h > cells.max_size() / w))
      throw std::overflow_error("Mapping mask exceeds addressable storage");
    cells.assign(w * h, value);
  }
  bool at(long x, long y) const {
    return x >= 0 && y >= 0 && size_t(x) < width && size_t(y) < height &&
           cells[size_t(y) * width + size_t(x)];
  }
  MappingMask morphology(int radius, bool dilation, bool cross = false) const {
    if (radius < 0 || radius > 1000) throw std::invalid_argument("Invalid morphology radius");
    MappingMask out(width, height);
    std::vector<std::pair<int, int>> offsets;
    for (int y = -radius; y <= radius; ++y)
      for (int x = -radius; x <= radius; ++x)
        if (cross ? std::abs(x) + std::abs(y) <= radius : x * x + y * y <= radius * radius)
          offsets.emplace_back(x, y);
    for (size_t y = 0; y < height; ++y)
      for (size_t x = 0; x < width; ++x) {
        bool value = !dilation;
        for (auto d : offsets) {
          bool bit = at(long(x) + d.first, long(y) + d.second);
          if (bit == dilation) {
            value = dilation;
            break;
          }
        }
        out.cells[y * width + x] = value;
      }
    return out;
  }
  MappingMask dilated(int radius = 1, bool cross = false) const {
    return morphology(radius, true, cross);
  }
  MappingMask closed(int radius) const {
    return morphology(radius, true).morphology(radius, false);
  }
  size_t count() const {
    size_t n = 0;
    for (auto c : cells) n += c;
    return n;
  }
  Geometry polygon(const Point& origin, double resolution) const {
    std::vector<Geometry> rectangles;
    for (size_t y = 0; y < height; ++y) {
      size_t x = 0;
      while (x < width) {
        while (x < width && !cells[y * width + x]) ++x;
        auto first = x;
        while (x < width && cells[y * width + x]) ++x;
        if (x > first)
          rectangles.push_back(Geometry::box(origin[0] + first * resolution,
                                             origin[1] + y * resolution, origin[0] + x * resolution,
                                             origin[1] + (y + 1) * resolution));
      }
    }
    return Geometry::unite(rectangles).simplify(resolution / 4);
  }
};
inline MappingMask maskBinary(const MappingMask& a, const MappingMask& b, char operation) {
  if (a.width != b.width || a.height != b.height)
    throw std::invalid_argument("Mask shape mismatch");
  MappingMask out(a.width, a.height);
  for (size_t i = 0; i < a.cells.size(); ++i)
    out.cells[i] = operation == '&'   ? (a.cells[i] && b.cells[i])
                   : operation == '|' ? (a.cells[i] || b.cells[i])
                                      : (a.cells[i] && !b.cells[i]);
  return out;
}
inline MappingMask operator&(const MappingMask& a, const MappingMask& b) {
  return maskBinary(a, b, '&');
}
inline MappingMask operator|(const MappingMask& a, const MappingMask& b) {
  return maskBinary(a, b, '|');
}
inline MappingMask operator-(const MappingMask& a, const MappingMask& b) {
  return maskBinary(a, b, '-');
}
inline MappingMask operator~(MappingMask a) {
  for (auto& c : a.cells) c = !c;
  return a;
}
struct MaskComponents {
  std::vector<int> labels;
  std::vector<std::vector<size_t>> members;
  std::set<int> exterior;
  explicit MaskComponents(const MappingMask& mask) : labels(mask.cells.size(), 0), members(1) {
    for (size_t i = 0; i < labels.size(); ++i) {
      if (!mask.cells[i] || labels[i]) continue;
      if (members.size() > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("Mapping component id exceeds its integer representation");
      int id = static_cast<int>(members.size());
      members.emplace_back();
      std::queue<size_t> queue;
      queue.push(i);
      labels[i] = id;
      while (!queue.empty()) {
        auto k = queue.front();
        queue.pop();
        members[id].push_back(k);
        size_t x = k % mask.width, y = k / mask.width;
        if (x == 0 || y == 0 || x + 1 == mask.width || y + 1 == mask.height) exterior.insert(id);
        for (auto delta : std::array<std::pair<int, int>, 4>{{{-1, 0}, {1, 0}, {0, -1}, {0, 1}}}) {
          long nx = long(x) + delta.first, ny = long(y) + delta.second;
          if (mask.at(nx, ny)) {
            size_t n = size_t(ny) * mask.width + size_t(nx);
            if (!labels[n]) {
              labels[n] = id;
              queue.push(n);
            }
          }
        }
      }
    }
  }
};
}  // namespace tgs
