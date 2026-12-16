#pragma once
#include "tgs/core.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <queue>

namespace tgs {
// Exact XY KD queries; caller owns stable point storage for this index's lifetime.
template <int Dimensions>
class PointIndex {
 public:
  explicit PointIndex(const Cloud& p) : points_(&p) {
    ids_.resize(p.size());
    std::iota(ids_.begin(), ids_.end(), 0);
    build(0, ids_.size(), 0);
  }
  std::vector<size_t> nearest(const Point& p, size_t count) const {
    std::priority_queue<std::pair<double, size_t>> heap;
    query(0, ids_.size(), 0, p, std::min(count, ids_.size()), heap);
    std::vector<size_t> out(heap.size());
    for (size_t i = out.size(); i > 0; --i) {
      out[i - 1] = heap.top().second;
      heap.pop();
    }
    return out;
  }
  std::vector<size_t> radius(const Point& p, double radius) const {
    std::vector<size_t> out;
    ball(0, ids_.size(), 0, p, radius * radius, out);
    return out;
  }

 private:
  const Cloud* points_;
  std::vector<size_t> ids_;
  void build(size_t lo, size_t hi, int axis) {
    if (lo >= hi) return;
    auto m = (lo + hi) / 2;
    std::nth_element(ids_.begin() + lo, ids_.begin() + m, ids_.begin() + hi,
                     [&](size_t a, size_t b) {
                       return (*points_)[a][axis] != (*points_)[b][axis]
                                  ? (*points_)[a][axis] < (*points_)[b][axis]
                                  : a < b;
                     });
    build(lo, m, (axis + 1) % Dimensions);
    build(m + 1, hi, (axis + 1) % Dimensions);
  }
  void query(size_t lo, size_t hi, int axis, const Point& p, size_t count,
             std::priority_queue<std::pair<double, size_t>>& h) const {
    if (lo >= hi || count == 0) return;
    auto m = (lo + hi) / 2;
    auto id = ids_[m];
    auto q = (*points_)[id];
    double d = 0;
    for (int k = 0; k < Dimensions; ++k) d += (p[k] - q[k]) * (p[k] - q[k]);
    auto entry = std::make_pair(d, id);
    if (h.size() < count)
      h.push(entry);
    else if (entry < h.top()) {
      h.pop();
      h.push(entry);
    }
    double delta = p[axis] - q[axis];
    if (delta < 0) {
      query(lo, m, (axis + 1) % Dimensions, p, count, h);
      if (h.size() < count || delta * delta <= h.top().first)
        query(m + 1, hi, (axis + 1) % Dimensions, p, count, h);
    } else {
      query(m + 1, hi, (axis + 1) % Dimensions, p, count, h);
      if (h.size() < count || delta * delta <= h.top().first)
        query(lo, m, (axis + 1) % Dimensions, p, count, h);
    }
  }
  void ball(size_t lo, size_t hi, int axis, const Point& p, double r2,
            std::vector<size_t>& out) const {
    if (lo >= hi) return;
    auto m = (lo + hi) / 2;
    auto id = ids_[m];
    auto q = (*points_)[id];
    double squared = 0;
    for (int k = 0; k < Dimensions; ++k) squared += (p[k] - q[k]) * (p[k] - q[k]);
    if (squared <= r2) out.push_back(id);
    double delta = p[axis] - q[axis];
    if (delta <= 0 || delta * delta <= r2) ball(lo, m, (axis + 1) % Dimensions, p, r2, out);
    if (delta >= 0 || delta * delta <= r2) ball(m + 1, hi, (axis + 1) % Dimensions, p, r2, out);
  }
};
using XYIndex = PointIndex<2>;
using XYZIndex = PointIndex<3>;
}  // namespace tgs
