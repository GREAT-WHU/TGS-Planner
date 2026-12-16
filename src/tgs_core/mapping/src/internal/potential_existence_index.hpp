#pragma once
#include "tgs/core.hpp"
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace tgs {
// An index over immutable observations, not a new map representation. A box
// bounds the affine residual z-(a*x+b*y+c). Only provably disjoint boxes are
// discarded; original point/normal/geometry predicates remain at the caller.
class PotentialExistenceIndex {
 public:
  struct Query {
    Point plane;
    double lower, upper;
    std::array<double, 4> xy{{-INFINITY, -INFINITY, INFINITY, INFINITY}};
  };
  explicit PotentialExistenceIndex(const Cloud& points) : points_(&points) {
    ids_.resize(points.size());
    std::iota(ids_.begin(), ids_.end(), 0);
    initialize();
  }
  PotentialExistenceIndex(const Cloud& points, std::vector<size_t> ids)
      : points_(&points), ids_(std::move(ids)) { initialize(); }
  std::vector<size_t> candidates(const Query& query) const {
    if (!(query.lower <= query.upper) || !(query.xy[0] <= query.xy[2]) ||
        !(query.xy[1] <= query.xy[3]) || !finite(query.plane))
      throw std::invalid_argument("Invalid affine candidate query");
    std::vector<size_t> output;
    if (!nodes_.empty()) visit(0, query, output);
    // Original RAW order is part of the fitting and Delaunay input contract.
    std::sort(output.begin(), output.end());
    return output;
  }
  size_t pointCount() const { return ids_.size(); }
  // Stop at the first exact match: no evidence used by authority construction
  // or observation insertion is returned or reordered by this Boolean query.
  template<class Predicate>
  bool any(const Query& query, const Predicate& predicate,
           size_t& point_tests, size_t& node_tests) const {
    if (!(query.lower <= query.upper) || !(query.xy[0] <= query.xy[2]) ||
        !(query.xy[1] <= query.xy[3]) || !finite(query.plane))
      throw std::invalid_argument("Invalid potential existence query");
    return !nodes_.empty() && visitAny(0, query, predicate, point_tests, node_tests);
  }
 private:
  struct Node {
    std::array<double, 6> bounds;
    size_t begin, end, left = size_t(-1), right = size_t(-1);
  };
  const Cloud* points_;
  std::vector<size_t> ids_;
  std::vector<Node> nodes_;
  void initialize() {
    for (auto id : ids_)
      if (id >= points_->size() || !finite((*points_)[id]))
        throw std::invalid_argument("Finite, in-range indexed observation required");
    if (ids_.empty()) return;
    nodes_.reserve(ids_.size() / 8 + 1);
    build(0, ids_.size());
  }
  size_t build(size_t begin, size_t end) {
    Node node;
    node.begin = begin; node.end = end;
    node.bounds = {{INFINITY, INFINITY, INFINITY, -INFINITY, -INFINITY, -INFINITY}};
    for (size_t k = begin; k < end; ++k) {
      const auto& point = (*points_)[ids_[k]];
      for (int axis = 0; axis < 3; ++axis) {
        node.bounds[axis] = std::min(node.bounds[axis], point[axis]);
        node.bounds[axis + 3] = std::max(node.bounds[axis + 3], point[axis]);
      }
    }
    const size_t index = nodes_.size(); nodes_.push_back(node);
    // Leaf size controls dispatch only. No observation count or map extent is capped.
    if (end - begin <= 32) return index;
    int axis = 0;
    for (int k = 1; k < 3; ++k)
      if ((long double)node.bounds[k+3] - node.bounds[k] >
          (long double)node.bounds[axis+3] - node.bounds[axis]) axis = k;
    const size_t middle = begin + (end-begin)/2;
    std::nth_element(ids_.begin()+begin, ids_.begin()+middle, ids_.begin()+end,
        [&](size_t a, size_t b) {
          return (*points_)[a][axis] != (*points_)[b][axis]
              ? (*points_)[a][axis] < (*points_)[b][axis] : a < b;
        });
    const auto left = build(begin, middle), right = build(middle, end);
    nodes_[index].left = left; nodes_[index].right = right;
    return index;
  }
  static bool excluded(const Node& node, const Query& query) {
    const auto& b = node.bounds;
    if (b[3] < query.xy[0] || b[0] > query.xy[2] ||
        b[4] < query.xy[1] || b[1] > query.xy[3]) return true;
    long double low = (long double)b[2] - query.plane[2];
    long double high = (long double)b[5] - query.plane[2];
    long double scale = 1 + std::abs((long double)b[2]) +
                        std::abs((long double)b[5]) + std::abs((long double)query.plane[2]);
    for (int axis=0; axis<2; ++axis) {
      const long double first = (long double)query.plane[axis] * b[axis];
      const long double last = (long double)query.plane[axis] * b[axis+3];
      low -= std::max(first,last); high -= std::min(first,last);
      scale += std::abs(first)+std::abs(last);
    }
    // Covers the rounding error of the original double planeHeight expression,
    // including cancellation, underflow and queries on an exact admission edge.
    const long double margin = 64 * (long double)DBL_EPSILON * scale;
    return high + margin < query.lower || low - margin > query.upper;
  }
  void visit(size_t index, const Query& query, std::vector<size_t>& output) const {
    const auto& node = nodes_[index];
    if (excluded(node, query)) return;
    if (node.left == size_t(-1)) {
      for (size_t k=node.begin; k<node.end; ++k) {
        const auto id=ids_[k]; const auto& p=(*points_)[id];
        if (p[0]>=query.xy[0] && p[0]<=query.xy[2] &&
            p[1]>=query.xy[1] && p[1]<=query.xy[3]) output.push_back(id);
      }
      return;
    }
    visit(node.left, query, output); visit(node.right, query, output);
  }
  template<class Predicate>
  bool visitAny(size_t index, const Query& query, const Predicate& predicate,
                size_t& point_tests, size_t& node_tests) const {
    ++node_tests;
    const auto& node = nodes_[index];
    if (excluded(node, query)) return false;
    if (node.left == size_t(-1)) {
      for (size_t k=node.begin; k<node.end; ++k) {
        ++point_tests;
        const auto id=ids_[k]; const auto& p=(*points_)[id];
        if (p[0]>=query.xy[0] && p[0]<=query.xy[2] &&
            p[1]>=query.xy[1] && p[1]<=query.xy[3] && predicate(id)) return true;
      }
      return false;
    }
    return visitAny(node.left, query, predicate, point_tests, node_tests) ||
           visitAny(node.right, query, predicate, point_tests, node_tests);
  }
};
}  // namespace tgs
