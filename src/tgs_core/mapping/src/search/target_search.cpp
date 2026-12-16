// Target-directed shortest path on the Python planner's exact weighted CSR.
// Geometry and obstacle admission remain in the caller. No approximation or
// weighted heuristic is used: h is a lower bound on the remaining edge cost.
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <vector>

namespace {
struct Item { double f, g; std::int64_t node; };
struct Later {
  bool operator()(const Item& a, const Item& b) const {
    if (a.f != b.f) return a.f > b.f;
    if (a.g != b.g) return a.g < b.g;
    return a.node > b.node;
  }
};
template<class Index>
int search(std::int64_t n, const Index* offsets, const Index* indices,
           const double* weights, const Index* link_offsets, const Index* link_indices,
           const double* link_weights, const double* h, std::int64_t source,
           std::int64_t target, double seconds, std::int64_t* parent,
           double* cost, std::uint64_t* expanded) {
  using Clock = std::chrono::steady_clock;
  const auto deadline = Clock::now() + std::chrono::duration<double>(seconds);
  const double inf = std::numeric_limits<double>::infinity();
  *cost = inf; *expanded = 0;
  if (seconds <= 0) return 2;
  std::vector<double> distance(n, inf);
  std::fill(parent, parent + n, -1);
  std::priority_queue<Item, std::vector<Item>, Later> queue;
  distance[source] = 0;
  queue.push({h[source], 0, source});
  std::uint64_t examined = 0, popped = 0;
  while (!queue.empty()) {
    if ((popped++ & 255) == 0 && Clock::now() >= deadline) return 2;
    const Item item = queue.top(); queue.pop();
    const auto u = item.node;
    if (item.g != distance[u]) continue;
    ++*expanded;
    if (u == target) { *cost = distance[u]; return 1; }
    for (int segment = 0; segment < (link_offsets ? 2 : 1); ++segment) {
      const auto* row_offsets = segment ? link_offsets : offsets;
      const auto* row_indices = segment ? link_indices : indices;
      const auto* row_weights = segment ? link_weights : weights;
      for (Index k = row_offsets[u]; k < row_offsets[u + 1]; ++k) {
      if ((examined++ & 4095) == 0 && Clock::now() >= deadline) return 2;
      const double weight = row_weights[k];
      if (!std::isfinite(weight)) continue;
      const auto v = row_indices[k];
      const double candidate = item.g + weight;
      if (candidate < distance[v]) {
        distance[v] = candidate; parent[v] = u;
        queue.push({candidate + h[v], candidate, v});
      }
      }
    }
  }
  return 0;
}
}

extern "C" int tgs_target_search_abi() { return 2; }
#define EXPORT(NAME, TYPE) \
extern "C" int NAME(std::int64_t n, const TYPE* offsets, const TYPE* indices, \
  const double* weights, const double* h, std::int64_t source, std::int64_t target, \
  double seconds, std::int64_t* parent, double* cost, std::uint64_t* expanded) { \
  try { return search(n, offsets, indices, weights, (const TYPE*)nullptr, (const TYPE*)nullptr, (const double*)nullptr, h, source, target, seconds, parent, cost, expanded); } \
  catch (...) { return -1; } \
}
EXPORT(tgs_target_search_i32, std::int32_t)
EXPORT(tgs_target_search_i64, std::int64_t)

#define EXPORT_ATTACHED(NAME, TYPE) \
extern "C" int NAME(std::int64_t n, const TYPE* offsets, const TYPE* indices, \
  const double* weights, const TYPE* link_offsets, const TYPE* link_indices, \
  const double* link_weights, const double* h, std::int64_t source, std::int64_t target, \
  double seconds, std::int64_t* parent, double* cost, std::uint64_t* expanded) { \
  try { return search(n, offsets, indices, weights, link_offsets, link_indices, link_weights, h, source, target, seconds, parent, cost, expanded); } \
  catch (...) { return -1; } \
}
EXPORT_ATTACHED(tgs_attached_search_i32, std::int32_t)
EXPORT_ATTACHED(tgs_attached_search_i64, std::int64_t)
