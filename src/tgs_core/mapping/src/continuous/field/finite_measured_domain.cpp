#include "finite_measured_domain.hpp"
#include "tgs/triangulation.hpp"
#include "spatial.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tgs { namespace measured_domain { namespace {
struct Observation {
  XY xy;
  std::size_t row;
};

double height(const Point& plane, const Point& p) {
  // Keep the old planeHeight expression order; build with -ffp-contract=off.
  return (p[0] * plane[0] + p[1] * plane[1]) + plane[2];
}

long double orientation(const Point& a, const Point& b, const XY& q) {
  return (static_cast<long double>(b[0]) - a[0]) *
             (static_cast<long double>(q[1]) - a[1]) -
         (static_cast<long double>(b[1]) - a[1]) *
             (static_cast<long double>(q[0]) - a[0]);
}

Bounds bounds(const Cloud& xy, const Face& f) {
  const auto& a = xy[f[0]];
  const auto& b = xy[f[1]];
  const auto& c = xy[f[2]];
  return {{std::min({a[0], b[0], c[0]}), std::min({a[1], b[1], c[1]}),
           std::max({a[0], b[0], c[0]}), std::max({a[1], b[1], c[1]})}};
}
}  // namespace

Point FiniteMeasuredDomain::surfaceVertex(std::size_t vertex) const {
  auto p = vertices_xy.at(vertex);
  p[2] = height(plane, p);
  return p;
}

bool closedTriangleContainsXY(const Point& a, const Point& b, const Point& c,
                              const XY& q) {
  if (!std::isfinite(q[0]) || !std::isfinite(q[1])) return false;
  const long double area = orientation(a, b, {{c[0], c[1]}});
  if (area == 0) return false;
  const long double ab = orientation(a, b, q), bc = orientation(b, c, q),
                    ca = orientation(c, a, q);
  return area > 0 ? ab >= 0 && bc >= 0 && ca >= 0
                  : ab <= 0 && bc <= 0 && ca <= 0;
}

bool FiniteMeasuredDomain::faceContainsXY(std::size_t face, const XY& q) const {
  const auto& f = faces.at(face);
  const auto& b = face_bounds.at(face);
  if (q[0] < b[0] || q[1] < b[1] || q[0] > b[2] || q[1] > b[3]) return false;
  return closedTriangleContainsXY(vertices_xy[f[0]], vertices_xy[f[1]],
                                  vertices_xy[f[2]], q);
}

FiniteMeasuredDomain buildFiniteMeasuredDomain(
    const Cloud& raw, const Cloud& normals, const std::vector<std::size_t>& rows,
    const Point& plane, bool density) {
  if (raw.size() != normals.size())
    throw std::invalid_argument("Finite measured domain requires aligned RAW/normals");
  for (double v : plane)
    if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite measured-domain plane");

  FiniteMeasuredDomain result;
  result.plane = plane;
  result.statistics.input_rows = rows.size();
  std::vector<Observation> accepted;
  accepted.reserve(rows.size());
  for (auto row : rows) {
    if (row >= raw.size()) throw std::out_of_range("Measured-domain local row is outside RAW");
    const auto& p = raw[row];
    if (std::abs(p[2] - height(plane, p)) <= .065 && std::abs(normals[row][2]) >= .8)
      accepted.push_back({{{p[0], p[1]}}, row});
  }
  result.statistics.compatible_rows = accepted.size();
  std::stable_sort(accepted.begin(), accepted.end(),
                   [](const Observation& a, const Observation& b) { return a.xy < b.xy; });
  result.vertices_xy.reserve(accepted.size());
  result.support_offsets.reserve(accepted.size() + 1);
  result.support_rows.reserve(accepted.size());
  for (std::size_t begin = 0; begin < accepted.size();) {
    std::size_t end = begin + 1;
    while (end < accepted.size() && accepted[end].xy == accepted[begin].xy) ++end;
    const auto& p = accepted[begin].xy;
    result.vertices_xy.push_back({{p[0], p[1], 0.}});
    for (std::size_t i = begin; i < end; ++i) result.support_rows.push_back(accepted[i].row);
    result.support_offsets.push_back(result.support_rows.size());
    begin = end;
  }
  result.statistics.unique_vertices = result.vertices_xy.size();
  if (result.vertices_xy.size() < std::size_t(density ? 9 : 3)) return result;

  const auto candidates = triangulateXY(result.vertices_xy);
  result.statistics.delaunay_faces = candidates.size();
  if (density) {
    result.density_scale.resize(result.vertices_xy.size());
    XYIndex index(result.vertices_xy);
    for (std::size_t i = 0; i < result.vertices_xy.size(); ++i) {
      const auto ids = index.nearest(result.vertices_xy[i], 9);
      const auto& q = result.vertices_xy[ids.back()];
      const auto& p = result.vertices_xy[i];
      result.density_scale[i] = std::hypot(q[0] - p[0], q[1] - p[1]);
    }
  }
  result.faces.reserve(candidates.size());
  result.face_bounds.reserve(candidates.size());
  for (auto face : candidates) {
    bool good = true;
    for (int k = 0; k < 3; ++k) {
      const auto a = face[k], b = face[(k + 1) % 3];
      const double bound = density ? std::min(.65, std::max(.24, 1.6 *
          std::min(result.density_scale[a], result.density_scale[b]))) : .30;
      const auto& p = result.vertices_xy[a];
      const auto& q = result.vertices_xy[b];
      if (std::hypot(p[0] - q[0], p[1] - q[1]) > bound + 1e-9) good = false;
    }
    if (good) {
      result.faces.push_back(face);
      result.face_bounds.push_back(bounds(result.vertices_xy, face));
    } else {
      ++result.statistics.rejected_edge_faces;
    }
  }
  return result;
}

}}  // namespace tgs::measured_domain
