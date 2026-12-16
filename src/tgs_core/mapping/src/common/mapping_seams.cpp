#include "tgs/seam_partition.hpp"
#include <cmath>
#include <stdexcept>
namespace tgs {
namespace {
void validLine(Point p) {
  if (!finite(p) || std::hypot(p[0], p[1]) < 1e-8)
    throw std::invalid_argument("A finite nondegenerate planar seam is required");
}
Point scale(Point p, double s) {
  for (auto& v : p) v *= s;
  return p;
}
Point plus(Point a, Point b) {
  for (int k = 0; k < 3; ++k) a[k] += b[k];
  return a;
}
Point normalize(Point p, bool canonical = false) {
  p = scale(p, 1 / std::hypot(p[0], p[1]));
  if (canonical && (p[0] < -1e-12 || (std::abs(p[0]) <= 1e-12 && p[1] < 0))) p = scale(p, -1);
  return p;
}
double norm(Point p) { return std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]); }
Geometry clip(const Geometry& g, Point p) {
  if (std::abs(p[0]) + std::abs(p[1]) < 1e-12) return p[2] <= 0 ? g : Geometry();
  return g.halfPlane(p[0], p[1], p[2]);
}
}  // namespace
void SeamClip::validate() const {
  if (target != source + 1)
    throw std::invalid_argument("Seam clips require consecutive source intervals");
  if (!overlap.valid()) throw std::invalid_argument("Invalid seam mutual footprint");
  validLine(line);
  validLine(source_keep);
  validLine(target_keep);
}
Point SeamClip::retainedSide(int id) const {
  if (id == source) return source_keep;
  if (id == target) return target_keep;
  throw std::invalid_argument("Region not incident to seam");
}
Geometry nearestSeamWindow(const Geometry& domain, Point own, Point other) {
  validLine(own);
  validLine(other);
  own = normalize(own);
  other = normalize(other);
  auto minus = plus(own, scale(other, -1)), sum = plus(own, other);
  return Geometry::unite(
      {clip(clip(domain, minus), scale(sum, -1)), clip(clip(domain, scale(minus, -1)), sum)});
}
SeamPartition partitionIncidentSeams(const std::map<int, Geometry>& domains,
                                     const std::vector<SeamClip>& seams) {
  std::map<int, std::vector<const SeamClip*>> incident;
  for (auto entry : domains) incident[entry.first] = {};
  std::set<std::pair<int, int>> seen;
  for (const auto& seam : seams) {
    seam.validate();
    if (!seen.insert({seam.source, seam.target}).second)
      throw std::invalid_argument("Duplicate source join clip");
    for (int id : {seam.source, seam.target}) {
      auto found = incident.find(id);
      if (found == incident.end()) throw std::invalid_argument("Seam refers to absent region");
      found->second.push_back(&seam);
    }
  }
  SeamPartition result;
  for (const auto& entry : domains) {
    int id = entry.first;
    const auto& domain = entry.second;
    const auto& specs = incident.at(id);
    if (!domain.valid()) throw std::invalid_argument("Invalid finite supported domain");
    if (specs.size() > 2)
      throw std::invalid_argument("Source interval has more than two incident joins");
    auto& evidence = result.evidence[id];
    evidence["method"] = "incident_seam_line_voronoi_and_finite_overlap";
    evidence["incident_clips"] = Json::UInt64(specs.size());
    evidence["original_area_m2"] = domain.area();
    evidence["physical_support_added"] = false;
    evidence["clearance_verified"] = false;
    if (specs.empty())
      result.domains[id] = domain;
    else if (specs.size() == 2 &&
             norm(plus(normalize(specs[0]->line, true),
                       scale(normalize(specs[1]->line, true), -1))) < 1e-10 &&
             norm(plus(normalize(specs[0]->retainedSide(id)),
                       normalize(specs[1]->retainedSide(id)))) < 1e-10) {
      result.domains[id] = domain;
      evidence["status"] = "coincident_opposite_clip_sides_unresolved";
    } else {
      std::vector<Geometry> pieces;
      for (size_t i = 0; i < specs.size(); ++i) {
        const auto& seam = *specs[i];
        auto window =
            specs.size() == 1 ? domain : nearestSeamWindow(domain, seam.line, specs[1 - i]->line);
        auto local = window.intersection(seam.overlap);
        pieces.push_back(
            Geometry::unite({window.difference(seam.overlap), clip(local, seam.retainedSide(id))}));
      }
      result.domains[id] = Geometry::unite(pieces);
    }
    evidence["final_area_m2"] = result.domains[id].area();
    evidence["added_support_area_m2"] = result.domains[id].difference(domain).area();
    if (evidence["added_support_area_m2"].asDouble() > 1e-10 * std::max(1., domain.area()))
      throw std::runtime_error("Seam partition created new support");
  }
  return result;
}
}  // namespace tgs
