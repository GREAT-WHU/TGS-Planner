#pragma once
#include "tgs/walk_surface.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <set>

namespace tgs {
// Use immutable neighbours: a correction cannot authorize another correction.
// The candidate must have ordered flanks, a bounded secant, and distinct raw
// returns at intermediate heights. Never add a station or modify its XY.
template<class Index>
inline void reviewStairIntervals(WalkSurface& out, const Cloud& raw, const Cloud& normals,
                                 const WalkParameters& p, const Index& tree) {
  if (!p.enable_stair_bridge || out.path.size() < 4) return;
  const Cloud source = out.path;
  const auto distance = [](const Point& a, const Point& b) {
    return std::hypot(a[0]-b[0], a[1]-b[1]);
  };
  const auto valid = [&](const Point& a, const Point& b) {
    const double d = distance(a,b);
    return d > .02 && d <= p.maximum_source_step &&
           std::abs(a[2]-b[2]) <= p.maximum_source_height_step + d*p.maximum_source_grade;
  };
  for (size_t i = 2; i+1 < source.size(); ++i) {
    const Point &u=source[i-2], &a=source[i-1], &b=source[i], &v=source[i+1];
    if (valid(a,b)) continue;
    auto& audit = out.ground_report["stair_review"].append(Json::Value(Json::objectValue));
    audit["interval"] = Json::UInt64(i-1);
    audit["decision"] = "geometry_rejected";
    const double len=distance(a,b), rise=b[2]-a[2], sign=rise>0 ? 1. : -1.;
    if (len<=.02 || len>p.stair_max_span || len>p.maximum_source_step ||
        std::abs(rise)>p.stair_max_single_step_dz || !valid(u,a) || !valid(b,v) ||
        out.path[i-2]!=u || (a[2]-u[2])*sign<p.stair_min_flank_rise ||
        (v[2]-b[2])*sign<p.stair_min_flank_rise) continue;
    const double dx=(b[0]-a[0])/len, dy=(b[1]-a[1])/len;
    const auto along=[&](const Point& q){return (q[0]-a[0])*dx+(q[1]-a[1])*dy;};
    if (along(u)>=0 || along(v)<=len) continue;
    const double d=distance(u,a), e=distance(b,v), arc=d+len+e;
    const double grade=(v[2]-u[2])/arc;
    if (std::abs(grade)>p.stair_window_max_grade) continue;
    Point left=a, right=b;
    left[2]=u[2]+(d/arc)*(v[2]-u[2]);
    right[2]=u[2]+((d+len)/arc)*(v[2]-u[2]);
    audit["left_dz"]=left[2]-a[2];
    audit["right_dz"]=right[2]-b[2];
    if (std::abs(left[2]-a[2])>p.stair_max_shift || std::abs(right[2]-b[2])>p.stair_max_shift ||
        !valid(u,left) || !valid(left,right) || !valid(right,v)) continue;

    audit["decision"]="insufficient_treads";
    // A pitch-biased sensor may shift the observed flight vertically. Fit one
    // common residual to all quarters instead of widening every point window.
    struct Return { Point q; double side, offset; size_t bin; bool tread; };
    std::vector<Return> rows;
    const Point mid{(a[0]+b[0])*.5,(a[1]+b[1])*.5,0};
    const double band=p.stair_witness_dz;
    for (auto k : tree.radius(mid,std::hypot(len*.5,p.stair_witness_width))) {
      const auto& q=raw[k];
      const double t=along(q)/len, y=(q[1]-a[1])*dx-(q[0]-a[0])*dy;
      if (t<0 || t>=1 || std::abs(y)>p.stair_witness_width ||
          (q[2]-a[2])*sign<=p.stair_min_flank_rise ||
          (b[2]-q[2])*sign<=p.stair_min_flank_rise) continue;
      const double offset=q[2]-left[2]-t*(right[2]-left[2]);
      if (std::abs(offset)>band+p.stair_max_shift) continue;
      rows.push_back({q,y,offset,size_t(t*4),std::abs(normals[k][2])>=p.stair_min_normal_z});
    }
    audit["candidates"]=Json::UInt64(rows.size());
    bool supported=false;
    // Probe bounded common offsets, smallest correction first.
    const int probes=int(std::ceil(p.stair_max_shift/band*2.0));
    for (int j=0; j<=2*probes && !supported; ++j) {
      const double bias=(j%2 ? 1. : -1.)*((j+1)/2)*p.stair_max_shift/probes;
      std::array<std::set<Point>,4> hits;
      std::array<size_t,4> horizontal{};
      std::array<std::vector<double>,2> tread_z;
      bool positive=false,negative=false;
      for (const auto& row:rows) {
        if (std::abs(row.offset-bias)>band || !hits[row.bin].insert(row.q).second) continue;
        positive |= row.side>p.stair_min_lateral;
        negative |= row.side< -p.stair_min_lateral;
        if (row.tread) {
          ++horizontal[row.bin];
          tread_z[row.bin/2].push_back(row.q[2]*sign);
        }
      }
      if (!negative || !positive || tread_z[0].empty() || tread_z[1].empty()) continue;
      for (auto& group:tread_z) std::sort(group.begin(),group.end());
      const double progress=tread_z[1][tread_z[1].size()/2]-tread_z[0][tread_z[0].size()/2];
      if (progress<p.stair_min_flank_rise) continue;
      supported=true;
      for (const auto& group:hits) supported &= group.size()>=size_t(p.stair_min_samples);
      if (!supported) continue;
      audit["common_offset"]=bias;
      audit["tread_progress"]=progress;
      for (size_t k=0;k<hits.size();++k) {
        audit["distinct_returns"].append(Json::UInt64(hits[k].size()));
        audit["tread_returns"].append(Json::UInt64(horizontal[k]));
      }
    }

    if (!supported) continue;
    out.path[i-1]=left;
    out.path[i]=right;
    out.gradients[i-1]=out.gradients[i]={NAN,NAN,0};
    audit["decision"]="measured";
    out.ground_report["stair_bridged_intervals"].append(Json::UInt64(i-1));
  }
}
}  // namespace tgs
