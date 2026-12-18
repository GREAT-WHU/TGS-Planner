#pragma once
// Only revisit a rejected height jump. Require a dense executed trace,
// measured tread support before and after the jump and a bounded correction.
// The input poses, XY and unrelated intervals are never altered.
inline void constrainDenseStairs(Cloud& path,Cloud& gradients,const Cloud& sensors,
    const Cloud& raw,const Cloud& normals,const XYIndex& tree,const WalkParameters& cfg,
    Json::Value& report) {
  if (!cfg.enable_stair_bridge || !cfg.dense_stair_filter || path.size()<5) return;
  const Cloud original=path;
  const auto n=path.size();
  std::vector<double> arc(n);
  for (size_t i=1;i<n;++i) arc[i]=arc[i-1]+xy(sensors[i],sensors[i-1]);
  for (size_t i=2;i+1<n;++i) {
    const double step=arc[i]-arc[i-1];
    const auto valid=[&](const Point& a,const Point& b) {
      const double d=xy(a,b);
      return d<=cfg.maximum_source_step &&
          std::abs(b[2]-a[2])<=cfg.maximum_source_height_step+cfg.maximum_source_grade*d;
    };
    if (step>cfg.dense_stair_max_step || valid(original[i-1],original[i]) ||
        path[i-2]!=original[i-2] || path[i-1]!=original[i-1]) continue;
    const auto lo=size_t(std::lower_bound(arc.begin(),arc.end(),arc[i-1]-cfg.dense_stair_window)-arc.begin());
    const auto hi=size_t(std::upper_bound(arc.begin(),arc.end(),arc[i]+cfg.dense_stair_window)-arc.begin()-1);
    if (lo>=i-1 || hi<=i || hi-lo<2*size_t(cfg.stair_min_samples)) continue;
    const double length=arc[hi]-arc[lo],rise=sensors[hi][2]-sensors[lo][2];
    if (length<cfg.dense_stair_window || std::abs(rise)<cfg.dense_stair_min_rise ||
        std::abs(rise)>cfg.maximum_source_grade*length ||
        rise*(original[i][2]-original[i-1][2])<=0) continue;
    bool continuous=true;
    for (size_t j=lo+1;j<=hi;++j) {
      if (arc[j]-arc[j-1]>cfg.dense_stair_max_step ||
          std::abs(sensors[j][2]-sensors[j-1][2])>cfg.dense_stair_max_step ||
          std::abs(sensors[j][2]-sensors[lo][2]-rise*(arc[j]-arc[lo])/length)>cfg.stair_witness_dz)
        continuous=false;
    }
    if (!continuous) continue;
    const auto tread=[&](size_t j) {
      std::set<Point> hits;
      const double z=sensors[j][2]-cfg.sensor_height;
      for (auto k:tree.radius(sensors[j],cfg.observation_window)) {
        if (std::abs(normals[k][2])>=cfg.stair_min_normal_z &&
            std::abs(raw[k][2]-z)<=cfg.stair_witness_dz) hits.insert(raw[k]);
        if (hits.size()>=size_t(cfg.stair_min_samples)) return true;
      }
      return false;
    };
    if (!tread(lo) || !tread(hi) || (!tread(i-1) && !tread(i))) continue;
    Point a=original[i-1],b=original[i];
    const auto fit=[&](Point& q,size_t j) {
      const double z=sensors[j][2]-cfg.sensor_height;
      if (std::abs(q[2]-z)>cfg.dense_stair_max_error) return false;
      const double change=std::clamp(z-q[2],-cfg.stair_max_shift,cfg.stair_max_shift);
      if (std::abs(change)>cfg.dense_stair_residual)
        q[2]+=change-std::copysign(cfg.dense_stair_residual,change);
      return true;
    };
    if (!fit(a,i-1) || !fit(b,i) || !valid(path[i-2],a) ||
        !valid(a,b) || !valid(b,path[i+1])) continue;
    path[i-1]=a; path[i]=b;
    gradients[i-1]=gradients[i]={NAN,NAN,0};
    report["dense_stair_corrected_intervals"].append(Json::UInt64(i-1));
  }
}
