// Bin returns by absolute XY and local support height. Two copies of the same
// measurement (raw + obstacle input) occupy one height bin. Points on different
// floors never share a profile. No label is grown into an unobserved XY column.
struct StructureIndex {
  struct Column {
    double bottom=INFINITY, top=-INFINITY;
    double body_min=INFINITY, body_max=-INFINITY;
    std::uint64_t body_heights=0;
    std::uint64_t heights=0;
    bool confirmed(const unified_surface::Config& cfg, bool body) const {
      if (body && (body_max-body_min<cfg.structure_min_span ||
                   bottom>cfg.low_cluster_min_height+cfg.structure_min_span ||
                   top-bottom<=cfg.max_step)) return false;
      if (!body && top>=cfg.obstacle_min) return false;
      if (top-bottom<cfg.structure_min_span) return false;
      int n=0;
      for (auto x=body ? body_heights : heights;x;x&=x-1) ++n;
      if (body) {
        int levels=0;
        for (auto x=heights;x;x&=x-1) ++levels;
        if (levels<2*cfg.structure_min_bins) return false;
      }
      return n>=cfg.structure_min_bins;
    }
  };
  const unified_surface::Config& cfg;
  using Key=StairReturnEvidence::Key;
  std::unordered_map<Key,Column,StairReturnEvidence::KeyHash> bins;
  explicit StructureIndex(const unified_surface::Config& config):cfg(config) {}
  Key key(const Point& p,double floor) const {
    return {coordinate(p[0],cfg.structure_xy_bin),coordinate(p[1],cfg.structure_xy_bin),
            coordinate(floor+cfg.obstacle_max*.5,cfg.obstacle_max)};
  }
  void observe(const Point& p,double floor) {
    const double h=p[2]-floor;
    if (h<cfg.low_cluster_min_height || h>cfg.obstacle_max) return;
    auto& col=bins[key(p,floor)];
    col.bottom=std::min(col.bottom,h);
    col.top=std::max(col.top,h);
    const auto level=std::min<I>(63,coordinate(h-cfg.low_cluster_min_height,cfg.structure_z_bin));
    col.heights|=std::uint64_t(1)<<level;
    if (h>=cfg.obstacle_min) {
      col.body_heights|=std::uint64_t(1)<<level;
      col.body_min=std::min(col.body_min,h);
      col.body_max=std::max(col.body_max,h);
    }
  }
  bool confirmed(const Point& p,double floor,int required,bool body=false) const {
    const auto home=key(p,floor);
    auto self=bins.find(home);
    if (self==bins.end() || !self->second.confirmed(cfg,body)) return false;
    if (required<=1) return true;
    int n=1;
    for (I dx=-1;dx<=1;++dx) for (I dy=-1;dy<=1;++dy) {
      I x,y;
      if ((!dx && !dy) || !shifted(home.x,dx,x) || !shifted(home.y,dy,y)) continue;
      auto other=bins.find({x,y,home.z});
      if (other!=bins.end() && other->second.confirmed(cfg,body) && ++n>=required) return true;
    }
    return false;
  }
};
