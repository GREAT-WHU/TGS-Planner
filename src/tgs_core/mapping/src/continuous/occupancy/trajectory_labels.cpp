#include "trajectory_surface.hpp"
#include "label_types.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace trajectory_surface {
namespace {
using unified_surface::Point;
using unified_surface::SurfaceCell;
using unified_surface::SurfaceModel;
using I=std::int64_t;
using U=std::uint64_t;
constexpr U absent=std::numeric_limits<U>::max();
// These are the current GlobalParameters/WalkParameters defaults. Keeping the
// point-only prototype independent of the legacy planner avoids constructing
// another planner solely to obtain its binary labels. They are exported below.
constexpr double body_radius=.28;
constexpr double obstacle_margin=.03;
constexpr double body_bottom=.24;
constexpr double body_top=.40;
constexpr double terrain_tolerance=.22;
constexpr double clearance=body_radius+obstacle_margin;

struct XY {
  I x=0,y=0;
  bool operator==(const XY& other)const{return x==other.x && y==other.y;}
};
U mix(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
struct Hash {
  std::size_t operator()(const XY& p)const{
    return std::size_t(mix(U(p.x))^(mix(U(p.y))+0x9e3779b97f4a7c15ULL));
  }
};
bool finite(const Point& p){return std::isfinite(p[0])&&std::isfinite(p[1])&&std::isfinite(p[2]);}
I coordinate(double value,double scale){
  const long double cell=std::floor((long double)value/scale);
  if(!std::isfinite(value) || cell<(long double)std::numeric_limits<I>::min() ||
     cell>(long double)std::numeric_limits<I>::max())
    throw std::overflow_error("Label coordinate is not representable");
  return I(cell);
}
bool shifted(I value,I delta,I& result){
  if((delta>0 && value>std::numeric_limits<I>::max()-delta) ||
     (delta<0 && value<std::numeric_limits<I>::min()-delta))return false;
  result=value+delta;return true;
}
double height(const SurfaceCell& c,double x,double y){
  return (x*c.reference_plane[0]+y*c.reference_plane[1])+c.reference_plane[2];
}
bool valid(const SurfaceCell& c){
  if(!c.reference_valid || !finite(c.reference_plane))return false;
  for(double z:c.z)if(!std::isfinite(z))return false;
  return true;
}
Point centre(const SurfaceCell& c,double r){
  const double x=(double(c.x)+.5)*r,y=(double(c.y)+.5)*r;
  return {{x,y,height(c,x,y)}};
}
// One numeric entry per occupied XY column; linked mode IDs avoid one small
// heap allocation per column and preserve all overlapping-height modes.
struct Columns {
  std::unordered_map<XY,U,Hash> first;
  std::vector<U> next;
  explicit Columns(const std::vector<SurfaceCell>& cells):next(cells.size(),absent){
    first.reserve(cells.size());
    for(U i=0;i<cells.size();++i){
      const auto& c=cells[i];
      const XY key{c.x,c.y};
      auto position=first.emplace(key,i);
      if(!position.second){next[i]=position.first->second;position.first->second=i;}
    }
  }
  U head(XY key)const{const auto found=first.find(key);return found==first.end()?absent:found->second;}
};

struct Segment {Point a,b;double squared=0,grade=0,arc=0;};
struct PathMatch {bool found=false;double squared=INFINITY,z=0,x=0,y=0,grade=0,arc=0;};
struct PathIndex {
  double spacing;
  std::vector<Segment> segments;
  std::unordered_map<XY,std::vector<U>,Hash> buckets;
  PathIndex(const std::vector<Point>& path,double resolution,double half_width,double maximum_segment)
      :spacing(std::max(.5,resolution)){
    const double padding=std::max({half_width,clearance,.75})+resolution;
    std::vector<double>arc(path.size(),0);for(U i=1;i<path.size();++i)arc[i]=arc[i-1]+std::hypot(path[i][0]-path[i-1][0],path[i][1]-path[i-1][1]);
    for(std::size_t i=1;i<path.size();++i){
      const auto a=path[i-1],b=path[i];
      if(!finite(a)||!finite(b))throw std::invalid_argument("Finite ground path required for labels");
      const double dx=b[0]-a[0],dy=b[1]-a[1];
      const double squared=dx*dx+dy*dy;
      if(std::sqrt(squared)>maximum_segment)continue;
      // A near-vertical relocation is not an executed planar corridor.
      if(squared<1e-12 && std::abs(b[2]-a[2])>.22)continue;
      const U id=segments.size();const double mid=(arc[i-1]+arc[i])*.5;
      U lo=std::lower_bound(arc.begin(),arc.end(),mid-.40)-arc.begin(),hi=std::lower_bound(arc.begin(),arc.end(),mid+.40)-arc.begin();hi=std::min(hi,U(path.size()-1));
      const double span=arc[hi]-arc[lo],grade=span>=.50?std::abs(path[hi][2]-path[lo][2])/span:0;
      segments.push_back({a,b,squared,grade,arc[i-1]});
      const I x0=coordinate(std::min(a[0],b[0])-padding,spacing);
      const I x1=coordinate(std::max(a[0],b[0])+padding,spacing);
      const I y0=coordinate(std::min(a[1],b[1])-padding,spacing);
      const I y1=coordinate(std::max(a[1],b[1])+padding,spacing);
      for(I x=x0;;++x){for(I y=y0;;++y){
        buckets[{x,y}].push_back(id);if(y==y1)break;
      }if(x==x1)break;}
    }
  }
  PathMatch match(double x,double y,double ground,double z_tolerance,double maximum_xy)const{
    PathMatch result;
    const auto found=buckets.find({coordinate(x,spacing),coordinate(y,spacing)});
    if(found==buckets.end())return result;
    const double limit=maximum_xy*maximum_xy;
    for(U id:found->second){const auto& s=segments[id];
      const double dx=s.b[0]-s.a[0],dy=s.b[1]-s.a[1];
      const double t=s.squared>1e-12?std::max(0.,std::min(1.,((x-s.a[0])*dx+(y-s.a[1])*dy)/s.squared)):0.;
      const double px=s.a[0]+t*dx,py=s.a[1]+t*dy,z=s.a[2]+t*(s.b[2]-s.a[2]);
      const double d=(x-px)*(x-px)+(y-py)*(y-py);
      if(d>limit || std::abs(z-ground)>z_tolerance)continue;
      if(!result.found || d<result.squared){result={true,d,z,px,py,s.grade,s.arc+t*std::sqrt(s.squared)};}
    }
    return result;
  }
};

#include "stair_return_evidence.hpp"
struct Envelope {
  double x0=INFINITY,y0=INFINITY,z0=INFINITY,x1=-INFINITY,y1=-INFINITY,z1=-INFINITY;
  bool used=false;U observations=0;
  void add(const Point& p){
    used=true;++observations;x0=std::min(x0,p[0]);x1=std::max(x1,p[0]);
    y0=std::min(y0,p[1]);y1=std::max(y1,p[1]);z0=std::min(z0,p[2]);z1=std::max(z1,p[2]);
  }
};
struct ObstacleReturn {Point point;U next=absent;};
double intervalDistance(double a0,double a1,double b0,double b1){return std::max({0.,a0-b1,b0-a1});}
struct Rect {double x0,y0,x1,y1;};
bool clippedSegment(const Point& a,const Point& b,const Rect& rectangle,Point& first,Point& last){
  double low=0,high=1;
  for(int k=0;k<2;++k){
    const double lo=k?rectangle.y0:rectangle.x0,hi=k?rectangle.y1:rectangle.x1;
    const double delta=b[k]-a[k];
    if(std::abs(delta)<1e-15){if(a[k]<lo||a[k]>hi)return false;continue;}
    double t0=(lo-a[k])/delta,t1=(hi-a[k])/delta;if(t0>t1)std::swap(t0,t1);
    low=std::max(low,t0);high=std::min(high,t1);if(low>high)return false;
  }
  for(int k=0;k<3;++k){first[k]=a[k]+low*(b[k]-a[k]);last[k]=a[k]+high*(b[k]-a[k]);}
  return true;
}
double pointRectSquared(const Point& q,const Rect& rectangle){
  const double dx=intervalDistance(rectangle.x0,rectangle.x1,q[0],q[0]);
  const double dy=intervalDistance(rectangle.y0,rectangle.y1,q[1],q[1]);
  return dx*dx+dy*dy;
}
double farthestRectSquared(const Point& q,const Rect& rectangle){
  const double dx=std::max(std::abs(q[0]-rectangle.x0),std::abs(q[0]-rectangle.x1));
  const double dy=std::max(std::abs(q[1]-rectangle.y0),std::abs(q[1]-rectangle.y1));
  return dx*dx+dy*dy;
}
} // namespace


void labelGround(SurfaceModel& model,const unified_surface::EvidenceInput& input,
                 const std::vector<Point>& ground_path,Json::Value& diagnostics){
  using namespace unified_surface;
  const auto began=std::chrono::steady_clock::now();
  const auto&cfg=model.config;const double r=cfg.resolution;
  if(!std::isfinite(r)||r<=0)throw std::invalid_argument("Invalid occupancy resolution");
  model.label_leaves.clear();Columns columns(model.cells);
  PathIndex path(ground_path,r,cfg.robot_half_width,cfg.trajectory_max_segment);
  StairReturnEvidence stair(input,path,r,cfg.max_step);
  std::vector<unsigned char> obstacle(model.cells.size(),0);
  U raw_points=0,extra_points=0,tests=0,terrain_exclusions=0,body_exclusions=0,stair_exclusions=0,assignments=0;
  for(auto&c:model.cells){if(!valid(c))throw std::invalid_argument("Missing ground reference");c.cost=0;c.evidence&=~std::uint32_t(ObstacleProjection);}
  auto collect=[&](const std::vector<Point>&points,bool extra){
    for(U row=0;row<points.size();++row){const auto&q=points[row];
      if(!finite(q))throw std::invalid_argument("Nonfinite occupancy return");
      if(extra)++extra_points;else ++raw_points;
      const XY key{coordinate(q[0],r),coordinate(q[1],r)};
      const U head=columns.head(key);
      for(U id=head;id!=absent;id=columns.next[id]){
        const auto&c=model.cells[id];++tests;
        const double ground=height(c,q[0],q[1]),dz=q[2]-ground;
        if(dz<body_bottom||dz>body_top)continue;
        if(!extra&&stair.explains(row,ground,cfg.max_step)){++stair_exclusions;continue;}
        bool terrain=false;
        for(U witness=head;witness!=absent;witness=columns.next[witness]){
          const double h=height(model.cells[witness],q[0],q[1]);
          if(std::abs(q[2]-h)<=cfg.support_band&&std::abs(h-ground)<=terrain_tolerance){terrain=true;break;}
        }
        if(terrain){++terrain_exclusions;continue;}
        // Retain the original branch-associated body-return filter. Its
        // radius is unchanged; it is not the map's obstacle inflation radius.
        if(path.match(q[0],q[1],ground,std::max(cfg.max_step,cfg.support_band),clearance).found){++body_exclusions;continue;}
        obstacle[id]=1;++assignments;
      }
    }
  };
  collect(input.raw,false);collect(input.obstacles,true);
  U free=0,blocked=0;
  for(U i=0;i<model.cells.size();++i){auto&c=model.cells[i];
    c.cost=obstacle[i]?255:0;
    if(obstacle[i]){c.evidence|=ObstacleProjection;++blocked;}else ++free;
  }
  constexpr I dx[4]={-1,1,0,0},dy[4]={0,0,-1,1};
  for(auto&c:model.cells)for(int k=0;k<4;++k){I x,y;
    if(!shifted(c.x,dx[k],x)||!shifted(c.y,dy[k],y)){c.evidence|=BoundaryFeature;break;}
    const double qx=(double(x)+.5)*r,qy=(double(y)+.5)*r,expected=height(c,qx,qy);
    bool same=false,different=false;
    for(U id=columns.head({x,y});id!=absent;id=columns.next[id]){
      if(std::abs(height(model.cells[id],qx,qy)-expected)>cfg.max_step)continue;
      same=true;different|=model.cells[id].cost!=c.cost;
    }
    if(!same||different){c.evidence|=BoundaryFeature;break;}
  }
  diagnostics["stair_return_evidence"]=stair.report;
  diagnostics["stair_return_evidence"]["obstacle_assignments_excluded"]=Json::UInt64(stair_exclusions);
  auto&report=diagnostics["natural_binary_labels"];
  report["cells"]=Json::UInt64(model.cells.size());report["free_cells"]=Json::UInt64(free);report["blocked_cells"]=Json::UInt64(blocked);
  report["obstacle_blocked_cells"]=Json::UInt64(blocked);report["support_boundary_blocked_cells"]=0;
  report["blocked_cause_inventory_consistent"]=true;
  report["raw_rows"]=Json::UInt64(raw_points);report["optional_obstacle_rows"]=Json::UInt64(extra_points);
  report["relative_height_tests"]=Json::UInt64(tests);report["terrain_return_exclusions"]=Json::UInt64(terrain_exclusions);
  report["executed_body_return_exclusions"]=Json::UInt64(body_exclusions);report["obstacle_return_assignments"]=Json::UInt64(assignments);
  report["obstacle_projection_radius_m"]=0.;report["obstacle_dilation_passes"]=0;
  report["obstacle_occupancy_cell_size_m"]=r;report["robot_radius_m"]=body_radius;
  report["body_return_filter_radius_m"]=clearance;report["body_bottom_m"]=body_bottom;report["body_top_m"]=body_top;
  report["support_boundary_erosion_in_map_labels"]=false;
  report["complete_footprint_support_evaluated"]=false;report["robot_collision_clearance_evaluated"]=false;
  report["complete_footprint_support_owner"]="planner";report["physical_navigation_accepted"]=false;
  report["label_role"]="Physical obstacle occupancy on built surface, NOT robot-centre configuration-space clearance";
  report["projection_contract"]="An unchanged-band original obstacle return occupies its original XY ground column; no robot-radius dilation, no neighbouring-column painting and no new ground";
  report["planner_obligation"]="Apply robot footprint and collision clearance during path validation. Free occupancy alone is not a robot-body passage certificate.";
  report["boundary_refinement"]["saved_leaves"]=0;
  report["boundary_refinement"]["complete_nonoverlapping_dyadic_cover"]=true;
  report["total_seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();
}
} // namespace trajectory_surface
