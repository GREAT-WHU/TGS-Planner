#pragma once
#include "../surface_types.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace unified_surface { namespace tests {
// Oracle fields below are NEVER passed to buildSurface; only input/config are.
enum class Expect {Free,Blocked,Absent,Support};
struct Rect {double xmin,xmax,ymin,ymax;};
struct Prism {double xmin,xmax,ymin,ymax,zmin,zmax;};
struct Probe {std::string name;Point xyz;Expect expect;double height_tolerance=.055;};
struct Route {std::string name;Point start,goal;bool connected=true;std::vector<Prism> mandatory_gates;};
struct ForbiddenPrism {std::string name;Prism bounds;bool any_support=true;};
struct TruthSupport {Rect bounds;Point plane;};
struct Fixture {
  std::string name;
  EvidenceInput input;
  Config config;
  std::vector<Probe> probes;
  std::vector<Route> routes;
  std::vector<ForbiddenPrism> forbidden;
  std::vector<TruthSupport> truth_support;
  std::vector<Prism> truth_obstacles;
  std::string historical_failure;
};
inline bool inside(const Rect& b,double x,double y,double eps=1e-9){return x>=b.xmin-eps&&x<=b.xmax+eps&&y>=b.ymin-eps&&y<=b.ymax+eps;}
inline bool inside(const Prism& b,const Point& p,double eps=1e-9){return p[0]>=b.xmin-eps&&p[0]<=b.xmax+eps&&p[1]>=b.ymin-eps&&p[1]<=b.ymax+eps&&p[2]>=b.zmin-eps&&p[2]<=b.zmax+eps;}
inline void support(Fixture& f,Rect b,double z,bool qualified_ground=true,
                    const std::function<bool(double,double)>& observed={}) {
  f.truth_support.push_back({b,{0,0,z}});
  // Four unlabelled RAW returns per0.1m cell. ground is a role subset of RAW,
  // not an independent measurement or an external grid-derived traversability oracle.
  const double ds=.05;
  for(int ix=0;b.xmin+(ix+.5)*ds<b.xmax-1e-10;++ix)
    for(int iy=0;b.ymin+(iy+.5)*ds<b.ymax-1e-10;++iy) {
      const double x=b.xmin+(ix+.5)*ds,y=b.ymin+(iy+.5)*ds;
      if(observed&&!observed(x,y))continue;
      const Point p{x,y,z};f.input.raw.push_back(p);if(qualified_ground)f.input.ground.push_back(p);
    }
}
inline void wallX(Fixture& f,double x,double y0,double y1,double z0,double z1,bool obstacle=true) {
  for(int iy=0;y0+(iy+.5)*.05<y1;++iy)for(int iz=0;z0+(iz+.5)*.05<z1;++iz){Point p{x,y0+(iy+.5)*.05,z0+(iz+.5)*.05};f.input.raw.push_back(p);if(obstacle)f.input.obstacles.push_back(p);}
}
inline void wallY(Fixture& f,double y,double x0,double x1,double z0,double z1,bool obstacle=true) {
  for(int ix=0;x0+(ix+.5)*.05<x1;++ix)for(int iz=0;z0+(iz+.5)*.05<z1;++iz){Point p{x0+(ix+.5)*.05,y,z0+(iz+.5)*.05};f.input.raw.push_back(p);if(obstacle)f.input.obstacles.push_back(p);}
}
inline void obstacleBox(Fixture& f,Prism b) {
  f.truth_obstacles.push_back(b);
  for(int ix=0;b.xmin+(ix+.5)*.05<b.xmax;++ix)for(int iy=0;b.ymin+(iy+.5)*.05<b.ymax;++iy){Point p{b.xmin+(ix+.5)*.05,b.ymin+(iy+.5)*.05,b.zmax};f.input.raw.push_back(p);f.input.obstacles.push_back(p);}
  wallX(f,b.xmin,b.ymin,b.ymax,b.zmin,b.zmax);wallX(f,b.xmax,b.ymin,b.ymax,b.zmin,b.zmax);
  wallY(f,b.ymin,b.xmin,b.xmax,b.zmin,b.zmax);wallY(f,b.ymax,b.xmin,b.xmax,b.zmin,b.zmax);
}
inline void sensorPose(Fixture& f,double x,double y,double ground_z){f.input.trajectory.push_back({x,y,ground_z+f.config.sensor_height});}
inline void path(Fixture& f,Point a,Point b,const std::function<double(double,double)>& ground) {
  const double length=std::hypot(b[0]-a[0],b[1]-a[1]);const int n=std::max(1,int(std::ceil(length/.05)));
  for(int i=0;i<=n;++i){const double t=double(i)/n,x=a[0]+t*(b[0]-a[0]),y=a[1]+t*(b[1]-a[1]);sensorPose(f,x,y,ground(x,y));}
}
inline Fixture flatTrajectoryGap() {
  Fixture f;f.name="flat_gap_executed_bounded";
  f.historical_failure="Do not gate recovery to one robot-width strip; do not use a hole-free global hull or grow outside observed road boundaries.";
  support(f,{0,2,0,2},0,true,[](double x,double){return x<.9||x>1.1;});
  path(f,{.35,1,0},{1.65,1,0},[](double,double){return 0.;});
  f.probes={{"missing_core",{1.05,1.05,0},Expect::Free},{"missing_lateral_left",{1.05,.35,0},Expect::Free},{"missing_lateral_right",{1.05,1.65,0},Expect::Free},{"outside_road",{1.05,-.25,0},Expect::Absent}};
  f.routes={{"cross_gap",{.35,1,0},{1.65,1,0},true,{}}};
  f.forbidden={{"no_unbounded_side_extension",{.8,1.2,-.5,-.15,-.05,.05},true}};return f;
}
inline Fixture coincidentFloors() {
  Fixture f;f.name="two_floors_same_xy";
  f.historical_failure="Shared XY/plane proximity must not merge floors, invent a middle floor or delete measured ground merely because its trajectory was not retained.";
  support(f,{0,2,0,2},0);
  support(f,{0,2,0,2},1.2,true,[](double x,double y){return x<.9||x>1.1||y<.9||y>1.1;});
  // The ground-labelled point set is only a candidate set. A deliberately
  // mislabelled ceiling is visible from BELOW the upper scan origins and is
  // not included in the independent support oracle.
  for(int ix=0;ix<40;++ix)for(int iy=0;iy<40;++iy){Point p{(ix+.5)*.05,(iy+.5)*.05,2.4};f.input.raw.push_back(p);f.input.ground.push_back(p);}
  // Actual upper-level scanning positions are distinct from execution poses.
  // They witness the upper floor from above and the ceiling from below; they
  // must neither erase the upper floor nor authorize an executed corridor.
  f.input.observation_origins={{.35,.5,1.2+f.config.sensor_height},{1.65,.5,1.2+f.config.sensor_height},{.35,1.5,1.2+f.config.sensor_height},{1.65,1.5,1.2+f.config.sensor_height}};
  // Only the lower execution trajectory is supplied. No upper trajectory or
  // discontinuous inter-floor teleport is authorised.
  path(f,{.35,.5,0},{1.65,.5,0},[](double,double){return 0.;});
  f.probes={{"lower",{1.05,1.05,0},Expect::Free},{"upper_unwalked_measured",{1.05,1.05,1.2},Expect::Free},{"no_average_layer",{1.05,1.05,.6},Expect::Absent},{"upper_observed_beside_hole",{1.35,1.05,1.2},Expect::Free},{"upper_hole_above_existing_lower",{1.05,1.05,1.2},Expect::Free},{"mislabelled_ground_ceiling_absent",{1.05,1.05,2.4},Expect::Absent}};
  f.routes={{"lower_route",{.35,.5,0},{1.65,.5,0},true,{}},{"upper_route",{.35,1.5,1.2},{1.65,1.5,1.2},true,{}},{"no_vertical_shortcut",{1.05,1.05,0},{1.05,1.05,1.2},false,{}},{"upper_crosses_filled_hole",{.65,1.05,1.2},{1.35,1.05,1.2},true,{}}};
  f.forbidden={{"no_in_between_sheet",{.1,1.9,.1,1.9,.25,.95},true},{"mislabelled_ceiling_not_a_navigation_sheet",{.1,1.9,.1,1.9,2.34,2.46},true}};return f;
}
inline double stairHeight(double x,double y) {
  if(x>=1.3)return .4;
  if(y<.8){if(x<.7)return 0.;return x<1.0?.2:.4;}
  if(y>1.2){if(x<.7)return .8;return x<1.0?.8:.6;}
  return .4; // Only used on the physically present mid-landing by trajectory.
}
inline Fixture twoFlightLandingVoid() {
  Fixture f;f.name="two_flights_bounded_landing";
  f.historical_failure="Do not extrapolate a middle/top platform into staircase-side voids or connect flights through wall-separated same-height projections.";
  support(f,{0,.7,0,.8},0);support(f,{.7,1,0,.8},.2);support(f,{1,1.3,0,.8},.4);
  support(f,{1.3,2,0,2},.4);
  support(f,{1,1.3,1.2,2},.6);support(f,{.7,1,1.2,2},.8);support(f,{0,.7,1.2,2},.8);
  wallX(f,.7,0,.8,0,.2,false);wallX(f,1,0,.8,.2,.4,false);
  wallX(f,1.3,1.2,2,.4,.6,false);wallX(f,1,1.2,2,.6,.8,false);
  wallY(f,.825,.7,1.3,0,1.3);wallY(f,1.175,.7,1.3,0,1.3);
  f.truth_obstacles.push_back({.7,1.3,.8,.85,0,1.3});f.truth_obstacles.push_back({.7,1.3,1.15,1.2,0,1.3});
  path(f,{.35,.4,0},{1.65,.4,0},stairHeight);path(f,{1.65,.4,0},{1.65,1.6,0},stairHeight);path(f,{1.65,1.6,0},{.35,1.6,0},stairHeight);
  f.probes={{"lower",{.35,.4,0},Expect::Free},{"first_tread",{.85,.4,.2},Expect::Free},{"mid_landing",{1.65,1.05,.4},Expect::Free},{"upper_tread",{1.15,1.6,.6},Expect::Free},{"top",{.35,1.6,.8},Expect::Free},{"void_not_platform",{1.05,1.05,.4},Expect::Absent},{"top_not_extruded_over_void",{1.05,1.05,.8},Expect::Absent}};
  f.routes={{"through_real_stairs",{.35,.4,0},{.35,1.6,.8},true,{{1.3,2,.8,1.2,.34,.46}}}};
  f.forbidden={{"middle_between_flights",{.72,1.28,.88,1.12,-.05,1.05},true}};return f;
}
inline Fixture equalHeightWall() {
  Fixture f;f.name="same_height_separated_by_wall";
  f.historical_failure="A continuous underlying plane is allowed; a free navigation edge through a measured wall is not.";
  support(f,{0,2,0,2},0);
  obstacleBox(f,{.975,1.025,0,2,0,1.2});
  path(f,{.4,.35,0},{.4,1.65,0},[](double,double){return 0.;});
  f.probes={{"left",{.4,1.05,0},Expect::Free},{"right_unwalked",{1.6,1.05,0},Expect::Free},{"project_wall_on_ground",{1.0,1.05,0},Expect::Blocked},{"wall_is_not_floor",{1.0,1.05,.55},Expect::Absent}};
  f.routes={{"wall_must_disconnect_free_space",{.4,1.05,0},{1.6,1.05,0},false,{}}};return f;
}
inline Fixture projectedTable() {
  Fixture f;f.name="table_projects_to_ground";
  f.historical_failure="Keep the support surface and obstacle decision separate. A table must not become an extra traversable floor or an unclassified visual hole.";
  support(f,{0,2,0,2},0);obstacleBox(f,{.75,1.25,.75,1.25,0,.55});
  path(f,{.35,1,0},{.35,.35,0},[](double,double){return 0.;});path(f,{.35,.35,0},{1.65,.35,0},[](double,double){return 0.;});path(f,{1.65,.35,0},{1.65,1,0},[](double,double){return 0.;});
  f.probes={{"under_table_is_blocked_support",{1.05,1.05,0},Expect::Blocked},{"tabletop_not_navigation_floor",{1.05,1.05,.55},Expect::Absent},{"bypass",{1.05,.35,0},Expect::Free}};
  f.routes={{"walk_around_table",{.35,1,0},{1.65,1,0},true,{}}};
  f.forbidden={{"no_tabletop_sheet",{.8,1.2,.8,1.2,.49,.61},true}};return f;
}
inline Fixture stepVersusObstacle() {
  Fixture f;f.name="low_step_vs_equal_height_object";
  f.historical_failure="Equal height alone cannot decide traversability: a witnessed broad step and a small isolated obstacle have different roles and available support width.";
  f.config.obstacle_min=.12; // Explicit test policy: .20m belongs to BOTH bands.
  support(f,{0,1,0,.8},0);support(f,{1,2,0,.8},.2);support(f,{0,2,.8,2},0);
  wallX(f,1,0,.8,0,.2,false);obstacleBox(f,{.9,1.1,1.4,1.6,0,.2});
  path(f,{.35,.4,0},{1.65,.4,0},[](double x,double){return x<1?0.:.2;});
  f.probes={{"step_ground_before",{.65,.4,0},Expect::Free},{"step_top",{1.35,.4,.2},Expect::Free},{"equal_height_object_blocks_ground",{1.05,1.45,0},Expect::Blocked},{"small_object_not_a_floor",{1.05,1.45,.2},Expect::Absent}};
  f.routes={{"witnessed_low_step",{.35,.4,0},{1.65,.4,.2},true,{}}};
  f.forbidden={{"no_isolated_object_top_sheet",{.92,1.08,1.42,1.58,.15,.25},true}};return f;
}
inline Fixture rawOnlyFloorAndCeiling() {
  Fixture f;f.name="raw_only_sparse_floor_and_high_ceiling";
  f.historical_failure="A column with separated floor/ceiling returns is not a continuous vertical wall. Rejecting the sparse floor because a distant upper Z cluster exists loses genuinely measured support.";
  f.truth_support.push_back({{0,2,0,2},{0,0,0}});
  // One XY sampling site per .1m cell. The two +/-3mm returns at each of the
  // lower/upper surfaces straddle Z-bin boundaries, creating four occupied
  // vertical bins without any returns in the 2.394m interval between surfaces.
  // Neither surface receives ground/obstacle labels.
  for(int ix=0;ix<20;++ix)for(int iy=0;iy<20;++iy)for(double noise:{-.003,.003}){
    const double x=(ix+.5)*.1,y=(iy+.5)*.1;
    f.input.raw.push_back({x,y,noise});f.input.raw.push_back({x,y,2.4+noise});
  }
  path(f,{.35,1,0},{1.65,1,0},[](double,double){return 0.;});
  f.probes={{"observed_floor_near_corner",{.25,.25,0},Expect::Free},{"observed_floor_away_from_execution",{1.75,1.75,0},Expect::Free},{"floor_under_execution",{1.05,1.05,0},Expect::Free},{"ceiling_only_seen_from_below",{1.05,1.05,2.4},Expect::Absent},{"no_middle_floor",{1.05,1.05,1.2},Expect::Absent}};
  f.routes={{"floor_crossing_away_from_execution",{.25,.5,0},{1.75,.5,0},true,{}},{"floor_reverse_side",{.25,1.5,0},{1.75,1.5,0},true,{}}};
  f.forbidden={{"ceiling_is_not_support",{.1,1.9,.1,1.9,2.34,2.46},true},{"no_floating_middle_sheet",{.1,1.9,.1,1.9,.25,2.1},true}};return f;
}
inline std::vector<Fixture> fixtures(){return {flatTrajectoryGap(),coincidentFloors(),twoFlightLandingVoid(),equalHeightWall(),projectedTable(),stepVersusObstacle(),rawOnlyFloorAndCeiling()};}
} } // namespace unified_surface::tests
