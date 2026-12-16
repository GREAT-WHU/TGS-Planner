#pragma once
#include "keyframe_authority.hpp"
#include <algorithm>
#include <numeric>

namespace tgs { namespace keyframe_authority {
// XY simplification selects original rows only. Every execution coordinate is
// retained separately for obstacle authority, topology and finite core coverage.
inline std::vector<size_t> select(const WalkSurface&full){
 const auto&path=full.path;const size_t n=path.size();
 std::vector<double>step;for(size_t i=0;i+1<n;++i)if(full.valid_intervals[i])step.push_back(xy(path[i],path[i+1]));
 std::vector<size_t>keys;keys.reserve(n);
 if(step.empty()){for(size_t i=0;i<n;++i)keys.push_back(i);return keys;}
 auto m=step.begin()+step.size()/2;std::nth_element(step.begin(),m,step.end());
 if(*m>=.10){for(size_t i=0;i<n;++i)keys.push_back(i);return keys;}
 std::vector<unsigned char>keep(n,0);keep[0]=keep[n-1]=1;
 for(size_t i=0;i+1<n;++i)if(!full.valid_intervals[i]||xy(path[i],path[i+1])>=.20)keep[i]=keep[i+1]=1;
 std::vector<std::pair<size_t,size_t>>stack;
 for(size_t a=0;a+1<n;){size_t b=a+1;while(b+1<n&&!keep[b])++b;stack.push_back({a,b});a=b;}
 while(!stack.empty()){auto ab=stack.back();stack.pop_back();const auto a=ab.first,b=ab.second;if(b<=a+1)continue;
  const auto v=difference(path[b],path[a]);const double den=dotxy(v,v);double best=.03;size_t chosen=n;
  for(size_t i=a+1;i<b;++i){const auto d=difference(path[i],path[a]);const double t=std::max(0.,std::min(1.,dotxy(d,v)/std::max(den,1e-24)));
   const double error=std::hypot(d[0]-t*v[0],d[1]-t*v[1]);if(error>best){chosen=i;best=error;}}
  if(chosen<n){keep[chosen]=1;stack.push_back({a,chosen});stack.push_back({chosen,b});}
 }
 keys.push_back(0);double arc=0;
 for(size_t i=1;i<n;++i){arc+=xy(path[i-1],path[i]);if(keep[i]||arc>=.20){keys.push_back(i);arc=0;}}
 return keys;
}
inline Geometry coreNode(const Cloud&path,size_t i,double radius,int sides){
 Cloud ring;for(int k=0;k<sides;++k){const double angle=2*M_PI*k/sides;ring.push_back({path[i][0]+radius*std::cos(angle),path[i][1]+radius*std::sin(angle),0});}
 return Geometry::polygon(ring);
}
inline void restoreCore(WalkSurface&walk,const WalkSurface&full,const std::vector<size_t>&key,const WalkParameters&cfg){
 const double radius=std::max(cfg.minimum_width/2+cfg.padding,cfg.minimum_width/2/std::cos(M_PI/cfg.cap_sides)+1e-7);
 std::vector<std::vector<size_t>>core(walk.path.size()-1);
 for(size_t p=0;p<walk.patches.size();++p){const auto&patch=walk.patches[p];if(!patch.core)continue;const auto i=patch.interval;
  if(i<core.size())core[i].push_back(p);
  if(patch.kind=="recorded_walk_node"&&i>0)core[i-1].push_back(p);
 }
 size_t restored=0;double area=0,original_area=0,uncovered=0;
 for(size_t i=0;i+1<walk.path.size();++i){if(!walk.valid_intervals[i]||core[i].empty())continue;
  std::vector<Geometry>original,compact;
  for(size_t j=key[i];j<=key[i+1];++j){
   const bool active=(j>0&&full.valid_intervals[j-1])||(j<full.valid_intervals.size()&&full.valid_intervals[j]);
   if(active)original.push_back(coreNode(full.path,j,radius,cfg.cap_sides));
   if(j==key[i+1]||!full.valid_intervals[j])continue;
   const auto&a=full.path[j];const auto&b=full.path[j+1];const double length=xy(a,b);if(length<1e-12)continue;
   const double nx=-(b[1]-a[1])/length*radius,ny=(b[0]-a[0])/length*radius;
   original.push_back(Geometry::polygon({{a[0]+nx,a[1]+ny,0},{b[0]+nx,b[1]+ny,0},{b[0]-nx,b[1]-ny,0},{a[0]-nx,a[1]-ny,0}}));
  }
  if(original.empty())continue;
  for(auto p:core[i])compact.push_back(walk.patches[p].domain);
  const auto required=Geometry::unite(original);const auto existing=Geometry::unite(compact);
  auto extra=required.difference(existing);original_area+=required.area();area+=extra.area();
  // Restore only the missing finite XY, partitioned once. Assign each triangle
  // to its closest compact source; never place the whole corridor on every plane.
  std::vector<Geometry>added;
  for(const auto&polygon:extra.parts(GEOS_POLYGON))for(const auto&part:polygon.triangulate().parts(GEOS_POLYGON)){
   const auto ring=part.coordinates();if(ring.size()!=4||part.area()<1e-14)continue;
   Point centre{{(ring[0][0]+ring[1][0]+ring[2][0])/3,(ring[0][1]+ring[1][1]+ring[2][1])/3,0}};
   size_t chosen=core[i][0];double best=INFINITY;
   for(auto p:core[i]){const auto b=walk.patches[p].domain.bounds();const double dx=std::max({b[0]-centre[0],0.,centre[0]-b[2]}),dy=std::max({b[1]-centre[1],0.,centre[1]-b[3]});
    const double d=dx*dx+dy*dy;if(d<best){best=d;chosen=p;}}
   const auto plane=walk.patches[chosen].plane;Triangle tri;
   for(int k=0;k<3;++k)tri[k]={{ring[k][0],ring[k][1],plane[0]*ring[k][0]+plane[1]*ring[k][1]+plane[2]}};
   walk.patches.push_back({{tri},plane,part,"recorded_walk_restore",i,true});added.push_back(part);++restored;
  }
  compact.insert(compact.end(),added.begin(),added.end());uncovered+=required.difference(Geometry::unite(compact)).area();
 }
 if(uncovered>std::max(1e-9,original_area*1e-9))throw std::runtime_error("Full original executed XY was lost during keyframe construction");
 auto&r=walk.ground_report;r["original_executed_XY_uncovered_area_m2"]=uncovered;r["restored_original_XY_area_m2"]=area;
 r["restored_original_XY_triangles"]=Json::UInt64(restored);r["restoration_height_source"]="one_local_keyframe_patch_per_disjoint_missing_XY_triangle";
}
}}
