#pragma once
#include "tgs/geometry.hpp"
#include <geos_c.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace tgs { namespace direct_manifold {
struct Edge {
 size_t a,b;
 bool operator==(const Edge& q)const{return a==q.a&&b==q.b;}
};
struct Hash {size_t operator()(const Edge& q)const{return std::hash<size_t>{}(q.a)^(std::hash<size_t>{}(q.b)+0x9e3779b97f4a7c15ULL+(q.a<<6)+(q.a>>2));}};
struct Use {size_t from,to;unsigned count;};
struct Context {GEOSContextHandle_t h=GEOS_init_r();~Context(){if(h)GEOS_finish_r(h);}};
struct Ring {std::vector<size_t> ids;long double signed_area=0;Geometry polygon;};
// WKB is emitted explicitly little-endian; no decimal coordinate round trip.
inline void integer(std::string& out,std::uint32_t n){for(unsigned k=0;k<4;++k)out.push_back(char((n>>(8*k))&255));}
inline void number(std::string& out,double value){std::uint64_t bits;static_assert(sizeof(bits)==sizeof(value));std::memcpy(&bits,&value,sizeof(bits));for(unsigned k=0;k<8;++k)out.push_back(char((bits>>(8*k))&255));}
inline bool tryDomain(const Cloud& points,const std::vector<std::array<size_t,3>>& faces,Geometry& result,std::string& reason){
 if(faces.empty()){reason="empty";return false;}
 Context context;if(!context.h)throw std::runtime_error("Cannot create orientation context");
 std::unordered_map<Edge,Use,Hash> edges;edges.reserve(faces.size()*2);
 long double expected=0;
 for(auto f:faces){
  if(f[0]>=points.size()||f[1]>=points.size()||f[2]>=points.size()){reason="invalid_face";return false;}
  const auto& a=points[f[0]];const auto& b=points[f[1]];const auto& c=points[f[2]];
  const int orientation=GEOSOrientationIndex_r(context.h,a[0],a[1],b[0],b[1],c[0],c[1]);
  if(orientation!=1&&orientation!=-1){reason="degenerate_orientation";return false;}
  expected+=std::abs(((long double)b[0]-a[0])*((long double)c[1]-a[1])-((long double)b[1]-a[1])*((long double)c[0]-a[0]))*.5L;
  if(orientation<0)std::swap(f[1],f[2]);
  for(int k=0;k<3;++k){const auto from=f[k],to=f[(k+1)%3];auto found=edges.emplace(Edge{std::min(from,to),std::max(from,to)},Use{from,to,1});
   if(!found.second){auto& use=found.first->second;if(use.count!=1||use.from!=to||use.to!=from){reason="nonmanifold_edge";return false;}use.count=2;}
  }
 }
 // Each boundary half-edge keeps the observed triangulation on its left.
 // At a touching vertex, its face successor is the clockwise predecessor of
 // the reversed incoming ray. Robust orientations avoid angle roundoff.
 std::unordered_map<size_t,std::vector<size_t>> outgoing,incoming;
 for(const auto& e:edges)if(e.second.count==1){const auto& u=e.second;
  outgoing[u.from].push_back(u.to);incoming[u.to].push_back(u.from);
 }
 if(outgoing.empty()||outgoing.size()!=incoming.size()){reason="unbalanced_boundary";return false;}
 std::unordered_map<Edge,Edge,Hash> next;
 for(auto& entry:outgoing){const auto vertex=entry.first;auto& to=entry.second;
  auto found=incoming.find(vertex);
  if(found==incoming.end()||found->second.size()!=to.size()){reason="open_boundary";return false;}
  const auto& origin=points[vertex];
  auto half=[&](size_t id){const auto& p=points[id];return (p[1]>origin[1]||(p[1]==origin[1]&&p[0]>=origin[0]))?0:1;};
  auto less=[&](size_t a,size_t b){
   const auto ha=half(a),hb=half(b);if(ha!=hb)return ha<hb;
   const auto& p=points[a];const auto& q=points[b];
   return GEOSOrientationIndex_r(context.h,origin[0],origin[1],p[0],p[1],q[0],q[1])>0;
  };
  std::sort(to.begin(),to.end(),less);
  for(size_t k=1;k<to.size();++k)if(!less(to[k-1],to[k])){reason="coincident_boundary_rays";return false;}
  std::vector<unsigned char> used(to.size());
  for(auto from:found->second){
   auto after=std::lower_bound(to.begin(),to.end(),from,less);
   if(after!=to.end()&&!less(from,*after)&&!less(*after,from)){reason="boundary_backtrack";return false;}
   const auto index=after==to.begin()?to.size()-1:size_t(after-to.begin()-1);
   if(used[index]){reason="nonalternating_boundary_star";return false;}used[index]=1;
   next.emplace(Edge{from,vertex},Edge{vertex,to[index]});
  }
 }
 std::vector<Ring> rings;
 while(!next.empty()){
  Ring ring;const auto begin=next.begin()->first;auto edge=begin;
  do {ring.ids.push_back(edge.a);auto found=next.find(edge);if(found==next.end()){reason="noncyclic_boundary";return false;}
   const auto& a=points[edge.a];const auto& b=points[edge.b];
   const auto& origin=points[begin.a];
   ring.signed_area+=((long double)a[0]-origin[0])*((long double)b[1]-origin[1])-((long double)a[1]-origin[1])*((long double)b[0]-origin[0]);
   edge=found->second;next.erase(found);
  }while(!(edge==begin));
  // A closed face walk may visit a touching vertex more than once (for
  // example a hole touching its shell). Extract the closed subwalk at each
  // repeated ORIGINAL vertex. No coordinate, edge or interior is invented.
  std::vector<size_t> stack;std::unordered_map<size_t,size_t> position;
  for(size_t k=0;k<=ring.ids.size();++k){const auto vertex=ring.ids[k%ring.ids.size()];
   auto found=position.find(vertex);
   if(found==position.end()){position.emplace(vertex,stack.size());stack.push_back(vertex);continue;}
   const auto begin=found->second;Ring simple;
   simple.ids.assign(stack.begin()+begin,stack.end());
   if(simple.ids.size()<3){reason="collapsed_subring";return false;}
   const auto& origin=points[simple.ids.front()];Cloud coordinates;
   for(size_t j=0;j<simple.ids.size();++j){const auto& a=points[simple.ids[j]];const auto& b=points[simple.ids[(j+1)%simple.ids.size()]];
    simple.signed_area+=((long double)a[0]-origin[0])*((long double)b[1]-origin[1])-((long double)a[1]-origin[1])*((long double)b[0]-origin[0]);
    coordinates.push_back(a);
   }
   simple.signed_area*=.5L;
   if(simple.signed_area==0){reason="collapsed_subring";return false;}
   simple.polygon=Geometry::polygon(coordinates);
   if(!simple.polygon.valid()){reason="crossing_subring";return false;}
   rings.push_back(std::move(simple));
   for(size_t j=begin+1;j<stack.size();++j)position.erase(stack[j]);
   stack.resize(begin+1);
  }
  if(stack.size()!=1){reason="unclosed_subring";return false;}
 }

 std::vector<size_t> shells;std::vector<std::vector<size_t>> holes(rings.size());
 for(size_t i=0;i<rings.size();++i)if(rings[i].signed_area>0)shells.push_back(i);
 for(size_t i=0;i<rings.size();++i)if(rings[i].signed_area<0){
  size_t owner=size_t(-1);long double smallest=std::numeric_limits<long double>::infinity();
  for(auto shell:shells)if(rings[shell].signed_area<smallest&&rings[shell].polygon.covers(rings[i].polygon)){
   owner=shell;smallest=rings[shell].signed_area;
  }
  if(owner==size_t(-1)){reason="unowned_hole";return false;}holes[owner].push_back(i);
 }
 if(shells.empty()||shells.size()>std::numeric_limits<std::uint32_t>::max()){reason="unrepresentable_shell_count";return false;}
 std::string wkb;wkb.push_back(1);integer(wkb,6);integer(wkb,std::uint32_t(shells.size()));
 for(auto shell:shells){
  if(holes[shell].size()>=std::numeric_limits<std::uint32_t>::max()){reason="unrepresentable_ring_count";return false;}
  wkb.push_back(1);integer(wkb,3);integer(wkb,std::uint32_t(holes[shell].size()+1));
  auto emit=[&](size_t id){const auto& ids=rings[id].ids;
   if(ids.size()>=std::numeric_limits<std::uint32_t>::max())return false;
   integer(wkb,std::uint32_t(ids.size()+1));
   for(size_t k=0;k<=ids.size();++k){const auto& q=points[ids[k%ids.size()]];number(wkb,q[0]);number(wkb,q[1]);}return true;
  };
  if(!emit(shell)){reason="unrepresentable_vertex_count";return false;}
  for(auto hole:holes[shell])if(!emit(hole)){reason="unrepresentable_vertex_count";return false;}
 }
 auto built=Geometry::wkb(wkb);
 // All boundary edges occur exactly once by identity in the rings above;
 // WKB construction preserves their coordinates without GEOS overlay/noding.
 // Validity rejects crossing rings/overlaps/invalid nesting. The oriented
 // manifold triangulation determines the bounded interior, including holes.
 if(!built.valid()||std::abs((long double)built.area()-expected)>std::max(1e-10L,expected*1e-10L)){
  reason="validity_or_area_failed";return false;
 }
 result=std::move(built);reason="split_oriented_boundary_walk";return true;
}
}}
