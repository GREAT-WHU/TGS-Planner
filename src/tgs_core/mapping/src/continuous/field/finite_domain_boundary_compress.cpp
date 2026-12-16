#include "finite_domain_boundary_compress.hpp"
#include "tgs/geometry.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

namespace tgs { namespace measured_domain { namespace {
using Rat=boost::multiprecision::cpp_rational;using Int=boost::multiprecision::cpp_int;
using Vertex=std::size_t;using Edge=std::array<Vertex,2>;using Ring=std::vector<Vertex>;
struct P{Rat x,y;};
Rat exact(double v){if(!std::isfinite(v))throw std::invalid_argument("Nonfinite boundary coordinate");std::uint64_t bits;std::memcpy(&bits,&v,sizeof(bits));const unsigned e=(bits>>52)&2047;const auto f=bits&((std::uint64_t(1)<<52)-1);if(!e&&!f)return 0;Int n=e?((std::uint64_t(1)<<52)|f):f;if(bits>>63)n=-n;const int power=e?int(e)-1023-52:-1074;Rat r(n);if(power>=0)r*=Int(1)<<power;else r/=Int(1)<<-power;return r;}
P point(const Point&p){return {exact(p[0]),exact(p[1])};}
Rat cross(const P&a,const P&b,const P&c){return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);}
int orientation(const Point&a,const Point&b,const Point&c){const long double ax=(long double)b[0]-a[0],ay=(long double)b[1]-a[1],bx=(long double)c[0]-a[0],by=(long double)c[1]-a[1];const long double p=ax*by,q=ay*bx,det=p-q,margin=32*std::numeric_limits<long double>::epsilon()*(std::abs(p)+std::abs(q));if(det>margin)return 1;if(det<-margin)return -1;const Rat value=cross(point(a),point(b),point(c));return value>0?1:value<0?-1:0;}
Rat absolute(const Rat&r){return r<0?-r:r;}
Edge edge(Vertex a,Vertex b){return a<b?Edge{{a,b}}:Edge{{b,a}};}
struct Incidence {unsigned count=0;Edge directed{{0,0}};};
struct Boundary {std::vector<Edge> edges;std::vector<Ring> loops;};
Boundary boundary(const FiniteMeasuredDomain&d,const std::vector<std::size_t>&ids){
 struct HalfEdge {Vertex from,to;std::size_t next,twin;};
 const auto none=std::numeric_limits<std::size_t>::max();std::vector<HalfEdge>halfedges;halfedges.reserve(3*ids.size());
 std::set<std::size_t>seen;std::map<Edge,std::size_t>first;
 for(auto id:ids){
  if(id>=d.faces.size()||!seen.insert(id).second)throw std::invalid_argument("Invalid/duplicate boundary-compression source face");
  auto face=d.faces[id];
  for(auto v:face)if(v>=d.vertices_xy.size())throw std::invalid_argument("Boundary source vertex outside domain");
  const int sign=orientation(d.vertices_xy[face[0]],d.vertices_xy[face[1]],d.vertices_xy[face[2]]);if(!sign)throw std::invalid_argument("Degenerate boundary-compression source face");if(sign<0)std::swap(face[1],face[2]);
  const auto base=halfedges.size();for(int k=0;k<3;++k){const Vertex a=face[k],b=face[(k+1)%3];const auto current=halfedges.size();halfedges.push_back({a,b,base+std::size_t((k+1)%3),none});auto key=edge(a,b);auto found=first.find(key);
   if(found==first.end())first.emplace(key,current);else{auto&other=halfedges[found->second];if(other.twin!=none||other.from!=b||other.to!=a)throw std::invalid_argument("Nonconforming/nonmanifold boundary source");other.twin=current;halfedges[current].twin=found->second;}
  }
 }
 Boundary out;std::vector<std::size_t>boundary_ids;for(const auto&entry:first){const auto id=entry.second;if(halfedges[id].twin==none){boundary_ids.push_back(id);out.edges.push_back({{halfedges[id].from,halfedges[id].to}});}}
 // Continue around the ACTUAL connected triangle fan at the endpoint. Distinct
 // sectors touching at one XY vertex are never connected across missing faces.
 std::map<std::size_t,std::size_t>successor;std::map<std::size_t,unsigned>incoming;
 for(auto id:boundary_ids){auto candidate=halfedges[id].next;std::size_t visits=0;while(halfedges[candidate].twin!=none){candidate=halfedges[halfedges[candidate].twin].next;if(++visits>halfedges.size())throw std::runtime_error("Triangle fan does not reach a true boundary");}if(halfedges[candidate].from!=halfedges[id].to)throw std::runtime_error("Boundary fan changed its endpoint");successor[id]=candidate;++incoming[candidate];}
 for(auto id:boundary_ids)if(incoming[id]!=1)throw std::runtime_error("Boundary fan pairing is not bijective");
 std::set<std::size_t>visited;
 for(auto start:boundary_ids){if(visited.count(start))continue;std::vector<Vertex>walk;auto current=start;do{if(!visited.insert(current).second)throw std::runtime_error("Boundary halfedge cycle revisited another cycle");walk.push_back(halfedges[current].from);current=successor.at(current);}while(current!=start);walk.push_back(walk.front());
  // A weakly simple cycle may revisit a shared point (e.g. a hole touching the
  // shell). Split at identical vertex IDs, preserving EVERY directed edge.
  Ring stack;std::map<Vertex,std::size_t>position;
  for(auto vertex:walk){auto found=position.find(vertex);if(found==position.end()){position[vertex]=stack.size();stack.push_back(vertex);continue;}const auto at=found->second;Ring ring(stack.begin()+at,stack.end());if(ring.size()<3)throw std::runtime_error("Boundary fan generated a degenerate elementary loop");out.loops.push_back(std::move(ring));for(std::size_t j=at+1;j<stack.size();++j)position.erase(stack[j]);stack.resize(at+1);}
  if(stack.size()!=1)throw std::runtime_error("Boundary elementary cycles did not close");
 }
 return out;
}
Rat area2(const FiniteMeasuredDomain&d,const Ring&ring){Rat result=0;for(std::size_t i=0;i<ring.size();++i){const auto&a=d.vertices_xy[ring[i]];const auto&b=d.vertices_xy[ring[(i+1)%ring.size()]];result+=exact(a[0])*exact(b[1])-exact(a[1])*exact(b[0]);}return result;}
bool redundant(const Point&a,const Point&b,const Point&c){return orientation(a,b,c)==0&&b[0]>=std::min(a[0],c[0])&&b[0]<=std::max(a[0],c[0])&&b[1]>=std::min(a[1],c[1])&&b[1]<=std::max(a[1],c[1]);}
Ring simplifyExact(const FiniteMeasuredDomain&d,const Ring&ring,std::size_t&removed){const std::size_t n=ring.size();std::vector<std::size_t>previous(n),next(n);std::vector<unsigned char>alive(n,true);std::deque<std::size_t>queue;for(std::size_t i=0;i<n;++i){previous[i]=(i+n-1)%n;next[i]=(i+1)%n;queue.push_back(i);}std::size_t count=n;
 while(!queue.empty()&&count>3){const auto i=queue.front();queue.pop_front();if(!alive[i])continue;const auto a=previous[i],b=next[i];if(!redundant(d.vertices_xy[ring[a]],d.vertices_xy[ring[i]],d.vertices_xy[ring[b]]))continue;alive[i]=false;next[a]=b;previous[b]=a;--count;++removed;queue.push_back(a);queue.push_back(b);}
 Ring result;std::size_t start=0;while(start<n&&!alive[start])++start;if(start==n)throw std::runtime_error("Exact boundary simplification removed a loop");auto i=start;do{result.push_back(ring[i]);i=next[i];}while(i!=start);return result;
}
// -1 boundary, 0 outside, 1 strictly inside. Rational ray predicates prevent
// assigning a touching hole to a shell by an arbitrary numerical tolerance.
int insideRing(const FiniteMeasuredDomain&d,const Ring&ring,const Point&query){const P q=point(query);bool inside=false;for(std::size_t i=0;i<ring.size();++i){const P a=point(d.vertices_xy[ring[i]]),b=point(d.vertices_xy[ring[(i+1)%ring.size()]]);const Rat side=cross(a,b,q);if(side==0&&q.x>=std::min(a.x,b.x)&&q.x<=std::max(a.x,b.x)&&q.y>=std::min(a.y,b.y)&&q.y<=std::max(a.y,b.y))return -1;if((a.y>q.y)!=(b.y>q.y)){const Rat x=a.x+(q.y-a.y)*(b.x-a.x)/(b.y-a.y);if(x>q.x)inside=!inside;}}return inside?1:0;}
struct Line {std::array<Rat,3> equation;bool operator<(const Line&l)const{return equation<l.equation;}};
struct Span {Rat lo,hi;int winding;bool operator==(const Span&s)const{return lo==s.lo&&hi==s.hi&&winding==s.winding;}};
using Profile=std::map<Line,std::vector<Span>>;
Profile profile(const FiniteMeasuredDomain&d,const std::vector<Edge>&edges){std::map<Line,std::map<Rat,int>>events;for(const auto&e:edges){const P a=point(d.vertices_xy[e[0]]),b=point(d.vertices_xy[e[1]]);Rat A=a.y-b.y,B=b.x-a.x,C=a.x*b.y-b.x*a.y;const Rat divisor=A!=0?A:B;if(divisor==0)throw std::runtime_error("Zero-length compressed boundary");A/=divisor;B/=divisor;C/=divisor;const Rat first=B!=0?a.x:a.y,last=B!=0?b.x:b.y;const int sign=first<last?1:-1;auto&line=events[Line{{{A,B,C}}}];line[std::min(first,last)]+=sign;line[std::max(first,last)]-=sign;}
 Profile result;for(const auto&line:events){std::vector<Span>spans;int winding=0;bool previous=false;Rat last;for(const auto&event:line.second){if(previous&&last<event.first&&winding){if(!spans.empty()&&spans.back().hi==last&&spans.back().winding==winding)spans.back().hi=event.first;else spans.push_back({last,event.first,winding});}winding+=event.second;last=event.first;previous=true;}if(winding)throw std::runtime_error("Unbalanced oriented boundary profile");if(!spans.empty())result.emplace(line.first,std::move(spans));}return result;
}
bool equalProfiles(const Profile&a,const Profile&b){if(a.size()!=b.size())return false;auto x=a.begin(),y=b.begin();for(;x!=a.end();++x,++y)if(x->first.equation!=y->first.equation||x->second!=y->second)return false;return true;}
std::string ringWkt(const FiniteMeasuredDomain&d,const Ring&ring){std::ostringstream out;out<<std::setprecision(std::numeric_limits<double>::max_digits10)<<'(';for(std::size_t i=0;i<=ring.size();++i){if(i)out<<',';const auto&p=d.vertices_xy[ring[i%ring.size()]];out<<p[0]<<' '<<p[1];}out<<')';return out.str();}
Bounds faceBounds(const FiniteMeasuredDomain&d,const Face&f){return {{std::min({d.vertices_xy[f[0]][0],d.vertices_xy[f[1]][0],d.vertices_xy[f[2]][0]}),std::min({d.vertices_xy[f[0]][1],d.vertices_xy[f[1]][1],d.vertices_xy[f[2]][1]}),std::max({d.vertices_xy[f[0]][0],d.vertices_xy[f[1]][0],d.vertices_xy[f[2]][0]}),std::max({d.vertices_xy[f[0]][1],d.vertices_xy[f[1]][1],d.vertices_xy[f[2]][1]})}};}
bool supports(const FiniteMeasuredDomain&d,const std::vector<std::size_t>&ids,const XY&q){for(auto f:ids)if(d.faceContainsXY(f,q))return true;return false;}
} // namespace

BoundaryCompressedDomain compressFiniteDomainBoundary(const FiniteMeasuredDomain&source,const std::vector<std::size_t>&ids){using Clock=std::chrono::steady_clock;const auto began=Clock::now();BoundaryCompressedDomain result;auto&stats=result.statistics;stats.source_faces=ids.size();result.geometry.plane=source.plane;
 try{if(ids.empty()){stats.compressed=true;stats.exact_area_equal=stats.exact_oriented_boundary_equal=true;return result;}const auto original=boundary(source,ids);stats.source_boundary_edges=original.edges.size();stats.boundary_loops=original.loops.size();std::vector<Ring>rings;std::vector<Rat>areas;Rat original_area=0;
  for(const auto&loop:original.loops){const Rat area=area2(source,loop);if(area==0)throw std::runtime_error("Zero-area true boundary loop");original_area+=area;auto simplified=simplifyExact(source,loop,stats.exact_collinear_vertices_removed);if(area2(source,simplified)!=area)throw std::runtime_error("Exact collinear removal changed boundary area");rings.push_back(std::move(simplified));areas.push_back(area);if(area>0)++stats.exterior_rings;else ++stats.holes;}
  if(original_area<=0||!stats.exterior_rings)throw std::runtime_error("Original complete domain has no positive exterior");
  stats.source_exact_area_twice=original_area.str();stats.source_area_xy=(original_area/2).convert_to<double>();std::map<std::size_t,std::vector<std::size_t>>holes;
  for(std::size_t h=0;h<rings.size();++h)if(areas[h]<0){std::size_t owner=std::numeric_limits<std::size_t>::max();Rat smallest;for(std::size_t s=0;s<rings.size();++s)if(areas[s]>0){int inside=0;bool strict_witness=false;for(auto vertex:rings[h]){const int state=insideRing(source,rings[s],source.vertices_xy[vertex]);if(state>=0){inside=state;strict_witness=true;break;}}if(!strict_witness)throw std::runtime_error("Hole has no strict containment witness: preserve original raster");if(inside&& (owner==std::numeric_limits<std::size_t>::max()||areas[s]<smallest)){owner=s;smallest=areas[s];}}if(owner==std::numeric_limits<std::size_t>::max())throw std::runtime_error("Hole has no containing exterior");holes[owner].push_back(h);}
  std::map<std::array<double,2>,Vertex>vertices;std::set<std::array<Vertex,3>>seen;
  for(std::size_t s=0;s<rings.size();++s)if(areas[s]>0){std::string wkt="POLYGON("+ringWkt(source,rings[s]);for(auto h:holes[s])wkt+=","+ringWkt(source,rings[h]);wkt+=")";const auto polygon=tgs::Geometry::wkt(wkt);if(!polygon.valid()||polygon.empty())throw std::runtime_error("Local boundary polygon is not valid");const auto triangulated=polygon.triangulate();for(const auto&piece:triangulated.parts(GEOS_POLYGON)){if(!polygon.covers(piece))throw std::runtime_error("Retriangulated face escaped exact boundary polygon");const auto xy=piece.coordinates();if(xy.size()!=4)throw std::runtime_error("Local constrained triangulation is not triangular");Face face;for(int k=0;k<3;++k){const std::array<double,2>key{{xy[k][0],xy[k][1]}};auto at=vertices.find(key);if(at==vertices.end()){const auto id=result.geometry.vertices_xy.size();at=vertices.emplace(key,id).first;result.geometry.vertices_xy.push_back({{key[0],key[1],0}});}face[k]=at->second;}auto sorted=face;std::sort(sorted.begin(),sorted.end());if(!seen.insert(sorted).second)throw std::runtime_error("Duplicate compressed triangle");result.geometry.faces.push_back(face);result.geometry.face_bounds.push_back(faceBounds(result.geometry,face));}}
  result.geometry.support_offsets.assign(result.geometry.vertices_xy.size()+1,0);result.geometry.statistics.unique_vertices=result.geometry.vertices_xy.size();result.face_ids.resize(result.geometry.faces.size());std::iota(result.face_ids.begin(),result.face_ids.end(),0);const auto emitted=boundary(result.geometry,result.face_ids);stats.exact_oriented_boundary_equal=equalProfiles(profile(source,original.edges),profile(result.geometry,emitted.edges));Rat emitted_area=0;for(const auto&f:result.geometry.faces)emitted_area+=absolute(cross(point(result.geometry.vertices_xy[f[0]]),point(result.geometry.vertices_xy[f[1]]),point(result.geometry.vertices_xy[f[2]])));stats.compressed_exact_area_twice=emitted_area.str();stats.compressed_area_xy=(emitted_area/2).convert_to<double>();stats.exact_area_equal=emitted_area==original_area;stats.compressed_faces=result.geometry.faces.size();if(!stats.exact_area_equal||!stats.exact_oriented_boundary_equal)throw std::runtime_error("Compressed boundary/area equivalence was not proved");stats.compressed=true;
 }catch(const std::bad_alloc&){throw;}catch(const std::exception&e){stats.compressed=false;stats.fallback_reason=e.what();result.geometry=FiniteMeasuredDomain{};result.face_ids.clear();}
 stats.compression_seconds=std::chrono::duration<double>(Clock::now()-began).count();return result;
}
RasterResult rasterizeFiniteDomainBoundaryCompressed(const FiniteMeasuredDomain&domain,const std::vector<std::size_t>&ids,double resolution,BoundaryCompressionStatistics*stats){auto compressed=compressFiniteDomainBoundary(domain,ids);if(stats)*stats=compressed.statistics;if(compressed.statistics.compressed)return rasterizeFiniteDomain(compressed.geometry,compressed.face_ids,resolution);return rasterizeFiniteDomain(domain,ids,resolution);}
bool boundaryCompressedQueriesAgree(const FiniteMeasuredDomain&original,const std::vector<std::size_t>&ids,const BoundaryCompressedDomain&compressed,const std::vector<XY>&queries){if(!compressed.statistics.compressed)return false;for(const auto&q:queries)if(supports(original,ids,q)!=supports(compressed.geometry,compressed.face_ids,q))return false;return true;}

RasterResult rasterizeFiniteDomainBoundaryCellCover(const FiniteMeasuredDomain& domain,const std::vector<std::size_t>& ids,double resolution,BoundaryCompressionStatistics* stats){
  // Cell cover depends ONLY on the exact original true boundary and scanline
  // parity. Re-triangulating an equivalent polygon and proving its boundary
  // equal cannot change that cover. Consume the original boundary once;
  // preserve the independent RAW/plane domains and all output cell rules.
  auto raster=rasterizeFiniteDomainCellCover(domain,ids,resolution);
  if(stats){*stats=BoundaryCompressionStatistics{};stats->direct_source_boundary=true;
    stats->source_faces=ids.size();stats->source_boundary_edges=raster.stats.true_boundary_edges;
    stats->source_area_xy=raster.stats.source_area;}
  return raster;
}
}} // namespace tgs::measured_domain
