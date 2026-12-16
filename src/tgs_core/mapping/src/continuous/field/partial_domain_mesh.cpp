#include "partial_domain_mesh.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <sstream>
#include <iomanip>
#include <numeric>
#include <set>

namespace unified_surface { namespace partial_domain { namespace {
using Rat = boost::multiprecision::cpp_rational;
using Int = boost::multiprecision::cpp_int;
using Index = std::uint64_t;
using Edge = std::array<Index, 2>;
struct P {
  Rat x, y;
  bool operator==(const P& q) const { return x == q.x && y == q.y; }
  bool operator!=(const P& q) const { return !(*this == q); }
  bool operator<(const P& q) const { return x < q.x || (x == q.x && y < q.y); }
};
using Poly = std::vector<P>;
using R3 = std::array<Rat, 3>;
struct BBox { double x0, y0, x1, y1; };
struct DomainTriangle { std::array<P, 3> p; BBox box; };
struct Domain { std::vector<DomainTriangle> triangles; std::vector<double> prefix_maximum_x; };

Rat exact(double v) {
  if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite partial-domain coordinate");
  std::uint64_t bits; std::memcpy(&bits, &v, sizeof(bits));
  const auto exponent = unsigned((bits >> 52) & 2047);
  const auto fraction = bits & ((std::uint64_t(1) << 52) - 1);
  if (!exponent && !fraction) return 0;
  Int numerator = exponent ? (std::uint64_t(1) << 52) | fraction : fraction;
  if (bits >> 63) numerator = -numerator;
  const int power = exponent ? int(exponent) - 1023 - 52 : -1074;
  Rat result(numerator);
  if (power >= 0) result *= Int(1) << power;
  else result /= Int(1) << -power;
  return result;
}
P point(const Point& p) { return {exact(p[0]), exact(p[1])}; }
P point(const XY& p) { return {exact(p[0]), exact(p[1])}; }
Rat cross(const P& a, const P& b, const P& c) {
  return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
}
Rat area2(const Poly& p) {
  Rat area = 0;
  for (std::size_t i=0;i<p.size();++i) {
    const auto& a=p[i];const auto& b=p[(i+1)%p.size()];area+=a.x*b.y-a.y*b.x;
  }
  return area;
}
Rat absolute(const Rat& v) { return v < 0 ? -v : v; }
void clean(Poly& p) {
  Poly q;q.reserve(p.size());
  for (auto& v:p) if(q.empty() || q.back()!=v)q.push_back(std::move(v));
  if(q.size()>1 && q.front()==q.back())q.pop_back();
  p=std::move(q);
}
Poly intersection(Poly p,const std::array<P,3>& triangle) {
  const auto orient=cross(triangle[0],triangle[1],triangle[2]);
  if(orient==0)throw std::invalid_argument("Degenerate finite-domain triangle");
  for(int e=0;e<3 && !p.empty();++e) {
    const auto& a=triangle[e];const auto& b=triangle[(e+1)%3];
    Poly q;q.reserve(p.size()+1);P previous=p.back();
    Rat dp=cross(a,b,previous);if(orient<0)dp=-dp;
    for(const auto& current:p) {
      Rat dc=cross(a,b,current);if(orient<0)dc=-dc;
      const bool pin=dp>=0,cin=dc>=0;
      if(pin!=cin) {
        const Rat t=dp/(dp-dc);
        q.push_back({previous.x+t*(current.x-previous.x),previous.y+t*(current.y-previous.y)});
      }
      if(cin)q.push_back(current);
      previous=current;dp=dc;
    }
    clean(q);p=std::move(q);
  }
  return p;
}
bool contains(const std::array<P,3>& t,const P& q) {
  const Rat a=cross(t[0],t[1],q),b=cross(t[1],t[2],q),c=cross(t[2],t[0],q);
  return (a>=0&&b>=0&&c>=0)||(a<=0&&b<=0&&c<=0);
}
bool insideSegment(const P& a,const P& b,const P& q) {
  // Exact range rejection before expensive rational orientation. Predicate
  // semantics and all boundary inclusions are unchanged.
  return q!=a && q!=b &&
    q.x>=std::min(a.x,b.x)&&q.x<=std::max(a.x,b.x)&&
    q.y>=std::min(a.y,b.y)&&q.y<=std::max(a.y,b.y)&&cross(a,b,q)==0;
}
bool overlaps(const BBox& a,const BBox& b) {
  return a.x0<=b.x1&&b.x0<=a.x1&&a.y0<=b.y1&&b.y0<=a.y1;
}
BBox bounds(const XYTriangle& t) {
  return {std::min({t[0][0],t[1][0],t[2][0]}),std::min({t[0][1],t[1][1],t[2][1]}),
          std::max({t[0][0],t[1][0],t[2][0]}),std::max({t[0][1],t[1][1],t[2][1]})};
}
BBox bounds(const TriangleMesh& m,const std::array<Index,3>& t) {
  return bounds(XYTriangle{{{{m.vertices[t[0]][0],m.vertices[t[0]][1]}},
                            {{m.vertices[t[1]][0],m.vertices[t[1]][1]}},
                            {{m.vertices[t[2]][0],m.vertices[t[2]][1]}}}});
}
Domain prepare(const ParentDomain& input) {
  Domain d;d.triangles.reserve(input.triangles.size());
  for(const auto& t:input.triangles) {
    DomainTriangle q{{{point(t[0]),point(t[1]),point(t[2])}},bounds(t)};
    if(cross(q.p[0],q.p[1],q.p[2])==0)
      throw std::invalid_argument("Degenerate finite-domain triangle");
    d.triangles.push_back(std::move(q));
  }
  std::stable_sort(d.triangles.begin(),d.triangles.end(),
    [](const DomainTriangle& a,const DomainTriangle& b){return a.box.x0<b.box.x0;});
  for(std::size_t i=0;i<d.triangles.size();++i)for(std::size_t j=i+1;j<d.triangles.size();++j) {
    const auto& a=d.triangles[i];const auto& b=d.triangles[j];
    if(b.box.x0>a.box.x1)break;
    if(!overlaps(a.box,b.box))continue;
    // Two valid triangles on opposite sides of one exact shared edge cannot
    // overlap or have a hanging vertex. Avoid recomputing this known contact.
    std::vector<P> shared;
    for(const auto& pa:a.p)for(const auto& pb:b.p)if(pa==pb)shared.push_back(pa);
    if(shared.size()==2){
      const P* other_a=nullptr;const P* other_b=nullptr;
      for(const auto& q:a.p)if(q!=shared[0]&&q!=shared[1])other_a=&q;
      for(const auto& q:b.p)if(q!=shared[0]&&q!=shared[1])other_b=&q;
      if(other_a&&other_b){const Rat sa=cross(shared[0],shared[1],*other_a),sb=cross(shared[0],shared[1],*other_b);
        if((sa>0&&sb<0)||(sa<0&&sb>0))continue;}
    }
    const auto common=intersection(Poly(a.p.begin(),a.p.end()),b.p);
    if(common.size()>=3 && area2(common)!=0)
      throw std::invalid_argument("Overlapping finite-domain triangles require a union; unsupported");
    for(int k=0;k<3;++k)for(int e=0;e<3;++e)
      if(insideSegment(a.p[e],a.p[(e+1)%3],b.p[k]) ||
         insideSegment(b.p[e],b.p[(e+1)%3],a.p[k]))
        throw std::invalid_argument("Finite-domain triangulation has a hanging edge vertex");
  }
  d.prefix_maximum_x.reserve(d.triangles.size());double maximum=-std::numeric_limits<double>::infinity();
  for(const auto& triangle:d.triangles){maximum=std::max(maximum,triangle.box.x1);d.prefix_maximum_x.push_back(maximum);}
  return d;
}
struct FaceContext {
  std::array<Index,3> ids;
  std::array<P,3> xy;
  std::array<R3,3> xyz;
  Rat denominator;
};
FaceContext context(const TriangleMesh& input,std::size_t face) {
  FaceContext c;c.ids=input.triangles[face];
  for(int i=0;i<3;++i) {
    const auto& p=input.vertices[c.ids[i]];c.xy[i]=point(p);
    for(int k=0;k<3;++k)c.xyz[i][k]=exact(p[k]);
  }
  c.denominator=cross(c.xy[0],c.xy[1],c.xy[2]);
  if(c.denominator==0)throw std::invalid_argument("Constrained/affected source triangle has zero XY area");
  return c;
}
std::array<Rat,3> barycentric(const FaceContext& c,const P& q) {
  return {{cross(c.xy[1],c.xy[2],q)/c.denominator,
           cross(c.xy[2],c.xy[0],q)/c.denominator,
           cross(c.xy[0],c.xy[1],q)/c.denominator}};
}
Edge edge(Index a,Index b) { return a<b ? Edge{{a,b}}:Edge{{b,a}}; }
Rat parameter(const P& a,const P& b,const P& q) {
  return b.x!=a.x ? (q.x-a.x)/(b.x-a.x):(q.y-a.y)/(b.y-a.y);
}
struct WorkFace { bool constrained=false,full=true;std::vector<std::vector<Index>> polygons; };
class Builder {
 public:
  explicit Builder(const TriangleMesh& input):input_(input) {
    output_.mesh.vertices=input.vertices;output_.stats.input_faces=input.triangles.size();
    parent_.resize(input.vertices.size());std::iota(parent_.begin(),parent_.end(),0);
    limits_.resize(input.vertices.size());
    for(std::size_t i=0;i<input.vertices.size();++i)for(int k=0;k<3;++k)
      limits_[i].lo[k]=limits_[i].hi[k]=input.vertices[i][k];
  }
  Index vertex(const FaceContext& c,std::size_t source,const P& p) {
    const auto w=barycentric(c,p);
    for(int i=0;i<3;++i)if(w[i]==1) return c.ids[i];
    for(int i=0;i<3;++i)if(w[i]==0) {
      const int a=(i+1)%3,b=(i+2)%3;const Edge e=edge(c.ids[a],c.ids[b]);
      const int first=c.ids[a]==e[0]?a:b,last=c.ids[a]==e[0]?b:a;
      const Rat t=parameter(c.xy[first],c.xy[last],p);
      if(t<0||t>1)throw std::logic_error("Clipped point outside original edge");
      if(t==0)return e[0];
      if(t==1)return e[1];
      auto& points=edge_points_[e];const auto found=points.find(t);
      if(found!=points.end())return found->second;
      R3 xyz;for(int k=0;k<3;++k)xyz[k]=c.xyz[first][k]+t*(c.xyz[last][k]-c.xyz[first][k]);
      const Rat rx=exact(p.x.convert_to<double>()),ry=exact(p.y.convert_to<double>());
      const bool use_x=absolute(c.xy[last].x-c.xy[first].x)>=absolute(c.xy[last].y-c.xy[first].y);
      const Rat coordinate=use_x?rx:ry,origin=use_x?c.xy[first].x:c.xy[first].y;
      const Rat delta=use_x?(c.xy[last].x-c.xy[first].x):(c.xy[last].y-c.xy[first].y);
      const Rat represented_t=(coordinate-origin)/delta;
      const Rat represented_z=c.xyz[first][2]+represented_t*(c.xyz[last][2]-c.xyz[first][2]);
      const Rat original_coordinate=use_x?p.x:p.y;
      const Rat height_bound=absolute((c.xyz[last][2]-c.xyz[first][2])/delta)*absolute(coordinate-original_coordinate);
      double scale=0;for(int k=0;k<3;++k)scale=std::max(scale,absolute(c.xyz[last][k]-c.xyz[first][k]).convert_to<double>());
      const Index id=append(p,xyz,represented_z,height_bound,scale,true);points.emplace(t,id);++output_.stats.original_edge_vertices;return id;
    }
    auto& points=face_points_[source];const auto found=points.find(p);
    if(found!=points.end())return found->second;
    R3 xyz;for(int k=0;k<3;++k)xyz[k]=w[0]*c.xyz[0][k]+w[1]*c.xyz[1][k]+w[2]*c.xyz[2][k];
    const P represented_xy{exact(p.x.convert_to<double>()),exact(p.y.convert_to<double>())};
    const auto represented_w=barycentric(c,represented_xy);
    Rat represented_z=0;for(int i=0;i<3;++i)represented_z+=represented_w[i]*c.xyz[i][2];
    const Rat dx1=c.xy[1].x-c.xy[0].x,dy1=c.xy[1].y-c.xy[0].y;
    const Rat dx2=c.xy[2].x-c.xy[0].x,dy2=c.xy[2].y-c.xy[0].y;
    const Rat dz1=c.xyz[1][2]-c.xyz[0][2],dz2=c.xyz[2][2]-c.xyz[0][2];
    const Rat gx=(dz1*dy2-dz2*dy1)/c.denominator,gy=(dx1*dz2-dx2*dz1)/c.denominator;
    const Rat height_bound=absolute(gx)*absolute(represented_xy.x-p.x)+absolute(gy)*absolute(represented_xy.y-p.y);
    double scale=0;for(int a=0;a<3;++a)for(int b=a+1;b<3;++b)for(int k=0;k<3;++k)
      scale=std::max(scale,absolute(c.xyz[a][k]-c.xyz[b][k]).convert_to<double>());
    const Index id=append(p,xyz,represented_z,height_bound,scale,false);points.emplace(p,id);++output_.stats.face_interior_vertices;return id;
  }
  // No global XY/XYZ weld: each identity group has an explicit original-edge
  // or original-source-face provenance. DSU normalization precedes ALL output
  // triangulation so split full neighbors observe the same canonical IDs.
  void normalizeRoundedIdentities(const std::vector<WorkFace>& work) {
    for(const auto& item:edge_points_) {
      std::vector<Index> ids{item.first[0],item.first[1]};
      for(const auto& p:item.second)ids.push_back(p.second);
      normalizeGroup(std::move(ids));
    }
    for(std::size_t source=0;source<work.size();++source) {
      if(work[source].polygons.empty()&&!affected(input_.triangles[source]))continue;
      const auto face=input_.triangles[source];std::vector<Index> ids(face.begin(),face.end());
      for(const auto& polygon:work[source].polygons)ids.insert(ids.end(),polygon.begin(),polygon.end());
      for(int e=0;e<3;++e) {
        const auto found=edge_points_.find(edge(face[e],face[(e+1)%3]));
        if(found!=edge_points_.end())for(const auto& p:found->second)ids.push_back(p.second);
      }
      normalizeGroup(std::move(ids));
    }
  }
  bool affected(const std::array<Index,3>& face) const {
    for(int i=0;i<3;++i)if(edge_points_.count(edge(face[i],face[(i+1)%3])))return true;
    return false;
  }
  std::vector<Index> splitBoundary(const FaceContext& c,const std::vector<Index>& polygon) const {
    std::vector<Index> result;
    for(std::size_t i=0;i<polygon.size();++i) {
      const Index a=polygon[i],b=polygon[(i+1)%polygon.size()];result.push_back(a);
      const P p=xy(c,a),q=xy(c,b);
      for(int e=0;e<3;++e) {
        const int next=(e+1)%3;
        if(cross(c.xy[e],c.xy[next],p)!=0||cross(c.xy[e],c.xy[next],q)!=0)continue;
        const auto key=edge(c.ids[e],c.ids[next]);const auto found=edge_points_.find(key);
        if(found==edge_points_.end())break;
        const int first=c.ids[e]==key[0]?e:next,last=c.ids[e]==key[0]?next:e;
        const Rat ta=parameter(c.xy[first],c.xy[last],p),tb=parameter(c.xy[first],c.xy[last],q);
        if(ta<tb) {
          for(auto it=found->second.upper_bound(ta);it!=found->second.end()&&it->first<tb;++it)
            result.push_back(it->second);
        }else{
          auto it=found->second.lower_bound(ta);
          while(it!=found->second.begin()) { --it;if(it->first<=tb)break;result.push_back(it->second); }
        }
        break;
      }
    }
    return result;
  }
  std::vector<std::vector<Index>> localUnionBoundary(const FaceContext& c,
      const std::vector<std::vector<Index>>& fragments) {
    struct BoundaryEdge{Index first,second;unsigned count=0;};
    std::vector<std::vector<Index>> split;split.reserve(fragments.size());
    std::map<Edge,BoundaryEdge> edges;Rat original_area=0;
    for(const auto& fragment:fragments) {
      auto polygon=splitBoundary(c,fragment);Poly p;for(auto id:polygon)p.push_back(xy(c,id));
      original_area+=area2(p);split.push_back(polygon);
      for(std::size_t i=0;i<polygon.size();++i) {
        const auto a=polygon[i],b=polygon[(i+1)%polygon.size()];if(a==b)continue;
        auto& entry=edges[edge(a,b)];
        if(entry.count==0){entry.first=a;entry.second=b;}
        else if(entry.count!=1||entry.first!=b||entry.second!=a)
          throw std::invalid_argument("Nonconforming or overlapping local fragment edge");
        ++entry.count;
      }
    }
    std::map<Index,Index> outgoing;std::map<Index,unsigned> incoming;bool simple=true;
    std::uint64_t seams=0;
    for(const auto& item:edges) {
      const auto& e=item.second;if(e.count==2){++seams;continue;}
      if(!outgoing.emplace(e.first,e.second).second)simple=false;
      if(++incoming[e.second]>1)simple=false;
    }
    for(const auto& item:outgoing)if(incoming[item.first]!=1)simple=false;
    if(!simple){++output_.stats.local_union_fallback_faces;return split;}
    std::set<Index> visited;std::vector<std::vector<Index>> loops;Rat merged_area=0;
    for(const auto& item:outgoing) {
      if(visited.count(item.first))continue;
      std::vector<Index> loop;Index id=item.first;
      do {
        if(!visited.insert(id).second||!outgoing.count(id))
          throw std::logic_error("Invalid local union boundary cycle");
        loop.push_back(id);id=outgoing.at(id);
      }while(id!=item.first);
      // Identity normalization can turn an exact simple boundary into a weak
      // boundary touching itself at a canonical vertex (including a hole).
      // Keep the original nonoverlapping convex pieces for this source face;
      // independently filling the signed subloops would incorrectly fill holes.
      std::vector<Index> normalized_loop;
      for(auto vertex:loop) {
        const auto root=canonical(vertex);
        if(normalized_loop.empty()||normalized_loop.back()!=root)normalized_loop.push_back(root);
      }
      if(normalized_loop.size()>1&&normalized_loop.front()==normalized_loop.back())normalized_loop.pop_back();
      std::set<Index> normalized_vertices;
      for(auto vertex:normalized_loop)if(!normalized_vertices.insert(vertex).second) {
        ++output_.stats.local_union_fallback_faces;return split;
      }
      bool changed=true;
      while(changed&&loop.size()>3) {
        changed=false;
        for(std::size_t i=0;i<loop.size();++i) {
          const auto p=xy(c,loop[i]);bool original_edge=false;
          for(int e=0;e<3;++e)if(cross(c.xy[e],c.xy[(e+1)%3],p)==0){original_edge=true;break;}
          if(original_edge)continue; // mandatory split identity for full neighbors
          const auto previous=xy(c,loop[(i+loop.size()-1)%loop.size()]);
          const auto next=xy(c,loop[(i+1)%loop.size()]);
          if(cross(previous,p,next)==0){loop.erase(loop.begin()+i);changed=true;break;}
        }
      }
      Poly p;for(auto vertex:loop)p.push_back(xy(c,vertex));const Rat a=area2(p);
      // Hole/branched boundaries retain the proven original triangulation.
      // Never fill a hole by independently triangulating its outer cycle.
      if(a==0||(a>0)!=(c.denominator>0)) {
        ++output_.stats.local_union_fallback_faces;return split;
      }
      merged_area+=a;loops.push_back(std::move(loop));
    }
    if(merged_area!=original_area)throw std::logic_error("Local seam cancellation changed exact coverage area");
    output_.stats.local_internal_seams_removed+=seams;
    output_.stats.local_boundary_loops_used+=loops.size();return loops;
  }
  void triangulate(const FaceContext& c,std::size_t source,std::vector<Index> polygon) {
    if(polygon.size()<3)return;
    Poly original,rounded;original.reserve(polygon.size());rounded.reserve(polygon.size());
    std::map<Index,unsigned> source_edge_masks;
    for(auto id:polygon) {
      const auto original_xy=xy(c,id);original.push_back(original_xy);
      for(int e=0;e<3;++e)if(cross(c.xy[e],c.xy[(e+1)%3],original_xy)==0)
        source_edge_masks[canonical(id)]|=1u<<e;
      const auto& p=output_.mesh.vertices[canonical(id)];rounded.push_back(point(p));
      const auto& before_alias=output_.mesh.vertices[id];
      // Reuse the exact unrounded original Z, never the represented/aliased Z.
      // An original-edge identity has the same rational interpolation from
      // either incident source face; an interior identity belongs to one face.
      R3 original_xyz{{original_xy.x,original_xy.y,originalZ(c,id)}};
      for(int k=0;k<3;++k){const Rat alias=absolute(exact(p[k])-exact(before_alias[k]));
        if(alias>exact(limits_[id].budget))throw std::logic_error("Precision alias escaped original fixed point budget");
        alias_displacement_=std::max(alias_displacement_,alias);
        const Rat error=absolute(exact(p[k])-original_xyz[k]);
        output_.stats.maximum_output_coordinate_error=std::max(output_.stats.maximum_output_coordinate_error,upward(error));
        total_coordinate_bound_=std::max(total_coordinate_bound_,Rat(absolute(exact(before_alias[k])-original_xyz[k])+exact(limits_[id].budget)));
      }
      const Rat height_error=absolute(exact(p[2])-original_xyz[2]);
      const Rat height_bound=absolute(exact(before_alias[2])-original_xyz[2])+exact(limits_[id].budget);
      if(height_error>height_bound)throw std::logic_error("Precision alias exceeded height bound");
      height_error_=std::max(height_error_,height_error);height_bound_=std::max(height_bound_,height_bound);
    }
    const Rat original_area=area2(original),rounded_area=area2(rounded);
    Rat bound2=0;
    for(std::size_t i=0;i<polygon.size();++i) {
      const auto previous=(i+polygon.size()-1)%polygon.size(),next=(i+1)%polygon.size();
      const Rat dx=rounded[i].x-original[i].x,dy=rounded[i].y-original[i].y;
      const Rat nx=rounded[next].x-original[next].x,ny=rounded[next].y-original[next].y;
      bound2+=absolute(dx)*absolute(original[next].y-original[previous].y)+
              absolute(dy)*absolute(original[next].x-original[previous].x)+absolute(dx*ny)+absolute(dy*nx);
    }
    // Signed area displacement also detects a polygon that collapses through
    // zero and reverses inside the fixed coordinate representation budgets.
    const Rat signed_area_error=absolute(original_area-rounded_area)/2;
    if(signed_area_error>bound2/2)throw std::logic_error("Rounded polygon exceeds exact signed area displacement bound");
    const bool representation_collapse=original_area==0||rounded_area==0||((original_area>0)!=(rounded_area>0));
    if(representation_collapse){
      const Rat lost_area=absolute(original_area)/2;
      if(lost_area>bound2/2)throw std::logic_error("Collapsed polygon exceeds its complete displacement certificate");
      addUpper(area_error_,lost_area);addUpper(area_bound_,Rat(bound2/2));
      addUpper(collapsed_area_,lost_area);++output_.stats.collapsed_output_polygons;return;
    }
    const Rat area_error=absolute(absolute(original_area)-absolute(rounded_area))/2;
    addUpper(area_error_,area_error);addUpper(area_bound_,Rat(bound2/2));

    std::vector<Index> normalized;normalized.reserve(polygon.size());
    for(auto id:polygon){id=canonical(id);if(normalized.empty()||normalized.back()!=id)normalized.push_back(id);}
    if(normalized.size()>1&&normalized.front()==normalized.back())normalized.pop_back();
    polygon=std::move(normalized);
    // Exact zero-area folds in the ALREADY REPRESENTED boundary are not terrain
    // area. Trim only an exactly collinear backtrack, or a nonmandatory straight
    // boundary vertex; this is not an XY identity weld. An original-edge point
    // between its neighbors remains mandatory for full/partial T-junctions.
    bool changed=true;
    while(changed&&polygon.size()>3) {
      changed=false;
      for(std::size_t i=0;i<polygon.size();++i) {
        const auto previous=(i+polygon.size()-1)%polygon.size(),next=(i+1)%polygon.size();
        const P a=point(output_.mesh.vertices[polygon[previous]]),b=point(output_.mesh.vertices[polygon[i]]),
                cpoint=point(output_.mesh.vertices[polygon[next]]);
        if(cross(a,b,cpoint)!=0||a==cpoint)continue;
        const bool between=b.x>=std::min(a.x,cpoint.x)&&b.x<=std::max(a.x,cpoint.x)&&
                           b.y>=std::min(a.y,cpoint.y)&&b.y<=std::max(a.y,cpoint.y);
        const auto original_point=xy(c,polygon[i]);bool original_edge=false;
        for(int e=0;e<3;++e)if(cross(c.xy[e],c.xy[(e+1)%3],original_point)==0){original_edge=true;break;}
        if(between&&original_edge)continue;
        polygon.erase(polygon.begin()+i);++output_.stats.represented_collinear_vertices_removed;
        if(!between)++output_.stats.represented_zero_area_backtracks_removed;
        changed=true;break;
      }
    }
    if(polygon.size()<3) {
      if(rounded_area!=0)throw std::logic_error("Identity normalization changed represented area");
      ++output_.stats.collapsed_output_polygons;addUpper(collapsed_area_,Rat(absolute(original_area)/2));return;
    }
    std::vector<P> p;p.reserve(polygon.size());for(auto id:polygon)p.push_back(point(output_.mesh.vertices[id]));
    const Rat a=area2(p);
    Poly represented_boundary;for(auto id:polygon)represented_boundary.push_back(point(output_.mesh.vertices[id]));
    if(area2(represented_boundary)!=rounded_area)throw std::logic_error("Zero-area boundary simplification changed represented coverage");
    if(rounded_area==0){++output_.stats.collapsed_output_polygons;addUpper(collapsed_area_,Rat(absolute(original_area)/2));return;}
    if(a==0||(a>0)!=(original_area>0)||(rounded_area>0)!=(original_area>0))throw std::range_error("Normalized clipped polygon reverses/loses orientation; source_face="+std::to_string(source));
    const bool positive=a>0;const Rat emitted_before=emitted_area_;
    Poly represented;for(auto id:polygon)represented.push_back(point(output_.mesh.vertices[id]));
    while(polygon.size()>3) {
      bool clipped=false;
      for(std::size_t i=0;i<polygon.size();++i) {
        const auto prev=(i+polygon.size()-1)%polygon.size(),next=(i+1)%polygon.size();
        const Rat turn=cross(p[prev],p[i],p[next]);
        const Rat represented_turn=cross(represented[prev],represented[i],represented[next]);
        if((positive&&(turn<=0||represented_turn<=0))||(!positive&&(turn>=0||represented_turn>=0)))continue;
        // Preserve the combinatorial subdivision of an authoritative original
        // mesh edge even when its rounded polyline is microscopically bent.
        // This is an ID/edge-order constraint, not a distance tolerance.
        const unsigned common_edge=source_edge_masks[polygon[prev]]&source_edge_masks[polygon[next]];
        if(common_edge&source_edge_masks[polygon[i]])continue;
        bool skips_source_edge_point=false;
        for(int e=0;e<3&&!skips_source_edge_point;++e)if(common_edge&(1u<<e)) {
          const bool x=absolute(c.xy[(e+1)%3].x-c.xy[e].x)>=absolute(c.xy[(e+1)%3].y-c.xy[e].y);
          const Rat lo=x?represented[prev].x:represented[prev].y,hi=x?represented[next].x:represented[next].y;
          for(std::size_t j=0;j<polygon.size();++j)if(j!=prev&&j!=i&&j!=next&&(source_edge_masks[polygon[j]]&(1u<<e))) {
            const Rat at=x?represented[j].x:represented[j].y;
            if(at>std::min(lo,hi)&&at<std::max(lo,hi)){skips_source_edge_point=true;break;}
          }
        }
        if(skips_source_edge_point)continue;
        bool contains_other=false;
        const std::array<P,3> ear{{p[prev],p[i],p[next]}};
        const std::array<P,3> represented_ear{{represented[prev],represented[i],represented[next]}};
        for(std::size_t j=0;j<p.size();++j)if(j!=prev&&j!=i&&j!=next&&(contains(ear,p[j])||contains(represented_ear,represented[j]))) {
          contains_other=true;break;
        }
        if(contains_other)continue;
        if(polygon.size()==4) {
          std::array<std::size_t,3> remaining;std::size_t at=0;
          for(std::size_t j=0;j<4;++j)if(j!=i)remaining[at++]=j;
          const Rat tail=cross(represented[remaining[0]],represented[remaining[1]],represented[remaining[2]]);
          if((positive&&tail<=0)||(!positive&&tail>=0))continue;
        }
        emit(source,{{polygon[prev],polygon[i],polygon[next]}},turn);
        polygon.erase(polygon.begin()+i);p.erase(p.begin()+i);represented.erase(represented.begin()+i);clipped=true;break;
      }
      if(!clipped){std::ostringstream detail;detail<<std::setprecision(20)<<"Cannot triangulate rounded clipped boundary without dropping a boundary point; source_face="<<source<<" vertices="<<polygon.size();
        for(auto id:polygon){const auto& v=output_.mesh.vertices[id];detail<<" id="<<id<<"("<<v[0]<<","<<v[1]<<","<<v[2]<<")";}
        throw std::runtime_error(detail.str());}
    }
    emit(source,{{polygon[0],polygon[1],polygon[2]}},cross(p[0],p[1],p[2]));
    if(emitted_area_-emitted_before!=absolute(rounded_area)/2)
      throw std::logic_error("Rounded boundary triangulation changed represented area");
  }
  void copy(std::size_t face) { metadata(face,input_.triangles[face]); }
  ClipResult finish() {
    output_.stats.output_faces=output_.mesh.triangles.size();
    output_.stats.projected_area_rounding_error=area_error_;
    output_.stats.projected_area_rounding_error_bound=area_bound_;
    output_.stats.collapsed_exact_area_xy=collapsed_area_;
    output_.stats.maximum_height_coordinate_error=upward(height_error_);
    output_.stats.maximum_height_error_bound=upward(height_bound_);
    output_.stats.maximum_alias_coordinate_displacement=upward(alias_displacement_);
    output_.stats.maximum_total_coordinate_error_bound=upward(total_coordinate_bound_);
    return std::move(output_);
  }
  ClipStats& stats() {return output_.stats;}
 private:
  const TriangleMesh& input_;ClipResult output_;
  std::vector<Index> parent_;
  struct BudgetBox {std::array<long double,3> lo{},hi{};double budget=0;int authority=0;};
  std::vector<BudgetBox> limits_;
  Rat alias_displacement_=0,total_coordinate_bound_=0;
  double area_error_=0,area_bound_=0,collapsed_area_=0;
  Rat emitted_area_=0,height_error_=0,height_bound_=0;
  static double upward(const Rat& value) {
    double result=value.convert_to<double>();
    if(exact(result)<value)result=std::nextafter(result,INFINITY);
    return result;
  }
  static void addUpper(double& total,const Rat& value) {
    if(value<0)throw std::logic_error("Negative term in nonnegative diagnostic bound sum");
    if(value==0)return;
    const double term=upward(value);
    const double next=std::nextafter(total+term,INFINITY);
    if(!std::isfinite(next))throw std::range_error("Diagnostic area bound is not representable");
    total=next;
  }
  Index canonical(Index id) {
    Index root=id;while(parent_[root]!=root)root=parent_[root];
    while(parent_[id]!=id){const auto next=parent_[id];parent_[id]=root;id=next;}return root;
  }
  void normalizeGroup(std::vector<Index> ids) {
    for(auto& id:ids)id=canonical(id);
    auto priority=[&](Index a,Index b){
      if(limits_[a].authority!=limits_[b].authority)return limits_[a].authority<limits_[b].authority;
      if(output_.mesh.vertices[a]!=output_.mesh.vertices[b])return output_.mesh.vertices[a]<output_.mesh.vertices[b];
      return a<b;};
    std::sort(ids.begin(),ids.end(),priority);ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    std::multimap<double,Index> fixed_representatives;
    for(auto id:ids) {
      if(canonical(id)!=id)continue;
      const auto& p=output_.mesh.vertices[id];Index chosen=Index(-1);
      const auto& box=limits_[id];
      for(auto it=fixed_representatives.lower_bound(static_cast<double>(box.lo[0]));
          it!=fixed_representatives.end()&&static_cast<long double>(it->first)<=box.hi[0];++it) {
        const auto candidate=it->second;if(canonical(candidate)!=candidate)continue;
        if(id<input_.vertices.size()&&candidate<input_.vertices.size())continue;
        const auto& q=output_.mesh.vertices[candidate];bool within=true;
        for(int k=0;k<3;++k)within=within&&static_cast<long double>(q[k])>=box.lo[k]&&static_cast<long double>(q[k])<=box.hi[k];
        if(within&&(chosen==Index(-1)||priority(candidate,chosen)))chosen=candidate;
      }
      if(chosen==Index(-1)){fixed_representatives.emplace(p[0],id);continue;}
      // The new representative must satisfy the intersection of ALL original
      // member budgets. This invariant prevents A-B-C proximity-chain drift.
      parent_[id]=chosen;
      for(int k=0;k<3;++k){limits_[chosen].lo[k]=std::max(limits_[chosen].lo[k],box.lo[k]);
        limits_[chosen].hi[k]=std::min(limits_[chosen].hi[k],box.hi[k]);}
      if(p==output_.mesh.vertices[chosen])++output_.stats.rounded_identical_vertices_merged;
      else ++output_.stats.bounded_precision_vertices_merged;
    }
  }
  std::map<Edge,std::map<Rat,Index>> edge_points_;
  std::map<std::size_t,std::map<P,Index>> face_points_;
  std::map<Index,P> new_xy_;
  // Appended IDs are contiguous after the immutable input vertices.
  std::vector<Rat> new_original_z_;
  Index append(const P& xy,const R3& xyz,const Rat& represented_z,const Rat& height_bound,double local_scale=0,bool original_edge=false) {
    Point p;
    for(int k=0;k<3;++k) {
      p[k]=(k==2?represented_z:xyz[k]).convert_to<double>();
      if(!std::isfinite(p[k]))throw std::range_error("Clipped vertex is not representable as finite double");
      const double error=absolute(exact(p[k])-xyz[k]).convert_to<double>();
      output_.stats.maximum_output_coordinate_error=std::max(output_.stats.maximum_output_coordinate_error,error);
    }
    const Rat final_height_error=absolute(exact(p[2])-xyz[2]);
    const Rat final_height_bound=height_bound+absolute(exact(p[2])-represented_z);
    if(final_height_error>final_height_bound)throw std::logic_error("Height reprojection exceeds exact affine rounding bound");
    if(final_height_error>height_error_)height_error_=final_height_error;
    if(final_height_bound>height_bound_)height_bound_=final_height_bound;
    BudgetBox limit;limit.authority=original_edge?1:2;double ulp=0;
    for(double value:p){const double up=std::nextafter(value,INFINITY),down=std::nextafter(value,-INFINITY);
      if(std::isfinite(up))ulp=std::max(ulp,up-value);
      if(std::isfinite(down))ulp=std::max(ulp,value-down);}
    limit.budget=std::max(std::ldexp(local_scale,-40),8*ulp);
    if(!std::isfinite(limit.budget))throw std::range_error("Nonfinite output precision budget");
    output_.stats.maximum_precision_coordinate_budget=std::max(output_.stats.maximum_precision_coordinate_budget,limit.budget);
    for(int k=0;k<3;++k){limit.lo[k]=std::nextafter(static_cast<long double>(p[k])-limit.budget,INFINITY);
      limit.hi[k]=std::nextafter(static_cast<long double>(p[k])+limit.budget,-INFINITY);}
    const Index id=output_.mesh.vertices.size();output_.mesh.vertices.push_back(p);parent_.push_back(id);
    limits_.push_back(limit);new_xy_.emplace(id,xy);new_original_z_.push_back(xyz[2]);return id;
  }
  Rat originalZ(const FaceContext& c,Index id) const {
    if(id<input_.vertices.size()) {
      for(int i=0;i<3;++i)if(c.ids[i]==id)return c.xyz[i][2];
      throw std::logic_error("Foreign original vertex height inside clipped face");
    }
    return new_original_z_.at(id-input_.vertices.size());
  }
  P xy(const FaceContext& c,Index id) const {
    if(id<input_.vertices.size()) {
      for(int i=0;i<3;++i)if(c.ids[i]==id)return c.xy[i];
      throw std::logic_error("Foreign original vertex inside clipped face");
    }
    return new_xy_.at(id);
  }
  void emit(std::size_t source,const std::array<Index,3>& face,const Rat& exact_area) {
    if(exact_area==0)throw std::logic_error("Clipped triangulation lost a boundary point");
    const auto& a=output_.mesh.vertices[face[0]];const auto& b=output_.mesh.vertices[face[1]];
    const auto& c=output_.mesh.vertices[face[2]];
    const long double rounded_area=(static_cast<long double>(b[0])-a[0])*(static_cast<long double>(c[1])-a[1])-
      (static_cast<long double>(b[1])-a[1])*(static_cast<long double>(c[0])-a[0]);
    const Rat actual_area=cross(point(a),point(b),point(c));
    if(actual_area==0 || (actual_area>0)!=(exact_area>0))
      {
      std::ostringstream diagnostic;diagnostic<<std::setprecision(20)
        <<"Exact clipped triangle collapses/inverts in output doubles; source_face="<<source
        <<" owner="<<input_.owners[source]<<" output_vertex_ids="<<face[0]<<","<<face[1]<<","<<face[2]
        <<" exact_area2="<<exact_area<<" rounded_area2="<<rounded_area;
      for(int i=0;i<3;++i){const auto& p=output_.mesh.vertices[face[i]];
        diagnostic<<" p"<<i<<"=("<<p[0]<<","<<p[1]<<","<<p[2]<<")";}
      throw std::range_error(diagnostic.str());
    }
    emitted_area_+=absolute(actual_area)/2;
    metadata(source,face);
  }
  void metadata(std::size_t source,const std::array<Index,3>& face) {
    auto& m=output_.mesh;m.triangles.push_back(face);m.costs.push_back(input_.costs[source]);
    m.owners.push_back(input_.owners[source]);m.reference_xyz.push_back(input_.reference_xyz[source]);
    m.reference_cells.push_back(input_.reference_cells[source]);
    if(!input_.cost_status.empty())m.cost_status.push_back(input_.cost_status[source]);
    output_.source_face.push_back(source);
  }
};
void validate(const TriangleMesh& m) {
  const auto n=m.triangles.size();
  if(m.costs.size()!=n||m.owners.size()!=n||m.reference_xyz.size()!=n||m.reference_cells.size()!=n||
     (!m.cost_status.empty()&&m.cost_status.size()!=n))
    throw std::invalid_argument("Partial-domain mesh metadata size mismatch");
  for(const auto& p:m.vertices)for(double v:p)
    if(!std::isfinite(v))throw std::invalid_argument("Nonfinite source mesh vertex");
  for(const auto& p:m.reference_xyz)for(double v:p)
    if(!std::isfinite(v))throw std::invalid_argument("Nonfinite source reference point");
  for(const auto& f:m.triangles)for(auto id:f)
    if(id>=m.vertices.size())throw std::out_of_range("Source mesh triangle vertex index");
}
}  // namespace

static ClipResult clipPrepared(const TriangleMesh& input,const std::map<Index,const Domain*>& prepared) {
  validate(input);
  Builder builder(input);std::vector<WorkFace> work(input.triangles.size());
  for(std::size_t source=0;source<input.triangles.size();++source) {
    const auto found=prepared.find(input.owners[source]);if(found==prepared.end())continue;
    auto& state=work[source];state.constrained=true;++builder.stats().constrained_faces;
    const auto c=context(input,source);const BBox box=bounds(input,c.ids);
    const Rat full_area=absolute(c.denominator);Rat kept_area=0;std::vector<Poly> pieces;
    const auto& domain=*found->second;
    const auto first=std::lower_bound(domain.prefix_maximum_x.begin(),domain.prefix_maximum_x.end(),box.x0)-domain.prefix_maximum_x.begin();
    for(std::size_t id=std::size_t(first);id<domain.triangles.size();++id) {
      const auto& t=domain.triangles[id];if(t.box.x0>=box.x1)break;
      // A zero-width/height bbox contact has no positive XY area and the
      // previous exact path did not register its boundary-only points either.
      if(t.box.x1<=box.x0||t.box.y1<=box.y0||t.box.y0>=box.y1)continue;
      // The immutable domain has already proved non-overlap. A single convex
      // triangle containing all source vertices proves complete coverage;
      // avoid constructing and summing redundant rational intersections.
      if(contains(t.p,c.xy[0])&&contains(t.p,c.xy[1])&&contains(t.p,c.xy[2])){
        kept_area=full_area;pieces.clear();break;
      }
      Poly p=intersection(Poly(c.xy.begin(),c.xy.end()),t.p);
      if(p.size()<3)continue;
      const Rat area=absolute(area2(p));
      if(area==0)continue;
      kept_area+=area;pieces.push_back(std::move(p));
    }
    builder.stats().constrained_input_area_xy+=(full_area/2).convert_to<double>();
    builder.stats().constrained_output_area_xy+=(kept_area/2).convert_to<double>();
    if(kept_area>full_area)throw std::logic_error("Finite-domain coverage exceeds source face");
    if(kept_area==full_area){++builder.stats().completely_kept_faces;continue;}
    state.full=false;
    if(kept_area==0){++builder.stats().removed_faces;continue;}
    ++builder.stats().partial_faces;
    for(const auto& p:pieces) {
      std::vector<Index> polygon;polygon.reserve(p.size());
      for(const auto& q:p)polygon.push_back(builder.vertex(c,source,q));
      state.polygons.push_back(std::move(polygon));
    }
  }
  builder.normalizeRoundedIdentities(work);
  for(std::size_t source=0;source<input.triangles.size();++source) {
    const auto& state=work[source];
    if(state.full) {
      if(!builder.affected(input.triangles[source])) {builder.copy(source);continue;}
      if(!state.constrained)++builder.stats().split_unconstrained_faces;
      const auto c=context(input,source);
      builder.triangulate(c,source,builder.splitBoundary(c,std::vector<Index>(c.ids.begin(),c.ids.end())));
    }else if(!state.polygons.empty()) {
      const auto c=context(input,source);
      for(const auto& p:builder.localUnionBoundary(c,state.polygons))builder.triangulate(c,source,p);
    }
  }
  return builder.finish();
}
struct PreparedDomain::Impl {
  Domain domain;
  explicit Impl(const std::vector<XYTriangle>& triangles):domain(prepare(ParentDomain{0,triangles})){}
};
PreparedDomain::PreparedDomain(const std::vector<XYTriangle>& triangles)
  :implementation_(std::make_shared<Impl>(triangles)){}
ClipResult clipToPreparedDomain(const TriangleMesh& input,const PreparedDomain& domain,std::uint64_t owner) {
  if(!domain.implementation_)throw std::invalid_argument("Missing prepared finite domain");
  return clipPrepared(input,{{owner,&domain.implementation_->domain}});
}
ClipResult clipToParentDomains(const TriangleMesh& input,const std::vector<ParentDomain>& domains) {
  std::map<Index,Domain> storage;
  for(const auto& d:domains) {
    if(storage.count(d.owner))throw std::invalid_argument("Duplicate finite-domain parent owner");
    storage.emplace(d.owner,prepare(d));
  }
  std::map<Index,const Domain*> prepared;
  for(const auto& item:storage)prepared.emplace(item.first,&item.second);
  return clipPrepared(input,prepared);
}
}}  // namespace unified_surface::partial_domain
