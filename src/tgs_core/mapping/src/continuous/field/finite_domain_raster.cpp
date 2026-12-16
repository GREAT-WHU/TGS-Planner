#include "finite_domain_raster.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace tgs { namespace measured_domain { namespace {
using Rat=boost::multiprecision::cpp_rational;
using Int=boost::multiprecision::cpp_int;
using CellIndex=std::int64_t;
using Vertex=std::size_t;
using Edge=std::array<Vertex,2>;
using XYTriangle=unified_surface::partial_domain::XYTriangle;
struct P {Rat x,y;};
Rat exact(double v) {
  if(!std::isfinite(v))throw std::invalid_argument("Nonfinite finite-domain coordinate");
  std::uint64_t bits;std::memcpy(&bits,&v,sizeof(bits));
  const unsigned exponent=(bits>>52)&2047;
  const auto fraction=bits&((std::uint64_t(1)<<52)-1);
  if(!exponent&&!fraction)return 0;
  Int numerator=exponent?((std::uint64_t(1)<<52)|fraction):fraction;
  if(bits>>63)numerator=-numerator;
  Rat result(numerator);const int power=exponent?int(exponent)-1023-52:-1074;
  if(power>=0)result*=Int(1)<<power;else result/=Int(1)<<-power;
  return result;
}
P point(const Point& p){return {exact(p[0]),exact(p[1])};}
struct EdgeHash {std::size_t operator()(const Edge& e)const {
  auto mix=[](std::uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;
    x*=0x94d049bb133111ebULL;return x^(x>>31);};
  return mix(e[0])^(mix(e[1])+0x9e3779b97f4a7c15ULL);
}};
Edge edge(Vertex a,Vertex b){return a<b?Edge{{a,b}}:Edge{{b,a}};}
CellIndex next(CellIndex k){if(k==std::numeric_limits<CellIndex>::max())throw std::range_error("Grid index increment overflow");return k+1;}
CellIndex previous(CellIndex k){if(k==std::numeric_limits<CellIndex>::min())throw std::range_error("Grid index decrement overflow");return k-1;}
class Grid {
 public:
  explicit Grid(double r):r_(r){if(!std::isfinite(r)||r<=0)throw std::invalid_argument("Invalid finite-domain raster resolution");}
  double line(CellIndex k)const {
    const double p=static_cast<double>(k)*r_;
    if(!std::isfinite(p))throw std::range_error("Grid line not representable as finite double");
    return p;
  }
  void interval(CellIndex k,double& lo,double& hi)const {
    lo=line(k);hi=line(next(k));
    if(!(lo<hi))throw std::range_error("Adjacent grid lines collapse in double precision");
  }
  CellIndex at(double p)const {return at(exact(p));}
  CellIndex at(const Rat& p)const {
    const long double estimate=std::floor(p.convert_to<long double>()/static_cast<long double>(r_));
    if(!std::isfinite(estimate)||estimate<static_cast<long double>(std::numeric_limits<CellIndex>::min())||
       estimate>=static_cast<long double>(std::numeric_limits<CellIndex>::max()))
      throw std::range_error("Finite-domain coordinate outside representable grid indices");
    CellIndex k=static_cast<CellIndex>(estimate);double lo,hi;interval(k,lo,hi);
    while(p<exact(lo)){k=previous(k);interval(k,lo,hi);}
    while(p>=exact(hi)){k=next(k);interval(k,lo,hi);}
    return k;
  }
  CellIndex closedFirst(const Rat& p)const {auto k=at(p);return p==exact(line(k))?previous(k):k;}
 private:double r_;
};
struct Box {double x0,y0,x1,y1;};
bool overlaps(const Box& a,const Box& b){return a.x0<=b.x1&&b.x0<=a.x1&&a.y0<=b.y1&&b.y0<=a.y1;}
Box combine(const Box& a,const Box& b){return {std::min(a.x0,b.x0),std::min(a.y0,b.y0),std::max(a.x1,b.x1),std::max(a.y1,b.y1)};}
struct SourceFace {XYTriangle xy;Box box;std::size_t original;};
class FaceIndex {
  struct Node {Box box;std::size_t begin,end,left=0,right=0;bool leaf=true;};
  const std::vector<SourceFace>& faces_;std::vector<std::size_t> order_;std::vector<Node> nodes_;
  std::size_t build(std::size_t begin,std::size_t end){
    const auto id=nodes_.size();Box box=faces_[order_[begin]].box;
    for(auto i=begin+1;i<end;++i)box=combine(box,faces_[order_[i]].box);
    nodes_.push_back({box,begin,end,0,0,true});
    if(end-begin>8){const bool x=box.x1-box.x0>=box.y1-box.y0;const auto middle=begin+(end-begin)/2;
      std::nth_element(order_.begin()+begin,order_.begin()+middle,order_.begin()+end,[&](std::size_t a,std::size_t b){
        const auto& aa=faces_[a].box;const auto& bb=faces_[b].box;
        const long double ca=x?(static_cast<long double>(aa.x0)+aa.x1):(static_cast<long double>(aa.y0)+aa.y1);
        const long double cb=x?(static_cast<long double>(bb.x0)+bb.x1):(static_cast<long double>(bb.y0)+bb.y1);
        return ca!=cb?ca<cb:a<b;});
      const auto left=build(begin,middle),right=build(middle,end);
      nodes_[id].leaf=false;nodes_[id].left=left;nodes_[id].right=right;
    }return id;
  }
  void query(std::size_t id,const Box& box,std::vector<std::size_t>& out)const {
    const auto& n=nodes_[id];if(!overlaps(n.box,box))return;
    if(n.leaf){for(auto i=n.begin;i<n.end;++i)if(overlaps(faces_[order_[i]].box,box))out.push_back(order_[i]);}
    else{query(n.left,box,out);query(n.right,box,out);}
  }
 public:
  explicit FaceIndex(const std::vector<SourceFace>& faces):faces_(faces){
    order_.resize(faces.size());std::iota(order_.begin(),order_.end(),0);if(!faces.empty())build(0,faces.size());}
  std::vector<std::size_t> query(const Box& box)const{std::vector<std::size_t> out;if(!nodes_.empty())query(0,box,out);std::sort(out.begin(),out.end());return out;}
};
struct Boundary {P a,b;double minimum_y,maximum_y;};
struct Event {CellIndex row;std::size_t edge;bool insert;};
using BoundaryRows=std::map<CellIndex,std::vector<CellIndex>>;
void markBoundary(const Boundary& e,const Grid& grid,BoundaryRows& rows) {
  const Rat miny=std::min(e.a.y,e.b.y),maxy=std::max(e.a.y,e.b.y);
  const auto first=grid.closedFirst(miny),last=grid.at(maxy);
  for(CellIndex y=first;;y=next(y)) {
    double y0,y1;grid.interval(y,y0,y1);Rat xmin,xmax;
    if(e.a.y==e.b.y){xmin=std::min(e.a.x,e.b.x);xmax=std::max(e.a.x,e.b.x);}
    else{
      Rat t0=(exact(y0)-e.a.y)/(e.b.y-e.a.y),t1=(exact(y1)-e.a.y)/(e.b.y-e.a.y);
      if(t1<t0)std::swap(t0,t1);
      t0=std::max(Rat(0),t0);t1=std::min(Rat(1),t1);
      if(t0>t1){if(y==last)break;continue;}
      const Rat a=e.a.x+t0*(e.b.x-e.a.x),b=e.a.x+t1*(e.b.x-e.a.x);
      xmin=std::min(a,b);xmax=std::max(a,b);
    }
    const auto left=grid.closedFirst(xmin),right=grid.at(xmax);auto& row=rows[y];
    for(CellIndex x=left;;x=next(x)){row.push_back(x);if(x==right)break;}
    if(y==last)break;
  }
}
RasterCell clipCell(CellIndex x,CellIndex y,const Grid& grid,const std::vector<SourceFace>& faces,
                    const FaceIndex& index,const unified_surface::partial_domain::PreparedDomain& prepared,RasterResult& result,bool& positive) {
  using namespace unified_surface;
  double x0,x1,y0,y1;grid.interval(x,x0,x1);grid.interval(y,y0,y1);
  const auto candidates=index.query({x0,y0,x1,y1});positive=false;
  if(candidates.empty()){++result.stats.empty_boundary_cells;return {};}
  TriangleMesh square;square.vertices={{{x0,y0,0}},{{x1,y0,0}},{{x0,y1,0}},{{x1,y1,0}}};
  square.triangles={{{0,1,2}},{{1,3,2}}};square.costs={0,0};square.owners={0,0};
  square.reference_xyz={{{x0,y0,0}},{{x0,y0,0}}};square.reference_cells={0,0};
  ++result.stats.exact_clipped_cells;
  auto clipped=partial_domain::clipToPreparedDomain(square,prepared);
  if(clipped.mesh.triangles.empty()){++result.stats.empty_boundary_cells;return {};}
  positive=true;RasterCell cell;cell.x=x;cell.y=y;cell.area=clipped.stats.constrained_output_area_xy;
  if(!(cell.area>0)||!std::isfinite(cell.area))throw std::range_error("Positive clipped cell area is not representable as double");
  if(clipped.stats.completely_kept_faces==2){cell.full=true;++result.stats.full_boundary_cells;return cell;}
  ++result.stats.partial_cells;cell.triangle_offset=result.partial_triangles.size();
  for(const auto& f:clipped.mesh.triangles) {
    XYTriangle triangle;
    for(int i=0;i<3;++i){const auto& p=clipped.mesh.vertices[f[i]];triangle[i]={{p[0],p[1]}};}
    result.partial_triangles.push_back(triangle);
  }
  cell.triangle_count=result.partial_triangles.size()-cell.triangle_offset;return cell;
}
}  // namespace

static RasterResult rasterizeImpl(const FiniteMeasuredDomain& domain,const std::vector<std::size_t>& face_ids,double resolution,bool cell_cover) {
  Grid grid(resolution);RasterResult result;result.stats.source_faces=face_ids.size();if(face_ids.empty())return result;
  std::unordered_set<std::size_t> seen;std::unordered_map<Edge,unsigned,EdgeHash> counts;
  std::vector<SourceFace> faces;if(!cell_cover)faces.reserve(face_ids.size());long double source_area=0;
  for(auto id:face_ids){
    if(id>=domain.faces.size())throw std::out_of_range("Raster face ID outside finite domain");
    if(!seen.insert(id).second)throw std::invalid_argument("Duplicate raster component face ID");
    const auto f=domain.faces[id];XYTriangle xy;
    for(int i=0;i<3;++i){if(f[i]>=domain.vertices_xy.size())throw std::out_of_range("Raster domain vertex ID");
      const auto& p=domain.vertices_xy[f[i]];if(!std::isfinite(p[0])||!std::isfinite(p[1]))throw std::invalid_argument("Nonfinite raster domain vertex");
      xy[i]={{p[0],p[1]}};const auto key=edge(f[i],f[(i+1)%3]);if(++counts[key]>2)throw std::invalid_argument("Nonmanifold finite-domain edge");}
    const long double a=(static_cast<long double>(xy[1][0])-xy[0][0])*(static_cast<long double>(xy[2][1])-xy[0][1])-
      (static_cast<long double>(xy[1][1])-xy[0][1])*(static_cast<long double>(xy[2][0])-xy[0][0]);
    if(a==0) {
      const auto pa=point(domain.vertices_xy[f[0]]),pb=point(domain.vertices_xy[f[1]]),pc=point(domain.vertices_xy[f[2]]);
      Rat exact_area=(pb.x-pa.x)*(pc.y-pa.y)-(pb.y-pa.y)*(pc.x-pa.x);
      if(exact_area==0)throw std::invalid_argument("Degenerate raster domain face");
      if(exact_area<0)exact_area=-exact_area;
      source_area+=exact_area.convert_to<long double>()/2;
    }else source_area+=std::abs(a)/2;
    if(!cell_cover){const Box box{std::min({xy[0][0],xy[1][0],xy[2][0]}),std::min({xy[0][1],xy[1][1],xy[2][1]}),
                  std::max({xy[0][0],xy[1][0],xy[2][0]}),std::max({xy[0][1],xy[1][1],xy[2][1]})};
    faces.push_back({xy,box,id});}
  }
  result.stats.source_area=static_cast<double>(source_area);
  std::vector<Edge> boundary_ids;for(const auto& item:counts)if(item.second==1)boundary_ids.push_back(item.first);
  std::sort(boundary_ids.begin(),boundary_ids.end());counts.clear();counts.rehash(0);seen.clear();
  if(boundary_ids.empty())throw std::invalid_argument("Nonempty finite component has no boundary");
  std::vector<Boundary> boundary;boundary.reserve(boundary_ids.size());BoundaryRows boundary_rows;
  std::vector<Event> events;events.reserve(boundary_ids.size()*2);
  for(const auto& e:boundary_ids){const auto& a=domain.vertices_xy[e[0]];const auto& b=domain.vertices_xy[e[1]];
    Boundary q{point(a),point(b),std::min(a[1],b[1]),std::max(a[1],b[1])};
    markBoundary(q,grid,boundary_rows);const auto id=boundary.size();
    if(a[1]!=b[1]){events.push_back({grid.closedFirst(exact(q.minimum_y)),id,true});
      events.push_back({next(grid.at(q.maximum_y)),id,false});}
    boundary.push_back(std::move(q));}
  result.stats.true_boundary_edges=boundary.size();
  for(auto& row:boundary_rows){auto& x=row.second;std::sort(x.begin(),x.end());x.erase(std::unique(x.begin(),x.end()),x.end());
    result.stats.boundary_candidate_cells+=x.size();}
  std::sort(events.begin(),events.end(),[](const Event& a,const Event& b){
    if(a.row!=b.row)return a.row<b.row;
    if(a.insert!=b.insert)return a.insert<b.insert;
    return a.edge<b.edge;});
  std::vector<XYTriangle> complete_triangles;complete_triangles.reserve(faces.size());
  for(const auto& face:faces)complete_triangles.push_back(face.xy);
  std::unique_ptr<unified_surface::partial_domain::PreparedDomain> prepared;
  if(!cell_cover)prepared.reset(new unified_surface::partial_domain::PreparedDomain(complete_triangles));
  std::unique_ptr<FaceIndex>face_index;if(!cell_cover)face_index.reset(new FaceIndex(faces));std::set<std::size_t> active;std::size_t event=0;long double output_area=0;
  const CellIndex first=boundary_rows.begin()->first,last=boundary_rows.rbegin()->first;
  for(CellIndex y=first;;y=next(y)) {
    while(event<events.size()&&events[event].row<=y){const auto& e=events[event++];if(e.insert)active.insert(e.edge);else active.erase(e.edge);}
    double y0,y1;grid.interval(y,y0,y1);const Rat yc=(exact(y0)+exact(y1))/2;
    std::vector<Rat> crossings;crossings.reserve(active.size());
    for(auto id:active){const auto& e=boundary[id];
      if(yc<std::min(e.a.y,e.b.y)||yc>=std::max(e.a.y,e.b.y))continue;
      crossings.push_back(e.a.x+(yc-e.a.y)*(e.b.x-e.a.x)/(e.b.y-e.a.y));}
    std::sort(crossings.begin(),crossings.end());
    if(crossings.size()%2)throw std::invalid_argument("Finite-domain boundary has odd scanline parity");
    const auto found=boundary_rows.find(y);static const std::vector<CellIndex> empty;
    const auto& bx=found==boundary_rows.end()?empty:found->second;std::vector<RasterCell> row;
    for(std::size_t k=0;k<crossings.size();k+=2){if(crossings[k]==crossings[k+1])continue;
      const auto lo=grid.at(crossings[k]),hi=grid.at(crossings[k+1]);
      auto bi=std::lower_bound(bx.begin(),bx.end(),lo);
      for(CellIndex x=lo;;x=next(x)) {
        while(bi!=bx.end()&&*bi<x)++bi;
        if(bi==bx.end()||*bi!=x){double x0,x1;grid.interval(x,x0,x1);
          RasterCell cell;cell.x=x;cell.y=y;cell.full=true;cell.area=static_cast<double>((static_cast<long double>(x1)-x0)*(static_cast<long double>(y1)-y0));
          if(!(cell.area>0)||!std::isfinite(cell.area))throw std::range_error("Full cell area is not representable as double");
          row.push_back(cell);++result.stats.full_interior_cells;}
        if(x==hi)break;
      }
    }
    for(auto x:bx){
      if(cell_cover){double x0,x1;grid.interval(x,x0,x1);RasterCell cell;cell.x=x;cell.y=y;cell.full=true;
        cell.area=static_cast<double>((static_cast<long double>(x1)-x0)*(static_cast<long double>(y1)-y0));
        row.push_back(cell);++result.stats.full_boundary_cells;
      }else{bool positive;auto cell=clipCell(x,y,grid,faces,*face_index,*prepared,result,positive);if(positive)row.push_back(cell);}
    }
    std::sort(row.begin(),row.end(),[](const RasterCell& a,const RasterCell& b){return a.x<b.x;});
    for(std::size_t i=0;i<row.size();++i){if(i&&row[i].x==row[i-1].x)throw std::logic_error("Duplicate raster cell from scanline intervals");
      output_area+=row[i].area;result.cells.push_back(row[i]);}
    if(y==last)break;
  }
  result.stats.raster_area=static_cast<double>(output_area);return result;
}
RasterResult rasterizeFiniteDomain(const FiniteMeasuredDomain& domain,const std::vector<std::size_t>& ids,double resolution){return rasterizeImpl(domain,ids,resolution,false);}
RasterResult rasterizeFiniteDomainCellCover(const FiniteMeasuredDomain& domain,const std::vector<std::size_t>& ids,double resolution){return rasterizeImpl(domain,ids,resolution,true);}
}}  // namespace tgs::measured_domain
