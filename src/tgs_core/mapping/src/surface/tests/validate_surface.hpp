#pragma once
#include "fixtures.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace unified_surface { namespace tests {
struct Check {std::string name;bool passed;std::string detail;};
struct Validation {
  std::string fixture;std::vector<Check> checks;
  void add(std::string name,bool passed,std::string detail={}){checks.push_back({std::move(name),passed,std::move(detail)});}
  bool passed()const{for(const auto& c:checks)if(!c.passed)return false;return true;}
};
inline std::string pointText(const Point& p){std::ostringstream s;s<<std::setprecision(5)<<'('<<p[0]<<','<<p[1]<<','<<p[2]<<')';return s.str();}
inline Point center(const SurfaceCell& c,double r){return {(c.x+.5)*r,(c.y+.5)*r,(c.z[0]+c.z[1]+c.z[2]+c.z[3])*.25};}
inline double bilinear(const SurfaceCell& c,double u,double v){return c.z[0]*(1-u)*(1-v)+c.z[1]*u*(1-v)+c.z[2]*(1-u)*v+c.z[3]*u*v;}
inline bool groundTruth(const Fixture& f,const Point& p,double tolerance=.055){
  for(const auto& s:f.truth_support)if(inside(s.bounds,p[0],p[1],1e-7)&&std::abs(p[2]-(s.plane[0]*p[0]+s.plane[1]*p[1]+s.plane[2]))<=tolerance)return true;
  return false;
}
inline bool solidAt(const Fixture& f,const Point& p,double clearance=.03){
  for(const auto& b:f.truth_obstacles)if(p[0]>b.xmin+1e-8&&p[0]<b.xmax-1e-8&&p[1]>b.ymin+1e-8&&p[1]<b.ymax-1e-8&&p[2]+clearance>b.zmin&&p[2]<b.zmax-1e-8)return true;
  return false;
}
// Sparse cell lookup. A query can select a height layer but cannot repair it.
struct Location {size_t id=size_t(-1);double z=0,error=std::numeric_limits<double>::infinity();};
struct CellXY {std::int64_t x,y;bool operator==(const CellXY& o)const{return x==o.x&&y==o.y;}};
struct CellHash {size_t operator()(CellXY p)const{return std::hash<std::int64_t>{}(p.x)^(std::hash<std::int64_t>{}(p.y)+0x9e3779b97f4a7c15ULL);}};
struct Lookup {
  const SurfaceModel& m;std::unordered_map<CellXY,std::vector<size_t>,CellHash> ids;
  explicit Lookup(const SurfaceModel& model):m(model){for(size_t i=0;i<m.cells.size();++i)ids[{m.cells[i].x,m.cells[i].y}].push_back(i);}
  Location find(Point p,double tolerance=.055,bool free_only=false)const{
    Location best;const double r=m.config.resolution;
    const double qx=p[0]/r,qy=p[1]/r;
    const double ex=32*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(qx)),ey=32*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(qy));
    const double nx=std::round(qx),ny=std::round(qy);
    const bool boundary_x=std::abs(qx-nx)<=ex,boundary_y=std::abs(qy-ny)<=ey;
    // A representable value just below a grid line belongs to the closed edge
    // of BOTH incident cells. Ordinary interior queries search only their cell.
    const std::int64_t x=boundary_x?std::int64_t(nx):std::int64_t(std::floor(qx)),y=boundary_y?std::int64_t(ny):std::int64_t(std::floor(qy));
    for(int dx=boundary_x?-1:0;dx<=0;++dx)for(int dy=boundary_y?-1:0;dy<=0;++dy){auto it=ids.find({x+dx,y+dy});if(it==ids.end())continue;
      for(auto id:it->second){const auto& c=m.cells[id];if(free_only&&c.cost)continue;double u=qx-c.x,v=qy-c.y;if(u<-ex||u>1+ex||v<-ey||v>1+ey)continue;
        u=std::max(0.,std::min(1.,u));v=std::max(0.,std::min(1.,v));
        const double z=bilinear(c,u,v),error=std::abs(z-p[2]);if(error<best.error)best={id,z,error};}}
    if(best.error>tolerance)best.id=size_t(-1);return best;
  }
};
inline bool inGate(const SurfaceCell& c,double r,const Prism& gate){return inside(gate,center(c,r));}
inline std::vector<size_t> shortestRoute(const SurfaceModel& m,const std::vector<std::vector<size_t>>& adj,size_t from,size_t to,const Prism* removed=nullptr){
  if(from>=m.cells.size()||to>=m.cells.size()||m.cells[from].cost||m.cells[to].cost)return {};
  if(removed&&(inGate(m.cells[from],m.config.resolution,*removed)||inGate(m.cells[to],m.config.resolution,*removed)))return {};
  std::vector<size_t> parent(m.cells.size(),size_t(-1));std::deque<size_t> q;parent[from]=from;q.push_back(from);
  while(!q.empty()){auto i=q.front();q.pop_front();if(i==to)break;
    for(auto j:adj[i])if(parent[j]==size_t(-1)&&!m.cells[j].cost&&(!removed||!inGate(m.cells[j],m.config.resolution,*removed))){parent[j]=i;q.push_back(j);}}
  if(parent[to]==size_t(-1))return {};std::vector<size_t> out;for(auto i=to;;i=parent[i]){out.push_back(i);if(i==from)break;}std::reverse(out.begin(),out.end());return out;
}
inline Point interpolate(const Point& a,const Point& b,double t){return {a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t};}
inline std::vector<Point> clipPlane(const std::vector<Point>& input,int axis,double bound,bool lower){
  std::vector<Point> out;if(input.empty())return out;auto prev=input.back();double dp=lower?prev[axis]-bound:bound-prev[axis];
  for(auto cur:input){double dc=lower?cur[axis]-bound:bound-cur[axis];bool pin=dp>=-1e-12,cin=dc>=-1e-12;
    if(pin!=cin)out.push_back(interpolate(prev,cur,dp/(dp-dc)));if(cin)out.push_back(cur);prev=cur;dp=dc;}return out;
}
inline double polygonArea3D(const std::vector<Point>& p){
  if(p.size()<3)return 0;Point sum{0,0,0};for(size_t i=1;i+1<p.size();++i){Point a{p[i][0]-p[0][0],p[i][1]-p[0][1],p[i][2]-p[0][2]},b{p[i+1][0]-p[0][0],p[i+1][1]-p[0][1],p[i+1][2]-p[0][2]};sum[0]+=a[1]*b[2]-a[2]*b[1];sum[1]+=a[2]*b[0]-a[0]*b[2];sum[2]+=a[0]*b[1]-a[1]*b[0];}return .5*std::sqrt(sum[0]*sum[0]+sum[1]*sum[1]+sum[2]*sum[2]);
}
inline double trianglePrismArea(std::array<Point,3> tri,const Prism& b){
  std::vector<Point> p(tri.begin(),tri.end());const std::array<double,3> lo{b.xmin,b.ymin,b.zmin},hi{b.xmax,b.ymax,b.zmax};
  for(int a=0;a<3;++a){p=clipPlane(p,a,lo[a],true);p=clipPlane(p,a,hi[a],false);}return polygonArea3D(p);
}
inline std::array<Point,3> cellTriangle(const SurfaceCell& c,double r,int which){
  const std::array<int,3> corners=which?std::array<int,3>{0,3,2}:std::array<int,3>{0,1,3};std::array<Point,3> tri;
  for(int j=0;j<3;++j){int k=corners[j];tri[j]={(c.x+(k&1))*r,(c.y+(k>>1))*r,c.z[k]};}return tri;
}
inline Validation validateSurface(const Fixture& f,const SurfaceModel& m,const TriangleMesh* mesh=nullptr){
  Validation out;out.fixture=f.name;const double r=m.config.resolution;Lookup lookup(m);
  size_t bad_finite=0,bad_corner=0,bad_link=0,bad_support=0,bad_free=0,bad_link_truth=0;std::string corner_example,support_example,free_example,link_example;
  size_t duplicate_geometry=0;std::string duplicate_example;
  for(const auto& column:lookup.ids)for(size_t j=0;j<column.second.size();++j){const auto& c=m.cells[column.second[j]];for(size_t i=0;i<j;++i){const auto& prev=m.cells[column.second[i]];bool same=true;for(int k=0;k<4;++k)same&=std::abs(c.z[k]-prev.z[k])<=1e-8;if(same){++duplicate_geometry;if(duplicate_example.empty())duplicate_example="cell="+std::to_string(c.x)+","+std::to_string(c.y)+" ids="+std::to_string(column.second[i])+","+std::to_string(column.second[j]);break;}}}
  out.add("no_duplicate_same_xy_geometry",duplicate_geometry==0,"duplicate_cells="+std::to_string(duplicate_geometry)+" first="+duplicate_example);
  for(const auto& p:m.vertices)for(auto v:p)bad_finite+=!std::isfinite(v);
  for(const auto& c:m.cells){for(int k=0;k<4;++k){bool bad=c.vertex[k]>=m.vertices.size()||!std::isfinite(c.z[k]);if(!bad){const auto& p=m.vertices[c.vertex[k]];bad=std::abs(p[0]-(c.x+(k&1))*r)>1e-8||std::abs(p[1]-(c.y+(k>>1))*r)>1e-8||std::abs(p[2]-c.z[k])>1e-9;}if(bad){++bad_corner;corner_example="cell "+std::to_string(c.x)+","+std::to_string(c.y);}}
    // Interior physical probes avoid classifying a boundary contact as area.
    for(double u:{.125,.5,.875})for(double v:{.125,.5,.875}){Point p{(c.x+u)*r,(c.y+v)*r,bilinear(c,u,v)};
      if(!groundTruth(f,p)){++bad_support;if(support_example.empty())support_example=pointText(p);}
      if(!c.cost&&solidAt(f,p)){++bad_free;if(free_example.empty())free_example=pointText(p);}}
  }
  out.add("finite_vertices",bad_finite==0,"nonfinite="+std::to_string(bad_finite));
  out.add("authoritative_cell_vertices",bad_corner==0,"bad="+std::to_string(bad_corner)+" "+corner_example);
  out.add("mapped_surface_matches_independent_support",bad_support==0,"bad_samples="+std::to_string(bad_support)+" first="+support_example);
  out.add("free_surface_excludes_solid_obstacles",bad_free==0,"bad_samples="+std::to_string(bad_free)+" first="+free_example);
  std::vector<std::vector<size_t>> adj(m.cells.size());
  for(const auto& edge:m.links){if(edge.first>=m.cells.size()||edge.second>=m.cells.size()){++bad_link;continue;}const auto& a=m.cells[edge.first];const auto& b=m.cells[edge.second];
    const auto da=std::abs(a.x-b.x),db=std::abs(a.y-b.y);if(da+db!=1){++bad_link;continue;}auto pa=center(a,r),pb=center(b,r);if(std::abs(pa[2]-pb[2])>m.config.max_step+.02)++bad_link;
    adj[edge.first].push_back(edge.second);adj[edge.second].push_back(edge.first);
    if(!a.cost&&!b.cost){bool invalid=false;for(int k=0;k<=8;++k){auto p=interpolate(pa,pb,k/8.);
      // A legal step edge need not put the robot's foot on a fictitious ramp.
      // Resolve support from analytical truth at each XY, allowing the declared
      // single-step excursion, then test solids at that physical support Z.
      double error=std::numeric_limits<double>::infinity(),z=p[2];for(const auto& s:f.truth_support)if(inside(s.bounds,p[0],p[1])){double candidate=s.plane[0]*p[0]+s.plane[1]*p[1]+s.plane[2];if(std::abs(candidate-p[2])<error){error=std::abs(candidate-p[2]);z=candidate;}}
      const double tolerance=(k==0||k==8)? .08:(edge.step?m.config.max_step+.02:.065);p[2]=z;if(error>tolerance||solidAt(f,p))invalid=true;
    }if(invalid){++bad_link_truth;if(link_example.empty())link_example=pointText(pa)+" -> "+pointText(pb);}}
  }
  out.add("links_have_adjacent_valid_endpoints",bad_link==0,"bad_links="+std::to_string(bad_link));
  out.add("free_links_match_independent_truth",bad_link_truth==0,"bad_links="+std::to_string(bad_link_truth)+" first="+link_example);
  for(const auto& p:f.probes){auto loc=lookup.find(p.xyz,p.height_tolerance);bool exists=loc.id!=size_t(-1);bool okay=p.expect==Expect::Absent?!exists:exists;
    if(exists&&p.expect==Expect::Free)okay=m.cells[loc.id].cost==0;
    if(exists&&p.expect==Expect::Blocked)okay=m.cells[loc.id].cost!=0;
    std::string detail="xyz="+pointText(p.xyz)+" found="+std::to_string(exists);if(exists)detail+=" height="+std::to_string(loc.z)+" cost="+std::to_string(m.cells[loc.id].cost);
    out.add("probe:"+p.name,okay,detail);
  }
  for(const auto& forbidden:f.forbidden){double area=0;for(const auto& c:m.cells)if(forbidden.any_support||!c.cost)for(int k=0;k<2;++k)area+=trianglePrismArea(cellTriangle(c,r,k),forbidden.bounds);
    out.add("forbidden_surface:"+forbidden.name,area<1e-9,"intersection_area="+std::to_string(area));}
  for(const auto& route:f.routes){auto from=lookup.find(route.start,.08,true),to=lookup.find(route.goal,.08,true);bool endpoints=from.id!=size_t(-1)&&to.id!=size_t(-1);
    out.add("route_endpoints:"+route.name,endpoints,"start="+pointText(route.start)+" goal="+pointText(route.goal));auto path=endpoints?shortestRoute(m,adj,from.id,to.id):std::vector<size_t>{};
    out.add("route_connectivity:"+route.name,endpoints&&(route.connected?!path.empty():path.empty()),"returned_cells="+std::to_string(path.size())+" expected_connected="+std::to_string(route.connected));
    if(route.connected&&endpoints)for(size_t i=0;i<route.mandatory_gates.size();++i){const auto cut=shortestRoute(m,adj,from.id,to.id,&route.mandatory_gates[i]);out.add("mandatory_gate:"+route.name+":"+std::to_string(i),!path.empty()&&cut.empty(),"route_after_removing_real_gate="+std::to_string(cut.size()));}
  }
  // Executed body positions are independent positive witnesses. Determine each
  // footprint point's own true support height; a low stair can cross two risers.
  // Costs are checked at the body center only: requiring inflated free cost at
  // every footprint sample would inflate the robot twice.
  size_t trajectory_bad_center=0,trajectory_bad_footprint=0,truth_bad_trajectory=0;std::string trajectory_example,footprint_example;
  for(size_t k=0;k<f.input.trajectory.size();++k){auto body=f.input.trajectory[k];Point p{body[0],body[1],body[2]-f.config.sensor_height};
    if(!groundTruth(f,p,.02)||solidAt(f,p)){++truth_bad_trajectory;continue;}
    auto loc=lookup.find(p,.08,true);if(loc.id==size_t(-1)){++trajectory_bad_center;if(trajectory_example.empty())trajectory_example=pointText(p);}
    for(double dx:{-.30,-.15,0.,.15,.30})for(double dy:{-.30,-.15,0.,.15,.30}){if(dx*dx+dy*dy>f.config.robot_half_width*f.config.robot_half_width)continue;Point q{p[0]+dx,p[1]+dy,p[2]};double nearest=std::numeric_limits<double>::infinity(),height=0;
      for(const auto& s:f.truth_support)if(inside(s.bounds,q[0],q[1])){double z=s.plane[0]*q[0]+s.plane[1]*q[1]+s.plane[2];if(std::abs(z-p[2])<nearest){nearest=std::abs(z-p[2]);height=z;}}
      if(nearest>2*f.config.max_step+.02){++truth_bad_trajectory;continue;}q[2]=height;if(solidAt(f,q)){++truth_bad_trajectory;continue;}
      if(lookup.find(q,.08).id==size_t(-1)){++trajectory_bad_footprint;if(footprint_example.empty())footprint_example=pointText(q);}}
  }
  out.add("fixture_executed_trajectory_is_physically_valid",truth_bad_trajectory==0,"bad_samples="+std::to_string(truth_bad_trajectory));
  out.add("executed_trajectory_centers_retained",trajectory_bad_center==0,"bad_samples="+std::to_string(trajectory_bad_center)+" first="+trajectory_example);
  out.add("executed_trajectory_footprint_support_retained",trajectory_bad_footprint==0,"bad_samples="+std::to_string(trajectory_bad_footprint)+" first="+footprint_example);
  if(mesh){size_t invalid=0,bad_mesh_support=0;std::string mesh_example;bool sizes=mesh->costs.size()==mesh->triangles.size()&&mesh->owners.size()==mesh->triangles.size();out.add("mesh_attribute_lengths",sizes);
    for(const auto& tri:mesh->triangles){bool valid=true;for(auto i:tri)valid&=i<mesh->vertices.size();if(!valid){++invalid;continue;}auto a=mesh->vertices[tri[0]],b=mesh->vertices[tri[1]],c=mesh->vertices[tri[2]];
      for(auto uv:std::array<std::array<double,2>,4>{{{{1./3,1./3}},{{.1,.1}},{{.8,.1}},{{.1,.8}}}}){Point p{};for(int k=0;k<3;++k)p[k]=(1-uv[0]-uv[1])*a[k]+uv[0]*b[k]+uv[1]*c[k];if(!groundTruth(f,p)){++bad_mesh_support;if(mesh_example.empty())mesh_example=pointText(p);}}
    }out.add("mesh_triangle_indices",invalid==0,"invalid="+std::to_string(invalid));out.add("adaptive_mesh_independent_support",bad_mesh_support==0,"bad_samples="+std::to_string(bad_mesh_support)+" first="+mesh_example);
    for(const auto& forbidden:f.forbidden){double area=0;for(size_t i=0;i<mesh->triangles.size();++i){if(!forbidden.any_support&&i<mesh->costs.size()&&mesh->costs[i])continue;auto t=mesh->triangles[i];if(t[0]>=mesh->vertices.size()||t[1]>=mesh->vertices.size()||t[2]>=mesh->vertices.size())continue;area+=trianglePrismArea({mesh->vertices[t[0]],mesh->vertices[t[1]],mesh->vertices[t[2]]},forbidden.bounds);}out.add("mesh_forbidden_surface:"+forbidden.name,area<1e-9,"intersection_area="+std::to_string(area));}
  }
  return out;
}
inline std::string jsonEscape(const std::string& v){std::string out="\"";for(unsigned char c:v){if(c=='"'||c=='\\'){out+='\\';out+=char(c);}else if(c=='\n')out+="\\n";else if(c=='\r')out+="\\r";else if(c=='\t')out+="\\t";else if(c>=32)out+=char(c);}return out+'"';}
inline void writeJson(std::ostream& o,const std::vector<Validation>& results){o<<"{\n  \"scope\": \"synthetic RAW/trajectory, independent finite physical truth; not real-map acceptance\",\n  \"fixtures\": [\n";for(size_t i=0;i<results.size();++i){const auto& r=results[i];if(i)o<<",\n";o<<"    {\"name\": "<<jsonEscape(r.fixture)<<", \"passed\": "<<(r.passed()?"true":"false")<<", \"checks\": [\n";for(size_t j=0;j<r.checks.size();++j){const auto& c=r.checks[j];if(j)o<<",\n";o<<"      {\"name\": "<<jsonEscape(c.name)<<", \"passed\": "<<(c.passed?"true":"false")<<", \"detail\": "<<jsonEscape(c.detail)<<"}";}o<<"\n    ]}";}o<<"\n  ]\n}\n";}
} } // namespace unified_surface::tests
