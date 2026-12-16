#include "mesh.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace unified_surface {
namespace {
using Index=std::uint64_t;
constexpr std::size_t missing=std::numeric_limits<std::size_t>::max();
constexpr std::uint32_t refine_mask=HeightFeature|BoundaryFeature|ObstacleProjection;
struct QuadHash {
  std::size_t operator()(const std::array<Index,4>& key)const {
    std::uint64_t value=0x9e3779b97f4a7c15ULL;
    for(auto item:key){item^=item>>30;item*=0xbf58476d1ce4e5b9ULL;item^=item>>27;
      item*=0x94d049bb133111ebULL;value^=(item^(item>>31))+0x9e3779b97f4a7c15ULL+(value<<6)+(value>>2);}
    return static_cast<std::size_t>(value);
  }
};
struct Node {
  std::int64_t x=0,y=0;
  std::uint64_t side=1,sheet=0;
  std::array<Index,4> corner{};
  std::size_t owner=0;
  std::uint8_t cost=0;
  bool mergeable=true,feature=false;
  double error_bound=0;
  // A merged block owns the exact row-major source-cell inventory. Unit cells
  // use owner directly, avoiding one heap allocation per original cell.
  std::vector<std::size_t> cells;
};
struct Record {
  std::uint64_t sheet;
  std::int64_t x,y;
  unsigned quadrant;
  std::size_t node;
};
long double crossXY(const Point& a,const Point& b,const Point& c){
  return ((long double)b[0]-a[0])*((long double)c[1]-a[1])-
         ((long double)b[1]-a[1])*((long double)c[0]-a[0]);
}
bool finite(const Point& p){return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);}
bool closeXY(double a,long double b){
  const long double scale=std::max({1.L,std::abs((long double)a),std::abs(b)});
  return std::abs((long double)a-b)<=128*std::numeric_limits<double>::epsilon()*scale;
}
bool regularCell(const SurfaceModel& model,const SurfaceCell& cell){
  const auto& sw=model.vertices[cell.vertex[0]];
  const long double r=model.config.resolution;
  constexpr int ox[4]={0,1,0,1},oy[4]={0,0,1,1};
  for(unsigned k=0;k<4;++k){const auto& p=model.vertices[cell.vertex[k]];
    if(!closeXY(p[0],(long double)sw[0]+ox[k]*r) || !closeXY(p[1],(long double)sw[1]+oy[k]*r))return false;}
  return true;
}
bool parentRecord(const Node& node,std::size_t index,Record& record){
  if(node.side>std::uint64_t(std::numeric_limits<std::int64_t>::max()/2))return false;
  const auto span=static_cast<std::int64_t>(node.side*2);
  auto floor=[&](std::int64_t value,std::int64_t& aligned){
    auto quotient=value/span;if(value%span<0)--quotient;
    if(quotient<std::numeric_limits<std::int64_t>::min()/span ||
       quotient>std::numeric_limits<std::int64_t>::max()/span)return false;
    aligned=quotient*span;return true;
  };
  std::int64_t px,py;if(!floor(node.x,px) || !floor(node.y,py))return false;
  const auto dx=std::uint64_t(node.x)-std::uint64_t(px),dy=std::uint64_t(node.y)-std::uint64_t(py);
  record={node.sheet,px,py,unsigned(dx>=node.side)+2*unsigned(dy>=node.side),index};
  return true;
}
template<class Function>void eachCell(const Node& node,Function function){
  if(node.side==1)function(node.owner);else for(auto cell:node.cells)function(cell);
}
// Verify every source cell, not only the four exterior corners. A node can never
// cross a hole, an overlapping XY mode, a cost border, or an ID-discontinuous seam.
bool combine(const SurfaceModel& model,const std::vector<std::size_t>& incidence,
    const Node& a,const Node& b,const Node& c,const Node& d,
    Node& parent,MeshStats& stats){
  if(a.cost!=b.cost || a.cost!=c.cost || a.cost!=d.cost){++stats.rejected_cost;return false;}
  if(!a.mergeable || !b.mergeable || !c.mergeable || !d.mergeable)return false;
  const std::uint64_t side=a.side*2;
  if(side/a.side!=2 || side>std::numeric_limits<std::size_t>::max()/side)return false;
  const auto area=static_cast<std::size_t>(side*side);
  parent.x=a.x;parent.y=a.y;parent.side=side;parent.sheet=a.sheet;parent.cost=a.cost;
  parent.owner=std::min({a.owner,b.owner,c.owner,d.owner});
  parent.cells.assign(area,missing);
  bool topology=true;
  for(const auto* child:{&a,&b,&c,&d})eachCell(*child,[&](std::size_t id){
    const auto& cell=model.cells[id];
    if(cell.x<parent.x || cell.y<parent.y){topology=false;return;}
    const auto x=std::uint64_t(cell.x)-std::uint64_t(parent.x),y=std::uint64_t(cell.y)-std::uint64_t(parent.y);
    if(x>=side || y>=side || cell.sheet!=parent.sheet || cell.cost!=parent.cost){topology=false;return;}
    const auto offset=static_cast<std::size_t>(y)*side+static_cast<std::size_t>(x);
    if(parent.cells[offset]!=missing){topology=false;return;}parent.cells[offset]=id;
  });
  if(!topology){++stats.rejected_topology;return false;}
  // A shared ID may be an attachment from another sheet inside this rectangle.
  // Four incident unit cells are already inside the complete block. Any extra
  // incidence is an external topological constraint: keep the original cells
  // rather than erasing its vertex/edge during interior coarsening.
  for(std::size_t y=1;y<side;++y)for(std::size_t x=1;x<side;++x){
    const auto id=model.cells[parent.cells[(y-1)*side+x-1]].vertex[3];
    if(incidence[id]!=4){++stats.rejected_topology;return false;}
  }
  for(std::size_t y=0;y<side && topology;++y)for(std::size_t x=0;x<side;++x){
    const auto id=parent.cells[y*side+x];if(id==missing){topology=false;break;}
    const auto& here=model.cells[id];
    if(x+1<side){const auto next=parent.cells[y*side+x+1];if(next==missing){topology=false;break;}
      const auto& right=model.cells[next];
      if(here.vertex[1]!=right.vertex[0] || here.vertex[3]!=right.vertex[2]){topology=false;break;}}
    if(y+1<side){const auto next=parent.cells[(y+1)*side+x];if(next==missing){topology=false;break;}
      const auto& upper=model.cells[next];
      if(here.vertex[2]!=upper.vertex[0] || here.vertex[3]!=upper.vertex[1]){topology=false;break;}}
  }
  if(!topology){++stats.rejected_topology;return false;}
  parent.corner={model.cells[parent.cells[0]].vertex[0],model.cells[parent.cells[side-1]].vertex[1],
      model.cells[parent.cells[(side-1)*side]].vertex[2],model.cells[parent.cells[area-1]].vertex[3]};
  const long double z00=model.vertices[parent.corner[0]][2],z10=model.vertices[parent.corner[1]][2];
  const long double z01=model.vertices[parent.corner[2]][2],z11=model.vertices[parent.corner[3]][2];
  const long double gx=((z10+z11)-(z00+z01))/(2*side),gy=((z01+z11)-(z00+z10))/(2*side);
  const long double z0=(3*z00+z10+z01-z11)/4;
  const auto& origin=model.vertices[parent.corner[0]];const long double resolution=model.config.resolution;
  const long double gx_world=gx/resolution,gy_world=gy/resolution;
  constexpr unsigned ox[4]={0,1,0,1},oy[4]={0,0,1,1};long double error=0;
  for(std::size_t y=0;y<side;++y)for(std::size_t x=0;x<side;++x){
    const auto& cell=model.cells[parent.cells[y*side+x]];
    for(unsigned k=0;k<4;++k){const auto& point=model.vertices[cell.vertex[k]];
      if(!closeXY(point[0],(long double)origin[0]+(x+ox[k])*resolution) ||
         !closeXY(point[1],(long double)origin[1]+(y+oy[k])*resolution)){
        ++stats.rejected_topology;return false;}
      error=std::max(error,std::abs((long double)point[2]-(z0+
          gx_world*((long double)point[0]-origin[0])+gy_world*((long double)point[1]-origin[1]))));
    }
  }
  // Both the original unit-cell surface and the coarsened mesh interpolate
  // authoritative samples within error of this plane. Their difference is at
  // most 2*error everywhere, not just at the four exterior corners.
  if(2*error>(long double)model.config.mesh_height_error){++stats.rejected_height;return false;}
  parent.error_bound=static_cast<double>(2*error);return true;
}
} // namespace

TriangleMesh buildMesh(const SurfaceModel& model){return buildMesh(model,nullptr);}
TriangleMesh buildMesh(const SurfaceModel& model,MeshStats* output_stats){
  const auto began=std::chrono::steady_clock::now();MeshStats stats;
  stats.input_cells=model.cells.size();stats.input_vertices=model.vertices.size();
  if(!std::isfinite(model.config.resolution) || model.config.resolution<=0 ||
     !std::isfinite(model.config.mesh_height_error) || model.config.mesh_height_error<0)
    throw std::invalid_argument("Invalid mesh resolution or height error");
  std::vector<Node> current;current.reserve(model.cells.size());
  std::unordered_map<std::array<Index,4>,std::size_t,QuadHash> unique;
  for(std::size_t i=0;i<model.cells.size();++i){const auto& cell=model.cells[i];
    for(auto id:cell.vertex)if(id>=model.vertices.size() || !finite(model.vertices[id]))
      throw std::invalid_argument("Invalid authoritative mesh vertex in cell "+std::to_string(i));
    const auto& sw=model.vertices[cell.vertex[0]];const auto& se=model.vertices[cell.vertex[1]];
    const auto& nw=model.vertices[cell.vertex[2]];const auto& ne=model.vertices[cell.vertex[3]];
    if(!(crossXY(sw,se,ne)>0 && crossXY(sw,ne,nw)>0))
      throw std::invalid_argument("Folded or degenerate input cell "+std::to_string(i));
    const auto existing=unique.find(cell.vertex);
    if(existing!=unique.end()){
      auto& previous_node=current[existing->second];const auto& previous=model.cells[previous_node.owner];
      if(previous.x!=cell.x || previous.y!=cell.y || previous.cost!=cell.cost)
        throw std::invalid_argument("Conflicting duplicate authoritative cell");
      if((cell.evidence&refine_mask)!=0 && !previous_node.feature){
        previous_node.feature=true;previous_node.mergeable=false;++stats.feature_cells;}
      ++stats.duplicate_cells;continue;
    }
    unique.emplace(cell.vertex,current.size());Node node;node.x=cell.x;node.y=cell.y;node.sheet=cell.sheet;
    node.corner=cell.vertex;node.owner=i;node.cost=cell.cost;
    const bool feature=(cell.evidence&refine_mask)!=0;stats.feature_cells+=feature;
    node.feature=feature;node.mergeable=!feature && regularCell(model,cell);current.push_back(std::move(node));
  }
  stats.unique_cells=current.size();unique.clear();unique.rehash(0);
  std::vector<std::size_t> incidence(model.vertices.size(),0);
  for(const auto& node:current)for(auto id:node.corner)++incidence[id];
  std::vector<Node> leaves;
  while(!current.empty()){
    std::vector<Record> records;records.reserve(current.size());
    std::vector<unsigned char> used(current.size(),0);
    for(std::size_t i=0;i<current.size();++i){Record record;if(parentRecord(current[i],i,record))records.push_back(record);}
    std::sort(records.begin(),records.end(),[](const Record& a,const Record& b){
      if(a.sheet!=b.sheet)return a.sheet<b.sheet;
      if(a.y!=b.y)return a.y<b.y;
      if(a.x!=b.x)return a.x<b.x;
      if(a.quadrant!=b.quadrant)return a.quadrant<b.quadrant;
      return a.node<b.node;
    });
    std::vector<Node> next;
    for(std::size_t start=0;start<records.size();){
      std::size_t end=start+1;while(end<records.size() && records[end].sheet==records[start].sheet &&
          records[end].x==records[start].x && records[end].y==records[start].y)++end;
      std::array<std::size_t,5> bound{};std::size_t pos=start;
      for(unsigned q=0;q<4;++q){bound[q]=pos;while(pos<end && records[pos].quadrant==q)++pos;}bound[4]=end;
      auto match=[&](unsigned quadrant,const auto& predicate){
        std::size_t found=missing;
        for(std::size_t p=bound[quadrant];p<bound[quadrant+1];++p){const auto index=records[p].node;
          if(used[index] || !predicate(current[index]))continue;
          if(found!=missing)return missing;
          found=index;}
        return found;
      };
      for(std::size_t p=bound[0];p<bound[1];++p){const auto ai=records[p].node;const auto& a=current[ai];
        if(used[ai] || !a.mergeable)continue;
        const auto bi=match(1,[&](const Node& b){return b.mergeable && b.cost==a.cost && b.corner[0]==a.corner[1] && b.corner[2]==a.corner[3];});
        const auto ci=match(2,[&](const Node& c){return c.mergeable && c.cost==a.cost && c.corner[0]==a.corner[2] && c.corner[1]==a.corner[3];});
        if(bi==missing || ci==missing)continue;
        const auto& b=current[bi];const auto& c=current[ci];
        const auto di=match(3,[&](const Node& d){return d.mergeable && d.cost==a.cost && d.corner[0]==a.corner[3] &&
            d.corner[1]==b.corner[3] && d.corner[2]==c.corner[3];});
        if(di==missing)continue;
        Node parent;
        if(!combine(model,incidence,a,b,c,current[di],parent,stats))continue;
        used[ai]=used[bi]=used[ci]=used[di]=1;++stats.merged_blocks;next.push_back(std::move(parent));
      }
      start=end;
    }
    for(std::size_t i=0;i<current.size();++i)if(!used[i])leaves.push_back(std::move(current[i]));
    current=std::move(next);
  }
  std::sort(leaves.begin(),leaves.end(),[](const Node& a,const Node& b){return a.owner<b.owner;});
  TriangleMesh mesh;std::unordered_map<Index,Index> vertex_ids;
  auto vertex=[&](Index original){auto found=vertex_ids.find(original);if(found!=vertex_ids.end())return found->second;
    const Index id=mesh.vertices.size();mesh.vertices.push_back(model.vertices[original]);vertex_ids.emplace(original,id);return id;};
  auto triangle=[&](Index a,Index b,Index c,const Node& node){
    if(a==b || b==c || a==c || !(crossXY(model.vertices[a],model.vertices[b],model.vertices[c])>0))
      throw std::runtime_error("Degenerate adaptive triangle");
    mesh.triangles.push_back({vertex(a),vertex(b),vertex(c)});mesh.costs.push_back(node.cost);mesh.owners.push_back(node.owner);
    Point reference{};for(int axis=0;axis<3;++axis)reference[axis]=(model.vertices[a][axis]+model.vertices[b][axis]+model.vertices[c][axis])/3.;
    std::size_t source=node.owner;
    if(node.side>1){const auto n=static_cast<std::size_t>(node.side);const auto x=std::int64_t(std::floor(reference[0]/model.config.resolution))-node.x,y=std::int64_t(std::floor(reference[1]/model.config.resolution))-node.y;
      const auto ix=std::size_t(std::max<std::int64_t>(0,std::min<std::int64_t>(n-1,x))),iy=std::size_t(std::max<std::int64_t>(0,std::min<std::int64_t>(n-1,y)));source=node.cells[iy*n+ix];}
    const auto& ref=model.cells[source];if(ref.reference_valid)reference[2]=(reference[0]*ref.reference_plane[0]+reference[1]*ref.reference_plane[1])+ref.reference_plane[2];
    mesh.reference_xyz.push_back(reference);mesh.reference_cells.push_back(source);
  };
  for(const auto& leaf:leaves){
    ++stats.leaf_blocks;stats.maximum_block_side=std::max(stats.maximum_block_side,leaf.side);
    stats.maximum_height_error_bound=std::max(stats.maximum_height_error_bound,leaf.error_bound);
    if(leaf.side==1){triangle(leaf.corner[0],leaf.corner[1],leaf.corner[3],leaf);triangle(leaf.corner[0],leaf.corner[3],leaf.corner[2],leaf);continue;}
    stats.merged_cells+=leaf.cells.size();const auto n=static_cast<std::size_t>(leaf.side),middle=n/2;
    const auto center=model.cells[leaf.cells[(middle-1)*n+(middle-1)]].vertex[3];std::vector<Index> boundary;boundary.reserve(4*n);
    for(std::size_t x=0;x<n;++x)boundary.push_back(model.cells[leaf.cells[x]].vertex[0]);
    for(std::size_t y=0;y<n;++y)boundary.push_back(model.cells[leaf.cells[y*n+n-1]].vertex[1]);
    for(std::size_t x=n;x>0;--x)boundary.push_back(model.cells[leaf.cells[(n-1)*n+x-1]].vertex[3]);
    for(std::size_t y=n;y>0;--y)boundary.push_back(model.cells[leaf.cells[(y-1)*n]].vertex[2]);
    for(std::size_t i=0;i<boundary.size();++i)triangle(center,boundary[i],boundary[(i+1)%boundary.size()],leaf);
  }
  stats.output_vertices=mesh.vertices.size();stats.output_triangles=mesh.triangles.size();
  stats.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();
  if(output_stats)*output_stats=stats;
  return mesh;
}
} // namespace unified_surface
