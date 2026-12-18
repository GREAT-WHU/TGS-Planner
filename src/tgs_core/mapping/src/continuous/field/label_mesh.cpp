#include "mesh.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace unified_surface {namespace {
using U=std::uint64_t;
struct Edge {U a,b;bool operator==(const Edge& other)const{return a==other.a&&b==other.b;}};
struct EdgeHash {size_t operator()(Edge x)const{return std::hash<U>()(x.a)^(std::hash<U>()(x.b)+0x9e3779b97f4a7c15ULL+(x.a<<6)+(x.a>>2));}};
struct Line {U cell;unsigned axis,fixed;bool operator==(const Line& o)const{return cell==o.cell&&axis==o.axis&&fixed==o.fixed;}};
struct LineHash {size_t operator()(Line x)const{return std::hash<U>()(x.cell)^((size_t(x.fixed)<<2)+x.axis+0x9e3779b9);}};
struct Key {U a,b;unsigned kind,x,y;bool operator==(const Key& o)const{return a==o.a&&b==o.b&&kind==o.kind&&x==o.x&&y==o.y;}};
struct KeyHash {size_t operator()(const Key& k)const{size_t h=std::hash<U>()(k.a);for(U x:{k.b,U(k.kind),U(k.x),U(k.y)})h^=std::hash<U>()(x)+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);return h;}};
struct Rect {U cell;unsigned x0,y0,x1,y1;std::uint8_t cost;};
Edge edge(U a,U b){return {std::min(a,b),std::max(a,b)};}
Point interpolate(const Point& a,const Point& b,double t){Point p{};for(int k=0;k<3;++k)p[k]=a[k]+t*(b[k]-a[k]);return p;}
long double orientation(const Point& a,const Point& b,const Point& c){return ((long double)b[0]-a[0])*((long double)c[1]-a[1])-((long double)b[1]-a[1])*((long double)c[0]-a[0]);}
} // namespace

TriangleMesh buildLabelledMesh(const SurfaceModel& model,MeshStats* stats){
  if(model.label_leaves.empty() && model.config.allow_flat_quad_merge && model.domains.empty())
    return buildMesh(model,stats);
  unsigned depth=0;
  for(const auto& leaf:model.label_leaves){
    if(leaf.cell>=model.cells.size()||leaf.depth>12||leaf.cost!=0&&leaf.cost!=255)throw std::invalid_argument("Invalid label leaf");
    depth=std::max(depth,unsigned(leaf.depth));
  }
  const unsigned scale=1u<<depth,denominator=2*scale;
  std::vector<std::vector<const CellLabelLeaf*>> by_cell(model.cells.size());
  for(const auto& leaf:model.label_leaves)by_cell[leaf.cell].push_back(&leaf);
  std::vector<Rect> rectangles;rectangles.reserve(model.cells.size()+model.label_leaves.size());
  for(U id=0;id<model.cells.size();++id){
    const auto& leaves=by_cell[id];
    if(leaves.empty()){rectangles.push_back({id,0,0,scale,scale,model.cells[id].cost});continue;}
    // Prefix-free full cover is checked with small numeric row intervals;
    // this controls geometric precision, not input or map capacity.
    std::vector<std::pair<U,U>> coverage;
    for(const auto* leaf:leaves){
      const unsigned n=1u<<leaf->depth,side=scale/n;
      if(leaf->ix>=n||leaf->iy>=n)throw std::invalid_argument("Out-of-range label leaf");
      const unsigned x=unsigned(leaf->ix)*side,y=unsigned(leaf->iy)*side;
      rectangles.push_back({id,x,y,x+side,y+side,leaf->cost});
      U morton=0;
      for(unsigned bit=leaf->depth;bit-->0;)
        morton=(morton<<2)|((U(leaf->iy>>bit)&1)<<1)|(U(leaf->ix>>bit)&1);
      const unsigned shift=2*(depth-leaf->depth);
      const U first=morton<<shift;
      coverage.push_back({first,first+(U(1)<<shift)});
    }
    // Every dyadic square is one contiguous Morton interval. This proves the
    // same prefix-free full cover without expanding coarse leaves to every
    // row at the deepest precision requested elsewhere in the map.
    std::sort(coverage.begin(),coverage.end());U end=0;
    for(const auto& part:coverage){if(part.first!=end||part.second<=part.first)throw std::runtime_error("Label leaves overlap or leave a gap");end=part.second;}
    if(end!=(U(1)<<(2*depth)))throw std::runtime_error("Incomplete label leaf cover");
  }
  std::unordered_map<Edge,std::vector<unsigned>,EdgeHash> edge_samples;
  std::unordered_map<Line,std::vector<unsigned>,LineHash> local_samples;
  auto boundary=[&](U id,unsigned x,unsigned y,Edge& out,unsigned& t){
    const auto& c=model.cells[id];U a=0,b=0;unsigned position=0;
    if(y==0){a=c.vertex[0];b=c.vertex[1];position=x;}
    else if(x==scale){a=c.vertex[1];b=c.vertex[3];position=y;}
    else if(y==scale){a=c.vertex[2];b=c.vertex[3];position=x;}
    else if(x==0){a=c.vertex[0];b=c.vertex[2];position=y;}
    else return false;
    out=edge(a,b);t=a<=b?position:scale-position;return true;
  };
  for(const auto& rect:rectangles)for(unsigned x:{rect.x0,rect.x1})for(unsigned y:{rect.y0,rect.y1}){
    if(y!=0&&y!=scale)local_samples[{rect.cell,0,y}].push_back(x);
    if(x!=0&&x!=scale)local_samples[{rect.cell,1,x}].push_back(y);
    // At a cell corner, contribute to BOTH incident edges. The boundary()
    // selector above deliberately returns only one edge for emitted vertices.
    const auto& c=model.cells[rect.cell];
    auto add=[&](U a,U b,unsigned t){if(t!=0&&t!=scale)edge_samples[edge(a,b)].push_back(a<=b?t:scale-t);};
    if(y==0)add(c.vertex[0],c.vertex[1],x);
    if(y==scale)add(c.vertex[2],c.vertex[3],x);
    if(x==0)add(c.vertex[0],c.vertex[2],y);
    if(x==scale)add(c.vertex[1],c.vertex[3],y);
  }
  auto compact=[](auto& values){for(auto& pair:values){auto& v=pair.second;std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());}};
  compact(edge_samples);compact(local_samples);
  TriangleMesh mesh;
  std::unordered_map<Key,U,KeyHash> vertex_ids;
  auto get_vertex=[&](U id,unsigned x2,unsigned y2){
    const auto& c=model.cells[id];Key key{};Point p{};
    if((x2==0||x2==denominator)&&(y2==0||y2==denominator)){
      const unsigned corner=(x2==denominator?1:0)+(y2==denominator?2:0);
      key={c.vertex[corner],0,0,0,0};p=model.vertices[c.vertex[corner]];
    }else if(x2==0||x2==denominator||y2==0||y2==denominator){
      U a,b;unsigned t;
      if(y2==0){a=c.vertex[0];b=c.vertex[1];t=x2;}
      else if(x2==denominator){a=c.vertex[1];b=c.vertex[3];t=y2;}
      else if(y2==denominator){a=c.vertex[2];b=c.vertex[3];t=x2;}
      else{a=c.vertex[0];b=c.vertex[2];t=y2;}
      if(a>b){std::swap(a,b);t=denominator-t;}
      key={a,b,1,t,0};p=interpolate(model.vertices[a],model.vertices[b],double(t)/denominator);
    }else{
      key={id,0,2,x2,y2};const double u=double(x2)/denominator,v=double(y2)/denominator;
      const auto& sw=model.vertices[c.vertex[0]];const auto& se=model.vertices[c.vertex[1]];
      const auto& nw=model.vertices[c.vertex[2]];const auto& ne=model.vertices[c.vertex[3]];
      p={{sw[0]+u*(se[0]-sw[0]),sw[1]+v*(nw[1]-sw[1]),0}};
      // Match the ORIGINAL SW-SE-NE / SW-NE-NW piecewise-linear cell.
      p[2]=v<=u?(1-u)*sw[2]+(u-v)*se[2]+v*ne[2]:(1-v)*sw[2]+u*ne[2]+(v-u)*nw[2];
    }
    const auto found=vertex_ids.find(key);if(found!=vertex_ids.end())return found->second;
    const U index=mesh.vertices.size();mesh.vertices.push_back(p);vertex_ids.emplace(key,index);return index;
  };
  auto line_values=[&](U id,unsigned axis,unsigned fixed){
    std::vector<unsigned> out;
    const auto& c=model.cells[id];U a,b;
    if((axis==0&&(fixed==0||fixed==scale))||(axis==1&&(fixed==0||fixed==scale))){
      if(axis==0){a=c.vertex[fixed==0?0:2];b=c.vertex[fixed==0?1:3];}
      else{a=c.vertex[fixed==0?0:1];b=c.vertex[fixed==0?2:3];}
      const auto found=edge_samples.find(edge(a,b));
      if(found!=edge_samples.end())for(unsigned value:found->second)out.push_back(a<=b?value:scale-value);
    }else{const auto found=local_samples.find({id,axis,fixed});if(found!=local_samples.end())out=found->second;}
    std::sort(out.begin(),out.end());return out;
  };
  auto triangle=[&](U a,U b,U c,const Rect& rect){
    if(a==b||a==c||b==c||orientation(mesh.vertices[a],mesh.vertices[b],mesh.vertices[c])<=0)
      throw std::runtime_error("Degenerate or inverted label-boundary triangle");
    mesh.triangles.push_back({a,b,c});mesh.costs.push_back(rect.cost);mesh.owners.push_back(rect.cell);
    Point p{};for(int k=0;k<3;++k)p[k]=(mesh.vertices[a][k]+mesh.vertices[b][k]+mesh.vertices[c][k])/3;
    const auto& plane=model.cells[rect.cell].reference_plane;p[2]=p[0]*plane[0]+p[1]*plane[1]+plane[2];
    mesh.reference_xyz.push_back(p);mesh.reference_cells.push_back(rect.cell);
  };
  for(const auto& rect:rectangles){
    std::vector<std::pair<unsigned,unsigned>> ring;
    auto side=[&](unsigned axis,unsigned fixed,unsigned low,unsigned high,bool reverse){
      auto values=line_values(rect.cell,axis,fixed);
      values.push_back(low);values.push_back(high);std::sort(values.begin(),values.end());values.erase(std::unique(values.begin(),values.end()),values.end());
      if(reverse)std::reverse(values.begin(),values.end());
      for(unsigned value:values){
        if((!reverse&&(value<low||value>=high))||(reverse&&(value<=low||value>high)))continue;
        ring.push_back(axis==0?std::make_pair(value,fixed):std::make_pair(fixed,value));
      }
    };
    side(0,rect.y0,rect.x0,rect.x1,false);side(1,rect.x1,rect.y0,rect.y1,false);
    side(0,rect.y1,rect.x0,rect.x1,true);side(1,rect.x0,rect.y0,rect.y1,true);
    std::vector<U> ids;ids.reserve(ring.size());for(auto p:ring)ids.push_back(get_vertex(rect.cell,2*p.first,2*p.second));
    if(ids.size()==4){triangle(ids[0],ids[1],ids[2],rect);triangle(ids[0],ids[2],ids[3],rect);}
    else{
      const U centre=get_vertex(rect.cell,rect.x0+rect.x1,rect.y0+rect.y1);
      for(size_t i=0;i<ids.size();++i)triangle(centre,ids[i],ids[(i+1)%ids.size()],rect);
    }
  }
  if(stats){stats->input_cells=model.cells.size();stats->input_vertices=model.vertices.size();stats->output_vertices=mesh.vertices.size();stats->output_triangles=mesh.triangles.size();stats->leaf_blocks=rectangles.size();stats->maximum_block_side=1;}
  return mesh;
}
} // namespace unified_surface
