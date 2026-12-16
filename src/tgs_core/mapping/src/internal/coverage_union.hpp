#pragma once
#include <geos_c.h>
#include <string>
#include <vector>
#include <array>
#include <unordered_map>
#include <cmath>
#include <algorithm>
#include <limits>
#include <boost/geometry/geometries/point.hpp>
#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/strategies/strategies.hpp>
#include <boost/geometry/index/rtree.hpp>

namespace tgs_coverage_candidate {
struct Audit {
  bool coverage_valid=false;
  bool generator_contract_assumed=false;
  bool boundary_set_verified=false;
  double expected_area=0;
  double built_area=0;
  bool built_valid=false;
  bool fast_path=false;
  bool fallback=false;
  std::string fallback_reason;
};

// Specialized path for the unique XY vertices and finite faces returned by ONE
// Delaunay triangulation, not an arbitrary soup of overlapping source charts.
// Internal edges cancel by their original vertex identities. Only the remaining
// boundary is polygonized; each finite face is labelled by original support.
inline GEOSGeometry* uniteDelaunay(GEOSContextHandle_t h,
    const std::vector<std::array<double,3>>& points,
    const std::vector<std::array<size_t,3>>& faces,Audit* audit=nullptr) {
  struct Edge {size_t a,b;bool operator==(const Edge& o)const{return a==o.a&&b==o.b;}};
  struct Hash {size_t operator()(const Edge& e)const{return std::hash<size_t>()(e.a)^(std::hash<size_t>()(e.b)+0x9e3779b97f4a7c15ULL+(e.a<<6)+(e.a>>2));}};
  struct Count {size_t from,to;unsigned count;};
  std::unordered_map<Edge,Count,Hash> edges;edges.reserve(faces.size()*2);
  Audit local;bool valid=true;long double expected_area=0;
  local.generator_contract_assumed=true;
  for(auto face:faces) {
    if(face[0]>=points.size()||face[1]>=points.size()||face[2]>=points.size()){valid=false;break;}
    const auto& a=points[face[0]];const auto& b=points[face[1]];const auto& c=points[face[2]];
    const int orientation=GEOSOrientationIndex_r(h,a[0],a[1],b[0],b[1],c[0],c[1]);
    if(orientation==0 || orientation==2){valid=false;local.fallback_reason="zero_area_or_orientation_failure";break;}
    const auto twice_area=std::abs(((long double)b[0]-a[0])*((long double)c[1]-a[1])-((long double)b[1]-a[1])*((long double)c[0]-a[0]));
    expected_area+=twice_area*.5L;
    if(orientation<0)std::swap(face[1],face[2]);
    for(int k=0;k<3;++k) {
      const size_t from=face[k],to=face[(k+1)%3];const Edge key{std::min(from,to),std::max(from,to)};
      auto entry=edges.emplace(key,Count{from,to,1});
      if(!entry.second) {
        auto& previous=entry.first->second;
        if(previous.count!=1 || previous.from!=to || previous.to!=from){valid=false;local.fallback_reason="nonmanifold_or_inconsistent_directed_edge";break;}
        previous.count=2;
      }
    }
    if(!valid)break;
  }
  GEOSGeometry* result=nullptr;
  if(valid && !faces.empty()) {
    std::vector<GEOSGeometry*> boundary;std::unordered_map<size_t,long long> balance;
    for(const auto& entry:edges)if(entry.second.count==1) {
      const auto& edge=entry.second;auto* sequence=GEOSCoordSeq_create_r(h,2,2);
      GEOSCoordSeq_setXY_r(h,sequence,0,points[edge.from][0],points[edge.from][1]);
      GEOSCoordSeq_setXY_r(h,sequence,1,points[edge.to][0],points[edge.to][1]);
      boundary.push_back(GEOSGeom_createLineString_r(h,sequence));++balance[edge.from];--balance[edge.to];
    }
    for(const auto& entry:balance)if(entry.second!=0){valid=false;local.fallback_reason="boundary_graph_not_balanced";}
    if(valid && !boundary.empty()) {
      auto* raw_graph=GEOSGeom_createCollection_r(h,GEOS_MULTILINESTRING,boundary.data(),boundary.size());
      // Qhull's finite precision may leave almost-collinear boundary contacts
      // requiring noding. Node only the surviving boundary segments, rather
      // than overlaying every complete triangle polygon again.
      auto* graph=GEOSUnaryUnion_r(h,raw_graph);
      const bool graph_set_kept=graph && GEOSEquals_r(h,graph,raw_graph)==1;
      GEOSGeom_destroy_r(h,raw_graph);
      if(graph_set_kept) {
        // BuildArea infers nesting and can fill real unsupported cells at
        // touching rings. Polygonize instead, then label each finite face by
        // its exact membership in the ORIGINAL triangles, never by hole size.
        namespace bg=boost::geometry;namespace bgi=boost::geometry::index;
        using XY=bg::model::point<double,2,bg::cs::cartesian>;
        using Box=bg::model::box<XY>;using Entry=std::pair<Box,size_t>;
        std::vector<Entry> entries;entries.reserve(faces.size());
        for(size_t i=0;i<faces.size();++i){const auto& f=faces[i];const auto& a=points[f[0]];const auto& b=points[f[1]];const auto& c=points[f[2]];
          entries.push_back({Box(XY(std::min({a[0],b[0],c[0]}),std::min({a[1],b[1],c[1]})),XY(std::max({a[0],b[0],c[0]}),std::max({a[1],b[1],c[1]}))),i});}
        bgi::rtree<Entry,bgi::quadratic<16>> index(entries.begin(),entries.end());
        const GEOSGeometry* linework=graph;auto* cells=GEOSPolygonize_r(h,&linework,1);
        std::vector<GEOSGeometry*> accepted;
        if(cells)for(int i=0;i<GEOSGetNumGeometries_r(h,cells);++i) {
          const auto* cell=GEOSGetGeometryN_r(h,cells,i);auto* representative=GEOSPointOnSurface_r(h,cell);
          if(!representative)continue;const auto* coordinates=GEOSGeom_getCoordSeq_r(h,representative);double x=0,y=0;GEOSCoordSeq_getXY_r(h,coordinates,0,&x,&y);GEOSGeom_destroy_r(h,representative);
          std::vector<Entry> near;index.query(bgi::intersects(Box(XY(x,y),XY(x,y))),std::back_inserter(near));bool supported=false;
          for(const auto& entry:near){const auto& f=faces[entry.second];int signs[3];for(int k=0;k<3;++k){const auto& a=points[f[k]];const auto& b=points[f[(k+1)%3]];signs[k]=GEOSOrientationIndex_r(h,a[0],a[1],b[0],b[1],x,y);}
            if((signs[0]>=0&&signs[0]<=1&&signs[1]>=0&&signs[1]<=1&&signs[2]>=0&&signs[2]<=1)||(signs[0]<=0&&signs[0]>=-1&&signs[1]<=0&&signs[1]>=-1&&signs[2]<=0&&signs[2]>=-1)){supported=true;break;}}
          if(supported)accepted.push_back(GEOSGeom_clone_r(h,cell));
        }
        if(cells)GEOSGeom_destroy_r(h,cells);
        auto* collection=GEOSGeom_createCollection_r(h,GEOS_GEOMETRYCOLLECTION,accepted.data(),accepted.size());
        result=GEOSUnaryUnion_r(h,collection);GEOSGeom_destroy_r(h,collection);
      }
      double area=0;
      local.expected_area=static_cast<double>(expected_area);
      local.built_valid=result && GEOSisValid_r(h,result)==1;
      if(result)GEOSArea_r(h,result,&area);local.built_area=area;
      if(!result || !local.built_valid ||
          std::abs((long double)area-expected_area)>std::max(1e-10L,expected_area*1e-10L)) {
        if(result)GEOSGeom_destroy_r(h,result);result=nullptr;local.fallback_reason="boundary_build_validity_or_area_failed";
      } else {
        // A near-collapsed component may have negligible area but a long
        // boundary. Require equality of the COMPLETE boundary point set,
        // rather than accepting equal areas or a small average displacement.
        auto* actual_boundary=GEOSBoundary_r(h,result);
        local.boundary_set_verified=actual_boundary && GEOSEquals_r(h,actual_boundary,graph)==1;
        if(actual_boundary)GEOSGeom_destroy_r(h,actual_boundary);
        if(!local.boundary_set_verified){GEOSGeom_destroy_r(h,result);result=nullptr;local.fallback_reason="complete_boundary_set_changed";}
      }
      if(graph)GEOSGeom_destroy_r(h,graph);
    }else for(auto* p:boundary)GEOSGeom_destroy_r(h,p);
  }
  if(result){local.fast_path=true;}
  else {
    local.fallback=true;if(local.fallback_reason.empty())local.fallback_reason="Delaunay_edge_contract_or_boundary_build_failed";
    std::vector<GEOSGeometry*> triangles;
    for(const auto& face:faces) {
      auto* sequence=GEOSCoordSeq_create_r(h,4,2);
      for(int k=0;k<4;++k)GEOSCoordSeq_setXY_r(h,sequence,k,points.at(face[k%3])[0],points.at(face[k%3])[1]);
      triangles.push_back(GEOSGeom_createPolygon_r(h,GEOSGeom_createLinearRing_r(h,sequence),nullptr,0));
    }
    auto* collection=GEOSGeom_createCollection_r(h,GEOS_GEOMETRYCOLLECTION,triangles.data(),triangles.size());
    result=GEOSUnaryUnion_r(h,collection);GEOSGeom_destroy_r(h,collection);
  }
  if(audit)*audit=local;return result;
}

// The caller owns h and the returned geometry. Inputs are immutable and can
// contain all triangles from one planar Delaunay support component. Validation
// checks a properly edge-matched, non-overlapping coverage before taking the
// coverage union. It never limits triangle count, extent, point count or holes.
inline GEOSGeometry* unite(GEOSContextHandle_t h,
                          const std::vector<const GEOSGeometry*>& input,
                          Audit* audit=nullptr) {
  Audit local;
  std::vector<GEOSGeometry*> copies;
  copies.reserve(input.size());
  for(const auto* triangle:input) {
    auto* copy=GEOSGeom_clone_r(h,triangle);
    if(!copy) {
      for(auto* p:copies)GEOSGeom_destroy_r(h,p);
      return nullptr;
    }
    copies.push_back(copy);
  }
  auto* collection=GEOSGeom_createCollection_r(h,GEOS_GEOMETRYCOLLECTION,
                                               copies.data(),copies.size());
  if(!collection) {
    for(auto* p:copies)GEOSGeom_destroy_r(h,p);
    return nullptr;
  }
  GEOSGeometry* invalid_edges=nullptr;
  const int validity=GEOSCoverageIsValid_r(h,collection,0.,&invalid_edges);
  if(invalid_edges)GEOSGeom_destroy_r(h,invalid_edges);
  local.coverage_valid=validity==1;
  GEOSGeometry* result=nullptr;
  if(local.coverage_valid) {
    result=GEOSCoverageUnion_r(h,collection);
    if(result && GEOSisValid_r(h,result)==1) local.fast_path=true;
    else {
      if(result)GEOSGeom_destroy_r(h,result);
      result=nullptr;
      local.fallback_reason="coverage_union_failed_or_invalid_output";
    }
  }else local.fallback_reason=validity==0?"input_is_not_an_edge_matched_coverage":"coverage_validation_failed";
  if(!result) {
    local.fallback=true;
    // Original operation, original floating precision, all original operands.
    // A failure here is returned to the original caller; no region is skipped.
    result=GEOSUnaryUnion_r(h,collection);
  }
  GEOSGeom_destroy_r(h,collection);
  if(audit)*audit=local;
  return result;
}
}
