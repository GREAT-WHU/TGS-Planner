#include <iostream>
#include "domain_output_precision.hpp"
#include <cmath>
#include <stdexcept>
#include <algorithm>
namespace trajectory_surface { namespace {
constexpr double quantum=0x1p-30; // <1nm; separate from the 0.1m mapping resolution
struct Bounds{double x0,y0,x1,y1;};
int clampToCell(double*x,double*y,void*ud){const auto&b=*static_cast<Bounds*>(ud);
 if(std::abs(*x-b.x0)<=2*quantum)*x=b.x0;else if(std::abs(*x-b.x1)<=2*quantum)*x=b.x1;
 if(std::abs(*y-b.y0)<=2*quantum)*y=b.y0;else if(std::abs(*y-b.y1)<=2*quantum)*y=b.y1;return 1;}
tgs::Geometry anchorCellBoundary(const tgs::Geometry& g,Bounds bounds,bool node_self=false){
 auto ctx=GEOS_init_r();auto reader=GEOSWKBReader_create_r(ctx);const auto bytes=g.wkb();
 auto geom=GEOSWKBReader_read_r(ctx,reader,reinterpret_cast<const unsigned char*>(bytes.data()),bytes.size());
 auto mapped=geom?(node_self?GEOSSnap_r(ctx,geom,geom,quantum):GEOSGeom_transformXY_r(ctx,geom,clampToCell,&bounds)):nullptr;
 auto writer=GEOSWKBWriter_create_r(ctx);std::size_t n=0;
 auto buffer=mapped?GEOSWKBWriter_write_r(ctx,writer,mapped,&n):nullptr;
 std::string output;if(buffer)output.assign(reinterpret_cast<char*>(buffer),n);
 if(buffer)GEOSFree_r(ctx,buffer);if(mapped)GEOSGeom_destroy_r(ctx,mapped);if(geom)GEOSGeom_destroy_r(ctx,geom);
 GEOSWKBWriter_destroy_r(ctx,writer);GEOSWKBReader_destroy_r(ctx,reader);GEOS_finish_r(ctx);
 if(output.empty())throw std::runtime_error("Cannot normalize finite-domain cell boundary");return tgs::Geometry::wkb(output);
}
void accumulateUpper(double&total,double term){if(term>0)total=std::nextafter(total+std::nextafter(term,INFINITY),INFINITY);}
}
tgs::Geometry normalizeOutputDomain(const tgs::Geometry& input,double x0,double y0,double x1,double y1,DomainPrecisionStats&stats){
 const auto original=(input.type()==GEOS_POLYGON||input.type()==GEOS_MULTIPOLYGON)?input:tgs::Geometry::unite(input.parts(GEOS_POLYGON));
 if(original.empty())return original; // zero-area contact lines are not support faces
 ++stats.domains;const double perimeter=original.boundary().length();
 // Precision repair and a local simplification at the same explicit quantum
 // remove numerical needles, not holes at robot/sensor scales.
 auto anchored=anchorCellBoundary(original.precision(quantum).simplify(quantum),{x0,y0,x1,y1});
 // Boundary anchoring can collapse a sub-nm ring into a self-touching ring.
 // MakeValid nodes that representation; the unchanged area-displacement
 // certificate below must still pass against the original finite polygon.
 if(!anchored.valid()){
  anchored=anchored.makeValid();
  std::cerr<<"DOMAIN_VALIDITY_RECOVERY anchored "<<x0<<' '<<y0<<'\n';
 }
 auto normalized=anchored.intersection(tgs::Geometry::box(x0,y0,x1,y1));
 // Clipping a diagonal precision-grid edge to a source-cell boundary may
 // leave another component's vertex a fraction of one quantum off that edge.
 // Node these within the SAME declared representation quantum before local
 // triangulation. This is not a physical gap-fill or an audit tolerance change.
 normalized=anchorCellBoundary(normalized,{x0,y0,x1,y1},true);
 if(!normalized.valid()){
  normalized=normalized.makeValid();
  std::cerr<<"DOMAIN_VALIDITY_RECOVERY self_node "<<x0<<' '<<y0<<'\n';
 }

 normalized=tgs::Geometry::wkb(normalized.wkb()); // compare binary XY, not mixed GEOS precision models
 const double change=original.difference(normalized).area()+normalized.difference(original).area();
 const double bound=std::nextafter(4*quantum*perimeter+16*quantum*quantum,INFINITY);
 if(!std::isfinite(change)||change>bound)throw std::runtime_error("Finite output domain exceeds its representation-area certificate");
 accumulateUpper(stats.symmetric_difference_area_m2,change);accumulateUpper(stats.area_error_bound_m2,bound);
 if(normalized.empty()){++stats.collapsed_domains;return normalized;}
 const double distance=original.hausdorffDistance(normalized);stats.maximum_hausdorff_m=std::max(stats.maximum_hausdorff_m,distance);
 stats.thin_extensions_removed+=distance>4*quantum;
 return normalized;
}
}
