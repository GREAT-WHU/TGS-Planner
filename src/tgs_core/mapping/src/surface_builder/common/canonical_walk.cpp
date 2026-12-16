#include "trajectory_surface.hpp"
#include "domain_output_precision.hpp"
#include "conforming_domain_triangles.hpp"
#include "tgs/core.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <tuple>

namespace trajectory_surface {
Json::Value canonicalizeRemainingInference(unified_surface::SurfaceModel&model,
 const std::vector<unified_surface::Point>&path,std::vector<std::size_t>&final_curve_owners){
 using namespace unified_surface;using U=std::size_t;using I=std::int64_t;
 const auto began=std::chrono::steady_clock::now();constexpr U absent=std::numeric_limits<U>::max();
 const U n=model.cells.size();const double r=model.config.resolution;
 std::vector<unsigned char> final_curve(n,0);
 std::vector<SurfaceCell> original_curve_cells;original_curve_cells.reserve(final_curve_owners.size());
 for(auto owner:final_curve_owners){
  if(owner>=n||final_curve[owner])throw std::logic_error("Invalid or duplicate final curve owner");
  final_curve[owner]=1;original_curve_cells.push_back(model.cells[owner]);
 }

 if(path.size()<2||!(r>0)||!model.vertices.empty()||!model.links.empty()||!model.label_leaves.empty())throw std::logic_error("Canonical executed field must precede labels and topology");
 if(model.cell_field_anchor_sources.size()!=n||model.cell_origins.size()!=n||model.cell_measured_scores.size()!=n||model.cell_field_sources.size()!=model.cell_field_source_planes.size())throw std::logic_error("Incomplete canonical field input");
 std::vector<double>arc(path.size(),0),length(path.size()-1);
 for(U i=0;i<length.size();++i){length[i]=std::hypot(path[i+1][0]-path[i][0],path[i+1][1]-path[i][1]);arc[i+1]=arc[i]+length[i];}
 std::vector<std::vector<U>>source_rows(n),members(n);
 for(U i=0;i<model.cell_field_sources.size();++i){const auto owner=model.cell_field_sources[i][0];if(owner<0||U(owner)>=n)throw std::logic_error("Invalid canonical source owner");source_rows[owner].push_back(i);}
 std::map<std::array<I,2>,std::vector<U>>columns;
 for(U i=0;i<n;++i){if(final_curve[i]||model.cell_field_anchor_sources[i][0]>=0||source_rows[i].empty())continue;
  bool unsupported=true;for(auto row:source_rows[i])unsupported=unsupported&&model.cell_field_sources[row][1]==2;
  if(unsupported)columns[{model.cells[i].x,model.cells[i].y}].push_back(i);
 }
 auto patchForBinding=[&](U binding)->U{return U(model.walk_binding_sources.at(binding)[0]);};
 auto centreArc=[&](U owner){std::vector<double>values;
  for(auto row:source_rows[owner]){const U patch=patchForBinding(model.cell_field_sources[row][2]);const auto&o=model.recorded_patch_origins.at(patch);if(!o[2])continue;
   const U iv=o[1];if(iv>=arc.size())throw std::logic_error("Invalid original walk interval");values.push_back(patch==iv?arc[iv]:.5*(arc[iv]+arc[std::min(iv+1,arc.size()-1)]));}
  if(values.empty())return std::numeric_limits<double>::infinity();std::sort(values.begin(),values.end());const U mid=values.size()/2;return values.size()%2?values[mid]:.5*(values[mid-1]+values[mid]);
 };
 std::vector<U>parent(n),selected(n,absent);std::iota(parent.begin(),parent.end(),0);
 const double max_arc_span=2*model.config.robot_half_width+std::sqrt(2.)*r;
 U groups=0,canonical_planes=0;
 for(const auto&entry:columns){std::vector<std::pair<double,U>>ordered;
  for(auto owner:entry.second){const double s=centreArc(owner);if(std::isfinite(s))ordered.push_back({s,owner});}
  std::sort(ordered.begin(),ordered.end());
  for(U first=0;first<ordered.size();){U end=first+1;while(end<ordered.size()&&ordered[end].first-ordered[first].first<=max_arc_span)++end;
   std::set<U>candidates;for(U k=first;k<end;++k)for(auto row:source_rows[ordered[k].second]){
    const U binding=model.cell_field_sources[row][2],patch=patchForBinding(binding);const auto&o=model.recorded_patch_origins.at(patch);const U iv=o[1];
    // A sub-cell translation does not independently identify grade. Its XY
    // remains, but it cannot supply the carrying strip slope.
    if(o[2]&&patch>=path.size()&&iv<length.size()&&length[iv]>=r)candidates.insert(binding);
   }
   const double x=(entry.first[0]+.5)*r,y=(entry.first[1]+.5)*r;
   auto score=[&](U binding){const U iv=model.recorded_patch_origins[patchForBinding(binding)][1];const auto&a=path[iv];const auto&b=path[iv+1];
    const double dx=b[0]-a[0],dy=b[1]-a[1],den=dx*dx+dy*dy,t=std::max(0.,std::min(1.,((x-a[0])*dx+(y-a[1])*dy)/std::max(den,1e-20)));
    const double distance=std::hypot(x-a[0]-t*dx,y-a[1]-t*dy);const auto&p=model.walk_binding_planes.at(binding);
    const double grade=(b[2]-a[2])/length[iv],derivative=(p[0]*dx+p[1]*dy)/length[iv];return std::make_tuple(distance,std::abs(derivative-grade),binding);
   };
   U chosen=absent;for(auto candidate:candidates)if(chosen==absent||score(candidate)<score(chosen))chosen=candidate;
   if(chosen!=absent&&std::get<0>(score(chosen))<=model.config.robot_half_width+std::sqrt(2.)*r){U representative=ordered[first].second;
    for(U k=first;k<end;++k)representative=std::min(representative,ordered[k].second);
    selected[representative]=chosen;for(U k=first;k<end;++k)parent[ordered[k].second]=representative;++groups;++canonical_planes;
   }
   first=end;
  }
 }
 std::vector<U>kept,remap(n,absent);kept.reserve(n);
 for(U i=0;i<n;++i){members[parent[i]].push_back(i);if(parent[i]==i){remap[i]=kept.size();kept.push_back(i);}}
 for(U i=0;i<n;++i)remap[i]=remap[parent[i]];
 std::vector<SurfaceCell>cells;cells.reserve(kept.size());
 std::vector<std::array<I,4>>origins;std::vector<std::array<I,5>>anchors;std::vector<std::array<double,3>>scores;
 origins.reserve(kept.size());anchors.reserve(kept.size());scores.reserve(kept.size());
 for(auto old:kept){auto cell=model.cells[old];auto origin=model.cell_origins[old];auto anchor=model.cell_field_anchor_sources[old];const auto binding=selected[old];
  if(binding!=absent){const U iv=model.recorded_patch_origins[patchForBinding(binding)][1];cell.reference_plane=model.walk_binding_planes[binding];cell.reference_valid=true;
   origin={{-1,I(binding),-1,I(iv)}};anchor={{-1,-1,-1,-1,I(iv)}};cell.evidence|=TrajectorySupport|BoundedCompletion;
   for(auto member:members[old]){if(model.cell_field_anchor_sources[member][0]>=0)throw std::logic_error("Independent measured carrier entered inference fusion");cell.evidence|=model.cells[member].evidence;}
   for(int k=0;k<4;++k)cell.z[k]=(cell.reference_plane[0]*(cell.x+(k&1))*r+cell.reference_plane[1]*(cell.y+(k>>1))*r)+cell.reference_plane[2];
  }
  cells.push_back(cell);origins.push_back(origin);anchors.push_back(anchor);scores.push_back(model.cell_measured_scores[old]);
 }
 std::vector<std::array<I,6>>sources;std::vector<Point>source_planes;
 std::vector<std::array<I,3>>xy_sources;
 for(auto row:model.cell_unmeasured_walk_XY_sources){row[0]=remap.at(row[0]);xy_sources.push_back(row);}
 for(U i=0;i<model.cell_field_sources.size();++i){auto row=model.cell_field_sources[i];const U old=row[0],representative=parent[old],owner=remap[old];
  if(selected[representative]!=absent){if(row[1]!=2)throw std::logic_error("Canonical field discarded a measured source");xy_sources.push_back({I(owner),row[2],I(patchForBinding(row[2]))});}
  else{row[0]=owner;sources.push_back(row);source_planes.push_back(model.cell_field_source_planes[i]);}
 }
 for(auto old:kept)if(selected[old]!=absent){const U binding=selected[old],iv=model.recorded_patch_origins[patchForBinding(binding)][1];sources.push_back({I(remap[old]),2,I(binding),-1,-1,I(iv)});source_planes.push_back(model.walk_binding_planes[binding]);}
 std::vector<const SurfaceDomain*>original_domains(n,nullptr);for(const auto&domain:model.domains){if(domain.owner>=n||original_domains[domain.owner])throw std::logic_error("Invalid original finite domain");original_domains[domain.owner]=&domain;}
 std::vector<SurfaceDomain>domains;DomainPrecisionStats precision;U domain_unions=0,internal_diagonal_flips=0;
 for(U owner=0;owner<kept.size();++owner){const U old=kept[owner];const auto&bundle=members[old];bool full=false;for(auto member:bundle)full=full||!original_domains[member];
  if(full){cells[owner].support_area=r*r;continue;}
  if(bundle.size()==1){auto domain=*original_domains[old];domain.owner=owner;domains.push_back(std::move(domain));continue;}
  ++domain_unions;std::vector<tgs::Geometry>parts;
  for(auto member:bundle)for(const auto&t:original_domains[member]->triangles){std::vector<Point>ring;for(const auto&p:t)ring.push_back({p[0],p[1],0});parts.push_back(tgs::Geometry::polygon(ring));}
  auto geometry=tgs::Geometry::unite(parts);const auto&cell=cells[owner];geometry=normalizeOutputDomain(geometry,cell.x*r,cell.y*r,(cell.x+1)*r,(cell.y+1)*r,precision);
  if(geometry.empty())throw std::runtime_error("Finite executed-domain union became empty");cells[owner].support_area=geometry.area();
  if(geometry.covers(tgs::Geometry::box(cell.x*r,cell.y*r,(cell.x+1)*r,(cell.y+1)*r))){cells[owner].support_area=r*r;continue;}
  SurfaceDomain domain;domain.owner=owner;
  for(const auto&part:geometry.triangulate().parts(GEOS_POLYGON)){const auto p=part.coordinates();if(p.size()!=4)throw std::runtime_error("Canonical finite union did not triangulate");domain.triangles.push_back({{{p[0][0],p[0][1]},{p[1][0],p[1][1]},{p[2][0],p[2][1]}}});}
  internal_diagonal_flips+=domain_diagonals::condition(domain.triangles);domains.push_back(std::move(domain));
 }
 auto remapRows=[&](auto&rows){for(auto&row:rows){const U old=row[0];if(old>=n)throw std::logic_error("Invalid original measured owner");row[0]=remap[old];}};
 remapRows(model.cell_measured_sources);remapRows(model.cell_noncarrying_sources);remapRows(model.cell_measured_anchor_RAW);
 model.cells=std::move(cells);model.cell_origins=std::move(origins);model.cell_field_anchor_sources=std::move(anchors);model.cell_measured_scores=std::move(scores);
 model.cell_field_sources=std::move(sources);model.cell_field_source_planes=std::move(source_planes);model.cell_unmeasured_walk_XY_sources=std::move(xy_sources);model.domains=std::move(domains);
 for(U k=0;k<final_curve_owners.size();++k){
  const auto old=final_curve_owners[k];if(parent[old]!=old)throw std::logic_error("Final curve carrier was merged as unbound inference");
  final_curve_owners[k]=remap[old];const auto&now=model.cells.at(final_curve_owners[k]);
  const auto&original=original_curve_cells[k];
  if(now.z!=original.z||now.reference_plane!=original.reference_plane)
   throw std::logic_error("Final RAW curve geometry was overwritten by inference canonicalization");
 }
 Json::Value report;
 report["final_RAW_curve_cells_preserved"]=Json::UInt64(final_curve_owners.size());
 report["final_curve_geometry_byte_values_preserved"]=true;
 report["final_curve_owner_indices_remapped"]=true;
 report["internal_diagonal_flips"]=Json::UInt64(internal_diagonal_flips);report["input_cells"]=Json::UInt64(n);report["output_cells"]=Json::UInt64(model.cells.size());report["merged_inferred_cells"]=Json::UInt64(n-model.cells.size());
 report["canonical_planes"]=Json::UInt64(canonical_planes);report["original_finite_domain_unions"]=Json::UInt64(domain_unions);report["unmeasured_XY_source_rows"]=Json::UInt64(model.cell_unmeasured_walk_XY_sources.size());
 report["maximum_complete_walk_arc_span_m"]=max_arc_span;report["minimum_independent_strip_lever_arm_m"]=r;report["domain_precision_area_error_m2"]=precision.symmetric_difference_area_m2;
 report["independent_measured_carriers_changed"]=false;report["new_XY_or_measured_authority_created"]=false;report["inferred_caps_are_independent_height_layers"]=false;
 report["seconds"]=std::chrono::duration<double>(std::chrono::steady_clock::now()-began).count();return report;
}
Json::Value canonicalizeExecutedInference(unified_surface::SurfaceModel&model,
 const std::vector<unified_surface::Point>&path){
 std::vector<std::size_t>none;return canonicalizeRemainingInference(model,path,none);
}
} // namespace trajectory_surface
