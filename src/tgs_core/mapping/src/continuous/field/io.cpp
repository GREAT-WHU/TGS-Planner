#include "io.hpp"
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cstring>
#include "tgs/core.hpp"
#include "tgs/array_io.hpp"
namespace tgs {bool finite(const Point& p){return std::isfinite(p[0])&&std::isfinite(p[1])&&std::isfinite(p[2]);}}
namespace unified_surface {namespace {
template<class T>void npy(const std::filesystem::path& path,const char* dtype,const std::vector<size_t>& shape,const std::vector<T>& data){
 std::ostringstream s;s<<"{'descr': '"<<dtype<<"', 'fortran_order': False, 'shape': (";for(auto n:shape)s<<n<<",";s<<"), }";
 auto header=s.str();while((10+header.size()+1)%64)header+=' ';header+='\n';if(header.size()>65535)throw std::runtime_error("NPY header too large");
 std::ofstream out(path,std::ios::binary);out.write("\x93NUMPY\x01\0",8);unsigned char n[2]={static_cast<unsigned char>(header.size()),static_cast<unsigned char>(header.size()>>8)};out.write(reinterpret_cast<char*>(n),2);out<<header;
 if(!data.empty())out.write(reinterpret_cast<const char*>(data.data()),std::streamsize(data.size()*sizeof(T)));out.close();if(!out)throw std::runtime_error("Cannot save "+path.string());
}
}
void saveModel(const std::filesystem::path& target,const SurfaceModel& model,const TriangleMesh& mesh){
 namespace fs=std::filesystem;fs::create_directories(target/"map");fs::create_directories(target/"assets");
 npy(target/"map/vertices.npy","<f8",{mesh.vertices.size(),3},mesh.vertices);
 npy(target/"map/triangles.npy","<u8",{mesh.triangles.size(),3},mesh.triangles);
 npy(target/"map/costs.npy","|u1",{mesh.costs.size()},mesh.costs);npy(target/"map/owners.npy","<u8",{mesh.owners.size()},mesh.owners);
 if(!mesh.cost_status.empty()){if(mesh.cost_status.size()!=mesh.triangles.size())throw std::runtime_error("Incomplete cost status inventory");npy(target/"map/cost_status.npy","|u1",{mesh.cost_status.size()},mesh.cost_status);}
 if(!mesh.reference_xyz.empty()){if(mesh.reference_xyz.size()!=mesh.triangles.size()||mesh.reference_cells.size()!=mesh.triangles.size())throw std::runtime_error("Cost reference inventory mismatch");npy(target/"map/cost_reference_xyz.npy","<f8",{mesh.reference_xyz.size(),3},mesh.reference_xyz);npy(target/"map/cost_reference_cells.npy","<u8",{mesh.reference_cells.size()},mesh.reference_cells);}
 // Evidence columns are optional diagnostics for traceability and validation;
 // navigation/display consume the indexed surface, not millions of JSON WKTs.
 std::vector<std::array<std::int64_t,10>> cells;cells.reserve(model.cells.size());
 for(const auto& c:model.cells)cells.push_back({c.x,c.y,std::int64_t(c.sheet),c.cost,c.evidence,std::int64_t(c.vertex[0]),std::int64_t(c.vertex[1]),std::int64_t(c.vertex[2]),std::int64_t(c.vertex[3]),std::int64_t(c.confidence*1000000)});
 npy(target/"map/evidence_cells.npy","<i8",{cells.size(),10},cells);
 std::vector<double> areas;areas.reserve(model.cells.size());for(const auto& c:model.cells)areas.push_back(c.support_area);npy(target/"map/cell_support_area.npy","<f8",{areas.size()},areas);
 std::vector<Point> reference_planes;reference_planes.reserve(model.cells.size());for(const auto& c:model.cells)reference_planes.push_back(c.reference_plane);npy(target/"map/cell_reference_planes.npy","<f8",{reference_planes.size(),3},reference_planes);
 npy(target/"map/evidence_vertices.npy","<f8",{model.vertices.size(),3},model.vertices);
 std::vector<std::array<std::uint64_t,3>> links;links.reserve(model.links.size());for(const auto& x:model.links)links.push_back({x.first,x.second,x.step});
 npy(target/"map/evidence_links.npy","<u8",{links.size(),3},links);
 if(!model.cell_origins.empty()){
  if(model.cell_origins.size()!=model.cells.size())throw std::runtime_error("Incomplete immutable source identity inventory");
  auto persist=[&](const char* name,const char* dtype,std::vector<size_t> shape,const auto& data){
   npy(target/"map"/name,dtype,shape,data);
   const auto copy=tgs::readNpy((target/"map"/name).string());
   if(copy.dtype!=dtype||copy.shape!=shape||copy.bytes.size()!=data.size()*sizeof(data[0])||
      (!copy.bytes.empty()&&std::memcmp(copy.bytes.data(),data.data(),copy.bytes.size())))
    throw std::runtime_error("Saved immutable source metadata mismatch");
  };
  persist("cell_origins.npy","<i8",{model.cell_origins.size(),4},model.cell_origins);
  persist("observed_model_planes.npy","<f8",{model.observed_model_planes.size(),3},model.observed_model_planes);
  if(model.cell_measured_sources.size()!=model.cell_measured_source_planes.size())throw std::runtime_error("Unaligned measured branch provenance");
  if(!model.cell_measured_sources.empty()){
    persist("cell_measured_sources.npy","<i8",{model.cell_measured_sources.size(),5},model.cell_measured_sources);
    persist("cell_measured_source_planes.npy","<f8",{model.cell_measured_source_planes.size(),3},model.cell_measured_source_planes);
    if(model.cell_measured_scores.size()!=model.cells.size())throw std::runtime_error("Incomplete measured representative scores");
    persist("cell_measured_scores.npy","<f8",{model.cell_measured_scores.size(),3},model.cell_measured_scores);
  }
  if(model.cell_noncarrying_sources.size()!=model.cell_noncarrying_source_planes.size())throw std::runtime_error("Unaligned noncarrying measured evidence");
  persist("cell_noncarrying_sources.npy","<i8",{model.cell_noncarrying_sources.size(),5},model.cell_noncarrying_sources);
  persist("cell_noncarrying_source_planes.npy","<f8",{model.cell_noncarrying_source_planes.size(),3},model.cell_noncarrying_source_planes);
  persist("cell_measured_anchor_RAW.npy","<u8",{model.cell_measured_anchor_RAW.size(),3},model.cell_measured_anchor_RAW);
  persist("cell_field_sources.npy","<i8",{model.cell_field_sources.size(),6},model.cell_field_sources);
  persist("cell_field_source_planes.npy","<f8",{model.cell_field_source_planes.size(),3},model.cell_field_source_planes);
  persist("cell_field_anchor_sources.npy","<i8",{model.cell_field_anchor_sources.size(),5},model.cell_field_anchor_sources);
  persist("recorded_patch_planes.npy","<f8",{model.recorded_patch_planes.size(),3},model.recorded_patch_planes);
  persist("recorded_patch_origins.npy","<i8",{model.recorded_patch_origins.size(),4},model.recorded_patch_origins);
  const auto bindings=model.walk_binding_planes.size();
  if(model.walk_binding_sources.size()!=bindings||model.walk_binding_anchor_planes.size()!=bindings||model.walk_binding_anchor_xyz.size()!=bindings||model.walk_binding_metrics.size()!=bindings||model.walk_binding_right_sources.size()!=bindings||model.walk_binding_right_planes.size()!=bindings||model.walk_binding_right_xyz.size()!=bindings)throw std::runtime_error("Incomplete finite executed-domain binding inventory");
  persist("walk_binding_planes.npy","<f8",{bindings,3},model.walk_binding_planes);
  persist("walk_binding_anchor_planes.npy","<f8",{bindings,3},model.walk_binding_anchor_planes);
  persist("walk_binding_anchor_xyz.npy","<f8",{bindings,3},model.walk_binding_anchor_xyz);
  persist("walk_binding_sources.npy","<i8",{bindings,6},model.walk_binding_sources);
  persist("walk_binding_metrics.npy","<f8",{bindings,4},model.walk_binding_metrics);
  persist("walk_binding_right_sources.npy","<i8",{bindings,6},model.walk_binding_right_sources);
  persist("walk_binding_right_planes.npy","<f8",{bindings,3},model.walk_binding_right_planes);
  persist("walk_binding_right_xyz.npy","<f8",{bindings,3},model.walk_binding_right_xyz);
  persist("cell_unmeasured_walk_XY_sources.npy","<i8",{model.cell_unmeasured_walk_XY_sources.size(),3},model.cell_unmeasured_walk_XY_sources);
  persist("noncarring_field_sources.npy","<i8",{model.noncarring_field_sources.size(),7},model.noncarring_field_sources);
  persist("noncarring_field_source_planes.npy","<f8",{model.noncarring_field_source_planes.size(),3},model.noncarring_field_source_planes);
  const std::vector<std::uint64_t> archived_reasons(model.noncarring_field_reasons.begin(),model.noncarring_field_reasons.end());
  persist("noncarring_field_reasons.npy","<u8",{archived_reasons.size()},archived_reasons);
  persist("noncarring_field_support_area.npy","<f8",{model.noncarring_field_support_area.size()},model.noncarring_field_support_area);
  persist("original_anchor_planes.npy","<f8",{model.original_anchor_planes.size(),3},model.original_anchor_planes);
 }
 if(!model.domains.empty()){
  std::vector<std::uint64_t> owners;std::vector<DomainTriangle> triangles;
  std::vector<unsigned char> seen(model.cells.size(),0);
  for(const auto& domain:model.domains){
   if(domain.owner>=model.cells.size()||seen[domain.owner]++||domain.triangles.empty())
    throw std::runtime_error("Finite domains require unique, existing, nonempty parent cells");
   for(const auto& triangle:domain.triangles){
    for(const auto& p:triangle)for(double value:p)if(!std::isfinite(value))throw std::runtime_error("Nonfinite support domain");
    owners.push_back(domain.owner);triangles.push_back(triangle);
   }
  }
  npy(target/"map/domain_owners.npy","<u8",{owners.size()},owners);
  npy(target/"map/domain_triangles.npy","<f8",{triangles.size(),3,2},triangles);
  const auto owner_copy=tgs::readNpy((target/"map/domain_owners.npy").string());
  const auto domain_copy=tgs::readNpy((target/"map/domain_triangles.npy").string());
  if(owner_copy.dtype!="<u8"||owner_copy.shape!=std::vector<size_t>({owners.size()})||
     owner_copy.bytes.size()!=owners.size()*sizeof(owners[0])||std::memcmp(owner_copy.bytes.data(),owners.data(),owner_copy.bytes.size())||
     domain_copy.dtype!="<f8"||domain_copy.shape!=std::vector<size_t>({triangles.size(),3,2})||
     domain_copy.bytes.size()!=triangles.size()*sizeof(triangles[0])||std::memcmp(domain_copy.bytes.data(),triangles.data(),domain_copy.bytes.size()))
    throw std::runtime_error("Saved finite-domain sidecars differ from source data");
 } else {
  const std::vector<std::uint64_t> empty_owners;
  const std::vector<DomainTriangle> empty_triangles;
  npy(target/"map/domain_owners.npy","<u8",{0},empty_owners);
  npy(target/"map/domain_triangles.npy","<f8",{0,3,2},empty_triangles);
 }
 if(!model.label_leaves.empty()){
  std::vector<std::array<std::uint64_t,7>> leaves;leaves.reserve(model.label_leaves.size());
  for(const auto& leaf:model.label_leaves)leaves.push_back({leaf.cell,leaf.depth,leaf.ix,leaf.iy,leaf.cost,leaf.evidence,0});
  npy(target/"map/cell_label_leaves.npy","<u8",{leaves.size(),7},leaves);
  const auto saved=tgs::readNpy((target/"map/cell_label_leaves.npy").string());
  if(saved.dtype!="<u8"||saved.shape!=std::vector<size_t>({leaves.size(),7})||saved.bytes.size()!=leaves.size()*sizeof(leaves[0])||
     std::memcmp(saved.bytes.data(),leaves.data(),saved.bytes.size()))throw std::runtime_error("Saved label leaf inventory mismatch");
 }
 std::ofstream green(target/"assets/free.f32",std::ios::binary),yellow(target/"assets/blocked.f32",std::ios::binary),unknown(target/"assets/unknown.f32",std::ios::binary);
 for(size_t i=0;i<mesh.triangles.size();++i){float xyz[9];size_t k=0;for(auto id:mesh.triangles[i]){if(id>=mesh.vertices.size())throw std::runtime_error("Invalid mesh vertex identity");for(auto v:mesh.vertices[id])xyz[k++]=float(v);}auto& out=!mesh.cost_status.empty()&&mesh.cost_status[i]>=2?unknown:mesh.costs[i]?yellow:green;out.write(reinterpret_cast<char*>(xyz),sizeof(xyz));}
 green.close();yellow.close();unknown.close();if(!green||!yellow||!unknown)throw std::runtime_error("Cannot save colored mesh");
}
void verifySaved(const std::filesystem::path& target,const TriangleMesh& mesh){
 // Reopen actual saved numerical arrays, require all payload bytes to agree.
 for(const auto& file: {"vertices.npy","triangles.npy","costs.npy","owners.npy","cost_status.npy","cost_reference_xyz.npy","cost_reference_cells.npy"}){
  if(std::strcmp(file,"cost_status.npy")==0&&mesh.cost_status.empty())continue;
  if((std::strcmp(file,"cost_reference_xyz.npy")==0||std::strcmp(file,"cost_reference_cells.npy")==0)&&mesh.reference_xyz.empty())continue;
  std::ifstream input(target/"map"/file,std::ios::binary);char magic[10];if(!input.read(magic,10)||std::memcmp(magic,"\x93NUMPY\x01\0",8))throw std::runtime_error("Cannot reopen saved map");
  const size_t header=static_cast<unsigned char>(magic[8])+(size_t(static_cast<unsigned char>(magic[9]))<<8);input.seekg(header,std::ios::cur);
  const void* data=nullptr;size_t bytes=0;
  if(std::strcmp(file,"vertices.npy")==0){data=mesh.vertices.data();bytes=mesh.vertices.size()*sizeof(Point);}
  else if(std::strcmp(file,"triangles.npy")==0){data=mesh.triangles.data();bytes=mesh.triangles.size()*sizeof(mesh.triangles[0]);}
  else if(std::strcmp(file,"costs.npy")==0){data=mesh.costs.data();bytes=mesh.costs.size();}
  else if(std::strcmp(file,"owners.npy")==0){data=mesh.owners.data();bytes=mesh.owners.size()*sizeof(mesh.owners[0]);}
  else if(std::strcmp(file,"cost_status.npy")==0){data=mesh.cost_status.data();bytes=mesh.cost_status.size();}
  else if(std::strcmp(file,"cost_reference_xyz.npy")==0){data=mesh.reference_xyz.data();bytes=mesh.reference_xyz.size()*sizeof(Point);}
  else {data=mesh.reference_cells.data();bytes=mesh.reference_cells.size()*sizeof(mesh.reference_cells[0]);}
  std::vector<char> block(1<<20);size_t offset=0;while(offset<bytes){size_t n=std::min(block.size(),bytes-offset);if(!input.read(block.data(),n)||std::memcmp(block.data(),static_cast<const char*>(data)+offset,n))throw std::runtime_error("Saved map payload mismatch");offset+=n;}if(input.peek()!=EOF)throw std::runtime_error("Unexpected saved map payload");
 }
}
}
