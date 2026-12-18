#include "trajectory_surface.hpp"
#include "config_loader.hpp"
#include "revisit.hpp"
#include "io.hpp"
#include "mesh.hpp"
#include "topology.hpp"
#include "surface_cleanup.hpp"
#include "partial_domain_mesh.hpp"
#include "tgs/array_io.hpp"
#include "tgs/global_planner.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

int main(int argc,char** argv) {
  using Clock=std::chrono::steady_clock;
  using namespace unified_surface;
  namespace fs=std::filesystem;
  const auto began=Clock::now();
  auto elapsed=[](Clock::time_point start){return std::chrono::duration<double>(Clock::now()-start).count();};
  try {
    if(argc==2 && std::string(argv[1])=="--version") {std::cout<<"TGS-Planner " TGS_RELEASE_VERSION " (" TGS_MAPPING_VARIANT ")\n";return 0;}
    if(argc==2 && std::string(argv[1])=="--help") {
      std::cout<<"TGS-Planner continuous triangle surface mapper\n"
        <<"--pcd POINT_CLOUD --trajectory KEY_POSES --output NEW_DIRECTORY\n"
        <<"[--config CONFIG.yaml|json] [--threads 6] [--resolution .1] [--sensor-height-m .396]\n"
        <<"[--max-step-m .22] [--refine-obstacle-edges 0|1] [--max-gap-span .60]\n"
        <<"[--ground OPTIONAL_GROUND] [--obstacles OPTIONAL_OBSTACLES]\n"
        <<"[--revisit-cloud OPTIONAL_PCD --revisit-trajectory OPTIONAL_TRAJ]\n";return 0;
    }
    std::map<std::string,std::string> args;
    for(int i=1;i<argc;i+=2){
      if(i+1>=argc)throw std::invalid_argument("Every option needs a value");
      if(!args.emplace(argv[i],argv[i+1]).second)throw std::invalid_argument("Duplicate option");
    }
    const std::set<std::string> known_opts={
      "--pcd","--ground","--obstacles","--trajectory","--output",
      "--config","--threads","--resolution","--sensor-height-m",
      "--max-step-m","--refine-obstacle-edges","--max-gap-span",
      "--revisit-cloud","--revisit-trajectory"};
    for(const auto& item:args)
      if(!known_opts.count(item.first))
        throw std::invalid_argument("Unknown option "+item.first);
    for(const auto* key:{"--pcd","--trajectory","--output"})
      if(!args.count(key))throw std::invalid_argument(std::string("Missing ")+key);
    auto numeric=[&](const char* key){size_t used=0;double result=std::stod(args.at(key),&used);
      if(used!=args.at(key).size()||!std::isfinite(result))throw std::invalid_argument(std::string("Invalid ")+key);return result;};
    Config cfg;
    if(args.count("--config")) config_io::LoadConfigFile(args.at("--config"), cfg);
    if(args.count("--threads")){const double n=numeric("--threads");if(n<1||n>64||n!=std::floor(n))throw std::invalid_argument("threads must be 1..64");cfg.threads=int(n);}
    if(args.count("--resolution")){cfg.resolution=numeric("--resolution");if(cfg.resolution<=0)throw std::invalid_argument("Positive resolution required");}
    if(args.count("--sensor-height-m")){cfg.sensor_height=numeric("--sensor-height-m");if(cfg.sensor_height<=0)throw std::invalid_argument("Positive sensor height required");}
    if(args.count("--max-step-m")){cfg.max_step=numeric("--max-step-m");if(cfg.max_step<=0)throw std::invalid_argument("Positive max-step-m required");}
    if(args.count("--refine-obstacle-edges")){cfg.refine_obstacle_edges=config_io::ParseBool(args.at("--refine-obstacle-edges"),"--refine-obstacle-edges");}
    if(args.count("--max-gap-span")){cfg.max_gap_span=numeric("--max-gap-span");if(cfg.max_gap_span<0)throw std::invalid_argument("Non-negative max-gap-span required");}
    config_io::ValidateConfig(cfg);
    if(args.count("--revisit-cloud")!=args.count("--revisit-trajectory"))
      throw std::invalid_argument("--revisit-cloud and --revisit-trajectory must be paired");
    const auto output=fs::absolute(args.at("--output"));
    if(fs::exists(output))throw std::runtime_error("Refusing existing output directory");
    EvidenceInput input;
    auto mark=Clock::now();
    input.raw=tgs::readPcd(args.at("--pcd"));
    if(args.count("--ground"))input.ground=tgs::readPcd(args.at("--ground"));
    if(args.count("--obstacles"))input.obstacles=tgs::readPcd(args.at("--obstacles"));
    input.trajectory=tgs::readTrajectory(args.at("--trajectory"),"keyposes",0);
    if(input.raw.empty()||input.trajectory.size()<2)throw std::invalid_argument("Nonempty point cloud and at least two trajectory poses required");
    Json::Value report;
    if(args.count("--config"))report["config_file"]=fs::absolute(args.at("--config")).string();
    report["config"]=config_io::ToJson(cfg);
    report["max_step_m"]=cfg.max_step;
    if(cfg.filter_stationary_posture_ends){
      surface_cleanup::filterStationaryPostureEnds(input.trajectory,input.raw,input.ground,cfg,report["stationary_posture_filter"]);
    }
    if(cfg.trajectory_keyframe_spacing>0.0){
      surface_cleanup::conditionTrajectory(input.trajectory,cfg,report["trajectory_conditioning"]);
    }
    if(args.count("--revisit-cloud")){
      auto extra_cloud=tgs::readPcd(args.at("--revisit-cloud"));
      auto extra_traj=tgs::readTrajectory(args.at("--revisit-trajectory"),"keyposes",0);
      Json::Value rev_report;
      auto admitted=revisit::FilterRevisitCloud(input.raw,extra_cloud,extra_traj,cfg.sensor_height,rev_report);
      input.raw.insert(input.raw.end(),admitted.begin(),admitted.end());
      report["revisit_supplement"]=rev_report;
    }
    report["input_read_seconds"]=elapsed(mark);
    report["sensor_height_m"]=cfg.sensor_height;
    report["sensor_height_source"]=args.count("--sensor-height-m")?"explicit_metadata_prior":"unchanged_default";
    report["input_mode"]=args.count("--ground")||args.count("--obstacles")?"explicit_auxiliary_clouds":"single_point_cloud";
    report["point_cloud_files_read"]=1+int(args.count("--ground"))+int(args.count("--obstacles"));
    report["primary_point_cloud"]=fs::absolute(args.at("--pcd")).string();
    report["companion_file_discovery_enabled"]=false;
    report["dynamic_filter_performed_by_mapper"]=false;
    report["single_cloud_obstacle_source"]=!args.count("--obstacles");
    report["original_raw_rows"]=Json::UInt64(input.raw.size());
    report["raw_rows_used"]=Json::UInt64(input.raw.size());
    report["ground_rows_used"]=Json::UInt64(input.ground.size());
    report["obstacle_rows_used"]=Json::UInt64(input.obstacles.size());
    report["trajectory_rows"]=Json::UInt64(input.trajectory.size());
    mark=Clock::now();
    auto result=trajectory_surface::buildGround(input,cfg);
    report["ground_seconds"]=elapsed(mark);report["ground"]=result.diagnostics;
    std::cerr<<"TRAJECTORY_GROUND cells="<<result.model.cells.size()<<" seconds="<<report["ground_seconds"].asDouble()<<'\n';
    if(result.model.cells.empty())throw std::runtime_error("No supported ground produced");
    if(surface_cleanup::preLabelEnabled(cfg)){
      mark=Clock::now();
      surface_cleanup::preLabelCleanup(result.model,result.ground_path,report["surface_cleanup"]);
      report["surface_cleanup"]["pre_label_seconds"]=elapsed(mark);
      std::cerr<<"PRE_LABEL_CLEANUP cells="<<result.model.cells.size()<<" seconds="<<report["surface_cleanup"]["pre_label_seconds"].asDouble()<<'\n';
      if(result.model.cells.empty())throw std::runtime_error("No supported ground remains after surface cleanup");
    }
    mark=Clock::now();Json::Value labels;
    input.legacy_raw_normals=std::move(result.original_raw_normals);
    trajectory_surface::labelGround(result.model,input,result.authority_path,labels);
    report["label_seconds"]=elapsed(mark);report["labels"]=labels;
    std::cerr<<"INTEGRATED_LABELS seconds="<<report["label_seconds"].asDouble()<<'\n';
    mark=Clock::now();
    auto topology=rebuildTopology(result.model,result.ground_path);
    if((!result.model.label_leaves.empty()||!result.model.domains.empty()||!result.model.cell_origins.empty())&&topology.exact_duplicate_cells_merged)
      throw std::runtime_error("Ground modes must be deduplicated before assigning labels or finite domains");
    if(cfg.prune_disconnected_components||cfg.surface_smooth_passes>0){
      const auto post_mark=Clock::now();
      surface_cleanup::postTopologyCleanup(result.model,result.ground_path,topology,report["surface_cleanup"]);
      report["surface_cleanup"]["post_topology_seconds"]=elapsed(post_mark);
      std::cerr<<"POST_TOPOLOGY_CLEANUP cells="<<result.model.cells.size()<<" seconds="<<report["surface_cleanup"]["post_topology_seconds"].asDouble()<<'\n';
    }
    report["topology_seconds"]=elapsed(mark);
    report["smooth_links"]=Json::UInt64(topology.smooth_links);report["step_links"]=Json::UInt64(topology.step_links);
    report["maximum_corner_shift_m"]=topology.maximum_corner_shift;
    report["maximum_step_endpoint_gap_m"]=topology.maximum_step_endpoint_gap;
    report["duplicate_triangles"]=Json::UInt64(topology.geometric_duplicate_triangles);
    if(topology.geometric_duplicate_triangles){
      Json::Value diagnostic;diagnostic["schema"]="REJECTED_DUPLICATE_GROUND_GEOMETRY_1";
      diagnostic["duplicate_triangle_count"]=Json::UInt64(topology.geometric_duplicate_triangles);
      diagnostic["accepted_map"]=false;diagnostic["quality_thresholds_modified"]=false;
      std::map<std::pair<std::int64_t,std::int64_t>,std::vector<std::size_t>> groups;
      for(std::size_t i=0;i<result.model.cells.size();++i){const auto&c=result.model.cells[i];groups[{c.x,c.y}].push_back(i);}
      auto record=[&](std::size_t i){Json::Value row;const auto&c=result.model.cells[i];
        row["cell_id"]=Json::UInt64(i);row["x"]=Json::Int64(c.x);row["y"]=Json::Int64(c.y);row["cost"]=c.cost;row["evidence"]=c.evidence;row["support_area"]=c.support_area;
        for(double z:c.reference_plane)row["reference_plane"].append(z);
        for(int k=0;k<4;++k){row["welded_corner_z"].append(c.z[k]);row["original_reference_corner_z"].append((c.reference_plane[0]*(c.x+(k&1))*cfg.resolution+c.reference_plane[1]*(c.y+(k>>1))*cfg.resolution)+c.reference_plane[2]);row["vertex_ids"].append(Json::UInt64(c.vertex[k]));}
        if(i<result.model.cell_origins.size()){const auto&origin=result.model.cell_origins[i];for(auto v:origin)row["origin_model_component_anchor_interval"].append(Json::Int64(v));
          if(origin[0]>=0&&std::size_t(origin[0])<result.model.observed_model_planes.size())for(double v:result.model.observed_model_planes[origin[0]])row["immutable_model_plane"].append(v);}
        return row;};
      constexpr int tri[2][3]={{0,1,3},{0,3,2}};
      for(const auto&g:groups)for(std::size_t u=0;u<g.second.size();++u)for(std::size_t v=u+1;v<g.second.size();++v){const auto a=g.second[u],b=g.second[v];
        for(int f=0;f<2;++f){bool same=true;for(int k:tri[f])same= same&&result.model.cells[a].z[k]==result.model.cells[b].z[k];if(same){Json::Value pair;pair["half_triangle"]=f;pair["first"]=record(a);pair["second"]=record(b);diagnostic["pairs"].append(pair);}}}
      const auto path=output.parent_path()/(output.filename().string()+"_DUPLICATE_GEOMETRY.json");
      std::ofstream rejected(path);rejected<<diagnostic<<'\n';rejected.close();
      throw std::runtime_error("Duplicate ground triangles remain after local mode resolution; complete diagnostic "+path.string());
    }
    mark=Clock::now();MeshStats mesh_stats;
    auto mesh=buildLabelledMesh(result.model,&mesh_stats);
    report["mesh_detail_seconds"]["build_labelled_shared_mesh"]=elapsed(mark);
    if(!result.model.domains.empty()){
      const auto clip_began=Clock::now();
      std::vector<partial_domain::ParentDomain> domains;domains.reserve(result.model.domains.size());
      for(const auto& d:result.model.domains)domains.push_back({d.owner,d.triangles});
      auto clipped=partial_domain::clipToParentDomains(mesh,domains);
      const auto& s=clipped.stats;
      report["finite_domain_mesh"]["constrained_cells"]=Json::UInt64(domains.size());
      report["finite_domain_mesh"]["constrained_faces"]=Json::UInt64(s.constrained_faces);
      report["finite_domain_mesh"]["partial_faces"]=Json::UInt64(s.partial_faces);
      report["finite_domain_mesh"]["removed_faces"]=Json::UInt64(s.removed_faces);
      report["finite_domain_mesh"]["split_unconstrained_faces"]=Json::UInt64(s.split_unconstrained_faces);
      report["finite_domain_mesh"]["maximum_coordinate_rounding_error_m"]=s.maximum_output_coordinate_error;
      report["finite_domain_mesh"]["rounded_identical_vertices_merged"]=Json::UInt64(s.rounded_identical_vertices_merged);
      report["finite_domain_mesh"]["collapsed_output_polygons"]=Json::UInt64(s.collapsed_output_polygons);
      report["finite_domain_mesh"]["local_internal_seams_removed"]=Json::UInt64(s.local_internal_seams_removed);
      report["finite_domain_mesh"]["local_boundary_loops_used"]=Json::UInt64(s.local_boundary_loops_used);
      report["finite_domain_mesh"]["local_union_fallback_faces"]=Json::UInt64(s.local_union_fallback_faces);
      report["finite_domain_mesh"]["represented_collinear_vertices_removed"]=Json::UInt64(s.represented_collinear_vertices_removed);
      report["finite_domain_mesh"]["represented_zero_area_backtracks_removed"]=Json::UInt64(s.represented_zero_area_backtracks_removed);
      report["finite_domain_mesh"]["projected_area_rounding_error_m2"]=s.projected_area_rounding_error;
      report["finite_domain_mesh"]["projected_area_rounding_error_bound_m2"]=s.projected_area_rounding_error_bound;
      report["finite_domain_mesh"]["collapsed_exact_area_xy_m2"]=s.collapsed_exact_area_xy;
      report["finite_domain_mesh"]["maximum_height_rounding_error_m"]=s.maximum_height_coordinate_error;
      report["finite_domain_mesh"]["maximum_height_rounding_error_bound_m"]=s.maximum_height_error_bound;
      report["finite_domain_mesh"]["bounded_precision_vertices_merged"]=Json::UInt64(s.bounded_precision_vertices_merged);
      report["finite_domain_mesh"]["maximum_alias_coordinate_displacement_m"]=s.maximum_alias_coordinate_displacement;
      report["finite_domain_mesh"]["maximum_precision_coordinate_budget_m"]=s.maximum_precision_coordinate_budget;
      report["finite_domain_mesh"]["maximum_total_coordinate_error_bound_m"]=s.maximum_total_coordinate_error_bound;
      report["finite_domain_mesh"]["precision_normalization_scope"]="original edge/source-face identity only, fixed member budgets without chain drift";
      mesh=std::move(clipped.mesh);
      report["mesh_detail_seconds"]["finite_domain_clipping_and_conformity"]=elapsed(clip_began);
      // The clipping operation inherits source records. Recompute reference
      // XY at each new centroid using its actual source plane, not welded Z.
      for(size_t i=0;i<mesh.triangles.size();++i){Point p{};const auto t=mesh.triangles[i];
        for(int k=0;k<3;++k)p[k]=(mesh.vertices[t[0]][k]+mesh.vertices[t[1]][k]+mesh.vertices[t[2]][k])/3;
        const auto source=mesh.reference_cells[i];
        if(source>=result.model.cells.size())throw std::runtime_error("Clipped face has invalid source reference");
        const auto& plane=result.model.cells[source].reference_plane;p[2]=(p[0]*plane[0]+p[1]*plane[1])+plane[2];
        mesh.reference_xyz[i]=p;
      }
    }
    if(mesh.triangles.empty())throw std::runtime_error("No supported triangles produced");
    // Safety guard: if finite-domain clipping dropped all blocked sub-leaves of an obstacle cell,
    // keep that parent cell conservatively blocked so real obstacles never vanish.
    if(cfg.refine_obstacle_edges){
      std::vector<unsigned char> has_blocked(result.model.cells.size(),0);
      for(size_t i=0;i<mesh.costs.size();++i)
        if(mesh.costs[i]) has_blocked.at(mesh.owners[i])=1;
      for(size_t i=0;i<mesh.costs.size();++i){
        const auto id=mesh.owners[i];
        if(result.model.cells.at(id).cost && !has_blocked.at(id)) mesh.costs[i]=255;
      }
    }
    mesh.cost_status.resize(mesh.costs.size());
    for(size_t i=0;i<mesh.costs.size();++i)mesh.cost_status[i]=mesh.costs[i]?1:0;
    report["mesh_seconds"]=elapsed(mark);
    report["mesh_height_error_bound_m"]=mesh_stats.maximum_height_error_bound;
    report["mesh_merged_cells"]=Json::UInt64(mesh_stats.merged_cells);
    report["label_boundary_leaves"]=Json::UInt64(result.model.label_leaves.size());
    mark=Clock::now();saveModel(output,result.model,mesh);report["save_seconds"]=elapsed(mark);
    mark=Clock::now();verifySaved(output,mesh);report["read_check_seconds"]=elapsed(mark);
    tgs::writeNpy((output/"map/legacy_ground_path.npy").string(),result.ground_path);
    tgs::writeNpy((output/"map/full_authority_path.npy").string(),result.authority_path);
    report["release_version"]=TGS_RELEASE_VERSION;
    report["mapping_variant"]=TGS_MAPPING_VARIANT;
    report["schema"]="TGS_SURFACE_MAP_V1";
    report["status"]="ok";
    report["resolution"]=cfg.resolution;report["threads"]=cfg.threads;
    report["point_or_grid_cap"]=Json::nullValue;
    report["roi_used"]=false;report["historical_map_used"]=false;
    report["old_geometry_pipeline_used"]=false;report["legacy_cost_classifier_used"]=false;
    report["accepted_map"]=true;
    report["cells"]=Json::UInt64(result.model.cells.size());
    report["vertices"]=Json::UInt64(mesh.vertices.size());report["triangles"]=Json::UInt64(mesh.triangles.size());
    report["graded_traversability_cost_field_built"]=false;
    report["final_cost_authority"]="built ground and observed-obstacle clearance inherited by mesh; surrounding-footprint support belongs to planner";
    report["surrounding_footprint_support_checked_during_mapping"]=false;
    report["full_footprint_support_check_owner"]="planner";
    report["map_connectivity_is_not_full_footprint_navigation_admission"]=true;
    report["timing_scope"]="complete explicitly supplied point-cloud/trajectory read, ground fitting, binary labels, topology, saved mesh, actual reread and process exit";
    report["total_seconds"]=elapsed(began);
    std::ofstream file(output/"RUN_RESULT.json");file<<report<<'\n';file.close();
    if(!file)throw std::runtime_error("Cannot persist run receipt");
    std::cout<<report<<'\n';return 0;
  }catch(const std::exception& error){std::cerr<<"ERROR "<<error.what()<<'\n';return 1;}
}
