#pragma once
#include "surface_types.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace unified_surface {
struct LegacyPatchInfo {
  std::uint64_t first_triangle=0,triangle_count=0,interval=0;
  bool core=false;
  std::string kind;
};
struct LegacyWalkStats {
  double prior_seconds=0,compose_seconds=0,normals_seconds=0,walk_seconds=0;
  double raw_model_normals_seconds=0;
  double filter_seconds=0,total_seconds=0;
  double source_seconds=0,grow_seconds=0,refit_seconds=0,anchor_seconds=0;
  double floor_seconds=0,global_floor_seconds=0,ground_verification_seconds=0,retention_seconds=0;
  double observed_gap_seconds=0,cross_chart_gap_seconds=0;
  double observed_gap_added_area_m2=0,cross_chart_gap_added_area_m2=0;
  double source_triangulate_seconds=0;
  double side_review_seconds=0,side_exclusion_seconds=0,final_walk_triangulate_seconds=0;
  double old_cost_preparation_seconds=0;
  std::uint64_t input_raw_rows=0,input_ground_rows=0,input_obstacle_rows=0,input_poses=0;
  std::uint64_t support_rows=0,verified_ground_rows=0,normal_rows=0,raw_normal_rows=0;
  std::uint64_t prior_measured=0,prior_fallback=0,path_poses=0;
  std::uint64_t valid_interval_count=0,triangles=0,core_triangles=0;
  std::uint64_t measured_source_regions=0,grown_source_regions=0,refit_source_regions=0;
  std::uint64_t floor_regions=0,global_floor_regions=0,anchored_source_regions=0,retained_source_regions=0;
  std::uint64_t observed_gap_regions=0,cross_chart_gap_regions=0;
  std::uint64_t verified_global_ground_rows=0;
  std::uint64_t source_regions=0,source_triangles=0;
  std::uint64_t side_review_input_regions=0,side_review_output_regions=0;
  std::uint64_t side_exclusion_input_regions=0,side_exclusion_output_regions=0;
  std::uint64_t final_walk_regions=0,final_walk_triangles=0,final_walk_core_triangles=0;
  std::uint64_t final_walk_changed_regions=0,final_walk_removed_regions=0;
  std::uint64_t side_quarantined_components=0;
  double side_quarantined_area_m2=0,final_walk_area_before_m2=0,final_walk_area_after_m2=0;
  std::uint64_t raw_body_returns_removed=0,obstacle_body_returns_removed=0;
  std::uint64_t filtered_raw_rows=0,filtered_obstacle_rows=0;
  std::uint64_t old_cost_regions=0,old_cost_static_rows=0,old_cost_raw_rows=0;
  std::uint64_t old_cost_protected_regions=0,old_cost_protected_rows=0;
  bool has_valid=false;
  bool global_floor_called=false;
  bool old_cost_candidates_complete=false,old_cost_side_review_complete=false;
  std::vector<bool> valid_intervals;
  std::vector<std::uint64_t> kept_pose_indices;
  std::vector<LegacyPatchInfo> patches;
};

// Direct calls into the unchanged legacy runtime. cfg.threads controls only
// parallelism; legacy WalkParameters and .396m prior fallback stay unchanged.
// No saved map is read, no primitive is rasterized, and no coordinate is rounded
// beyond what the old constructRecordedWalk itself returns.
//
// Reuses reconstructMeasuredSource -> growObservedSource -> refitObservedFloors
// -> discoverMeasuredFloors (ordinary, then independently RAW-verified global
// ground) -> repairObservedSurfaceGaps(...,false) -> trajectoryAnchoredRegions
// (...,true) -> retainObservedLayerRegions.
// Calls the old discovered-side review on those retained sources, then applies
// the SAME old side quarantine to reviewed sources plus all original walk
// patch Regions in the old next-ID/metadata order, with the old cross-chart
// gap call BEFORE that final exclusion. Original legacy_walk is
// preserved as primitive evidence; legacy_final_walk is the resulting finite
// final-domain triangulation, including any old quarantine cuts to core/band.
// Triangulates those original finite authorized domains at their original
// fitted planes into legacy_source. The second floor call is conditional on
// nonempty original ground, exactly as the legacy build.
// Commits exact old path and all patch triangles (core and lateral). The source
// reconstruction/walk keep their old COMPOSED-support KNN32 normals; refiner
// legacy_raw_normals separately use KNN32 on ORIGINAL RAW only, as old rawModel
// preparation did. Patch kinds,
// original interval IDs, validity, and original kept-pose indices are in stats.
// filtered_cost_returns = filterExecutedBody(raw) followed by
// filterExecutedBody(obstacles), in original order. input.raw remains untouched
// for geometry. Separately prepares legacy_cost_evidence with the old map.raw:
// filtered static obstacles plus individually filtered protected SUPPORT rows,
// sorted/deduplicated/remapped exactly as old enforceRecordedWalk. That context
// retains current pre-authority candidates and the complete current side report;
// its candidate-completeness flag describes the full floor-candidate evidence
// chain through the first gap call. It does not claim that the later sparse
// field/refiner output is already geometrically equivalent to the old map.
// On failure input's legacy fields are not partially replaced.
// Raw/obstacles must be nonempty and the real trajectory must have >=2 poses;
// callers must skip this wrapper for synthetic inputs that do not meet these
// legacy preconditions, rather than fabricate obstacle or execution evidence.
LegacyWalkStats populateLegacyAuthority(EvidenceInput& input,const Config& cfg);
} // namespace unified_surface
