#pragma once
#include <array>
#include <cstdint>
#include <string>
#include <memory>
#include <vector>
#include "label_types.hpp"

namespace unified_surface {
struct LegacyCostEvidence;
using Point=std::array<double,3>;
enum Evidence : std::uint32_t {
  RawSupport=1, GroundSupport=2, TrajectorySupport=4, BoundedCompletion=8,
  ObstacleProjection=16, HeightFeature=32, BoundaryFeature=64, ObservedBandSupport=128, ObservedChartSupport=256
};
struct Config {
  double resolution=.10, vertical_bin=.06;
  double sensor_height=.396, robot_half_width=.35;
  double support_band=.10, normal_radius=.24, fit_radius=.30, max_step=.22, corner_spread=.12;
  double plane_borrow_radius=.60, plane_borrow_residual=.045;
  double obstacle_min=.24, obstacle_max=.65;
  double max_gap_span=.50, obstacle_projection_radius=.80, trajectory_max_segment=1.5;
  double mesh_height_error=.015;
  int threads=6;
};
// Cells are evidence/sampling sites. The authoritative output is a continuous
// indexed triangle mesh, not an exported horizontal slice stack.
struct SurfaceCell {
  std::int64_t x=0,y=0;
  std::uint64_t sheet=0;
  std::array<std::uint64_t,4> vertex{}; // SW, SE, NW, NE; authoritative IDs.
  std::array<double,4> z{};
  std::uint32_t evidence=0;
  std::uint8_t cost=0;
  float confidence=0;
  Point reference_plane{{0,0,0}};
  bool reference_valid=false;
  // Finite source contribution used by the original area-weighted corner weld.
  double support_area=1.;
};
struct SurfaceLink {std::uint64_t first=0,second=0;bool step=false;};
using DomainTriangle=std::array<std::array<double,2>,3>;
struct SurfaceDomain {
  std::uint64_t owner=0;
  // Exact finite coverage inside one source cell. Complete cells have no
  // entry. These are geometry, independent of the complete binary label cover.
  std::vector<DomainTriangle> triangles;
};
struct SurfaceModel {
  Config config;
  std::vector<Point> vertices;
  std::vector<SurfaceCell> cells;
  std::vector<SurfaceLink> links;
  std::vector<CellLabelLeaf> label_leaves;
  std::vector<SurfaceDomain> domains;
  // Optional immutable measurement/anchor identities. Empty for older maps.
  std::vector<std::array<std::int64_t,4>> cell_origins; // model, component, anchor, walk interval
  std::vector<Point> observed_model_planes,original_anchor_planes;
  // Actual measured fits attributed directly to one fixed original-RAW anchor.
  std::vector<std::array<std::int64_t,5>> cell_measured_sources; // owner,model,component,anchor,interval
  std::vector<Point> cell_measured_source_planes; // local original-RAW correction, same row order
  // Fit hypotheses without independent original RAW remain evidence, not geometry.
  std::vector<std::array<std::int64_t,5>> cell_noncarrying_sources;
  std::vector<Point> cell_noncarrying_source_planes;
  // Per original RAW row: owner,row,mask (common=1, aligned own=2, new independent=4).
  std::vector<std::array<std::uint64_t,3>> cell_measured_anchor_RAW;
  // Explicit source kinds: 0 catalog model,1 recorded patch; IDs never cross namespaces.
  std::vector<std::array<std::int64_t,6>> cell_field_sources; // owner,kind,source,component,anchor,interval
  std::vector<Point> cell_field_source_planes;
  std::vector<std::array<std::int64_t,5>> cell_field_anchor_sources; // kind,source,component,anchor,interval
  std::vector<Point> recorded_patch_planes;
  std::vector<std::array<std::int64_t,4>> recorded_patch_origins; // original patch,interval,core,admitted effective
  std::vector<std::array<std::int64_t,7>> noncarring_field_sources; // x,y,kind,source,component,anchor,interval
  std::vector<Point> noncarring_field_source_planes;
  std::vector<std::uint8_t> noncarring_field_reasons; // 1 RAW explained,2 unsupported walk XY-only proposal
  std::vector<double> noncarring_field_support_area; // original finite contribution, not a full-cell replacement
  std::vector<std::array<double,3>> cell_measured_scores; // per cell: common RAW count, .065 support count, median abs residual (-1 unavailable)
  // Executed finite XY proposals tied to ORIGINAL measured witnesses. Kind 2
  // in cell_field_sources refers here, never to a newly measured plane.
  std::vector<Point> walk_binding_planes,walk_binding_anchor_planes,walk_binding_anchor_xyz;
  std::vector<Point> walk_binding_right_planes,walk_binding_right_xyz;
  // original patch, original anchor kind/id, original anchor interval, RAW row,
  // path interval used to measure the finite along-walk association distance.
  std::vector<std::array<std::int64_t,6>> walk_binding_sources;
  std::vector<std::array<std::int64_t,6>> walk_binding_right_sources;
  // along-walk distance, maximum original-plane discrepancy over the finite
  // patch, gradient discrepancy, mode (0 consistent shape, 1 endpoint measured
  // plane, 2 along-walk interpolation of ORIGINAL measured height residuals).
  std::vector<std::array<double,4>> walk_binding_metrics;
  // Unsupported caps/alternate execution fits retain finite XY evidence, not
  // additional height carriers: owner, binding id, original recorded patch.
  std::vector<std::array<std::int64_t,3>> cell_unmeasured_walk_XY_sources;

};
struct TriangleMesh {
  std::vector<Point> vertices;
  std::vector<std::array<std::uint64_t,3>> triangles;
  std::vector<std::uint8_t> costs;
  std::vector<std::uint64_t> owners;
  // Classification uses the original source model, before shared-corner
  // welding/coarsening. Each triangle keeps its actual centroid XY and the
  // affine reference of the source cell at that XY (not the leaf's first cell).
  std::vector<Point> reference_xyz;
  std::vector<std::uint64_t> reference_cells;
  // 0/1 are known free/blocked; >=2 are explicit unknown evidence states.
  // Unknown faces are stored conservatively blocked and displayed separately.
  std::vector<std::uint8_t> cost_status;
};
struct AuthorizedTriangle {
  std::array<Point,3> triangle;
  bool core=false;
  std::uint64_t interval=0;
};
struct EvidenceInput {
  std::vector<Point> raw,ground,obstacles,trajectory;
  // Optional actual scan origins; these provide surface-side evidence but do
  // not authorize an executed corridor. Ground labels remain hypotheses.
  std::vector<Point> observation_origins;
  // Computed from original inputs by the unchanged legacy walk module. Never
  // read from a historical map. Geometry/cost observations remain distinct.
  std::vector<AuthorizedTriangle> legacy_walk;
  std::vector<AuthorizedTriangle> legacy_final_walk;
  std::vector<AuthorizedTriangle> legacy_source;
  std::vector<Point> legacy_ground_path,filtered_cost_returns;
  std::vector<Point> legacy_raw_normals;
  bool legacy_cost_filter_applied=false;
  bool legacy_source_prepared=false;
  bool legacy_side_filter_applied=false;
  std::shared_ptr<const LegacyCostEvidence> legacy_cost_evidence;
};
struct BuildStats {
  std::uint64_t input_raw=0,input_ground=0,input_obstacles=0;
  std::uint64_t occupied_voxels=0,candidate_modes=0,measured_cells=0;
  std::uint64_t shared_plane_cells=0;
  std::uint64_t trajectory_cells=0,completed_cells=0,blocked_cells=0;
  std::uint64_t rejected_side=0,unanchored_cells=0;
  std::uint64_t merged_modes=0,executed_gap_cells=0;
  double evidence_seconds=0,fit_seconds=0,authority_seconds=0;
  double completion_seconds=0,topology_seconds=0;
};
}
