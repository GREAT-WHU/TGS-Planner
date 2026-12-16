#pragma once
#include "finite_measured_domain.hpp"
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <vector>

namespace tgs { namespace observed_models {
constexpr std::size_t no_id = std::numeric_limits<std::size_t>::max();
using Bounds = measured_domain::Bounds;
using Triangle = std::array<Point,3>;

// Effective plane is authoritative. Triangle Z is deliberately ignored.
// Each patch must be a finite, nonoverlapping XY triangulation of ONE core
// patch. Do not combine overlapping caps/strips into a single CorePatch.
struct CorePatch {
  std::size_t interval = no_id;
  Point effective_plane{{0,0,0}};
  std::vector<Triangle> triangles;
  bool valid_interval = true;
};
struct BuildOptions {
  // Reuses the two old measured-floor seed/fit/domain branches. Height bins
  // select deterministic computational seeds; they do not define map layers.
  bool global_ground = true;
  bool propagate = true;
  // Optional ORIGINAL row IDs already verified as ground upstream. Normals
  // must also have received any desired old verified-ground normal correction.
  // This module does not implement that correction or frozen-context retention.
  std::vector<std::size_t> verified_ground_seed_rows;
  int threads=1; // independent domain construction; fit/admission commit stays ordered
};
struct Model {
  Point plane{{0,0,0}};                 // immutable independent measurement
  std::vector<std::size_t> seed_rows;  // original RAW row identities
  // Equal selected row lists share XY triangulation/density/provenance. The
  // domain's stored plane belongs to its first model; lift with Model::plane.
  std::shared_ptr<const measured_domain::FiniteMeasuredDomain> domain;
  std::vector<std::size_t> component_ids;
};
struct Component {
  std::size_t model_id = no_id;
  std::vector<std::size_t> face_ids;    // into Model::domain->faces
  Bounds bounds{{0,0,0,0}};            // complete finite component, never a cell
  double area_xy = 0;
  bool seed_supported = false;         // old >=.08m2 and <=.15m from a model seed
  bool admitted = false;
  std::size_t anchor_id = no_id;
  std::size_t parent_component = no_id;
  std::size_t walk_interval = no_id;
  bool direct = false, continuous_seam = false;
};
struct Anchor {
  std::size_t original_component = no_id;
  Point original_plane{{0,0,0}};       // never reset by continuation or seam
  std::size_t walk_interval = no_id;
  std::size_t core_patch_id = no_id;
  double direct_contact_area_xy = 0; // sufficient accumulated area, may be a lower bound
};
struct Statistics {
  std::size_t input_rows=0, eligible_index_rows=0, seed_bins=0;
  std::size_t seed_fit_attempts=0, seed_fits_accepted=0;
  std::size_t plane_index_queries=0, plane_candidate_rows=0;
  std::size_t complete_model_rows=0, domain_builds=0, domain_cache_hits=0;
  std::size_t direct_pairs=0, direct_anchors=0, authority_pairs=0;
  std::size_t same_sheet_admissions=0, seam_admissions=0, seam_cache_hits=0;
  std::size_t inferred_rows_used=0, full_RAW_scans_per_model=0;
  bool frozen_context_retention_restored=false;
  bool verified_ground_normal_correction_implemented=false;
  double seed_input_seconds=0,seed_fit_seconds=0,domain_seconds=0,component_seconds=0,direct_authority_seconds=0,propagation_seconds=0;
  std::size_t direct_height_disjoint_core_triangles=0;
};
class DomainIndexCache;
struct Catalog {
  std::vector<Model> models;
  std::vector<Component> components;
  std::vector<Anchor> anchors;
  Statistics statistics;
  // Prepared numeric indexes belong to immutable component memberships and
  // are shared by seed proximity, propagation and contextual ground contact.
  // Reset this cache before explicitly editing geometry or face membership.
  std::shared_ptr<DomainIndexCache> domain_indexes;
};
struct SeamResult { double length_m=0; bool at_least_point_one_m=false; };
struct AuthorityDecision {
  bool accepted=false, same_sheet=false, continuous_seam=false;
  double seam_length_m=0;
};

Catalog buildObservedModels(const Cloud& raw, const Cloud& normals,
                           const Cloud& corrected_prior,
                           const std::vector<CorePatch>& core_patches,
                           const BuildOptions& options = {});

// Original old four-corner bbox predicate over the COMPLETE finite component.
bool sameSheet(const Point& candidate, const Point& original_anchor,
               const Bounds& complete_component_bounds);
// The two independent planes must meet on a REAL contiguous >=.10m seam.
// Exact rational predicates/constructions operate on the binary input doubles;
// no near-contact tolerance or inferred support is introduced.
SeamResult measuredSeam(const Catalog&, std::size_t first_component,
                        std::size_t second_component);
std::array<std::size_t,2> domainIndexStatistics(const Catalog&);
class AuthorityEvaluator {
 public:
  explicit AuthorityEvaluator(const Catalog& catalog);
  AuthorityDecision evaluate(std::size_t candidate_component,
                             std::size_t parent_component,
                             std::size_t original_anchor,
                             double explicit_step_offset=0);
  std::size_t seamCacheHits() const { return seam_cache_hits_; }
 private:
  const Catalog* catalog_;
  std::map<std::pair<std::size_t,std::size_t>,SeamResult> seam_cache_;
  std::map<std::pair<std::size_t,std::size_t>,bool> contact_cache_;
  std::size_t seam_cache_hits_=0;
  std::shared_ptr<DomainIndexCache> domain_indices_;
};
// Direct anchors have already been assigned by buildObservedModels. Propagation
// preserves their original identity. No post-hoc surface deletion is performed.
void propagateAnchors(Catalog&);

}} // namespace tgs::observed_models
