#pragma once
#include "tgs/global_planner.hpp"
#include "tgs/walk_surface.hpp"
#include <cstdint>
#include <vector>

namespace legacy_v8_memory {
// Exact observation-preparation block from old mapping_walk_enforcement.cpp.
// Call ONCE on pre-enforcement source protected-ID metadata, after the old
// finite domains/walk patches have already been assembled. source_observations
// is the same composed cloud to which those source protected IDs refer.
// Do not call on metadata whose IDs were already remapped to planner_obstacles.
__attribute__((visibility("default"))) Json::Value prepareLegacyPlannerObservations(
    tgs::SurfaceMap& admitted,const tgs::Cloud& source_observations,
    const tgs::Cloud& original_static_obstacles,const tgs::WalkSurface& prepared_walk,
    const tgs::WalkParameters& parameters={});
enum class RejectedEvidence {
  // Caller supplies the complete old visible rejected classification evidence.
  CompletePrecomputed,
  // Every query must be certified inside original admitted support within the
  // old .20m proof band; otherwise this wrapper throws instead of returning free.
  CertifiedAdmittedQueriesOnly
};
struct BatchInput {
  tgs::SurfaceMap admitted;
  tgs::Cloud xyz_reference;
  std::vector<tgs::Triangle> visible_rejected;
  tgs::GlobalParameters parameters;
  double geometry_precision_grid_m=0;
  RejectedEvidence rejected_mode=RejectedEvidence::CertifiedAdmittedQueriesOnly;
  // This is an input-contract assertion, not a replacement for preparation:
  // admitted.raw must equal old filterExecutedBody(static,walk) + exactly the
  // surviving protected source observations, with old protected-ID remapping.
  bool planner_observations_already_prepared=false;
};
struct BatchResult {
  std::vector<std::int32_t> costs;
  Json::Value diagnostics;
};
// Numeric status matches the bridge's Free/Blocked/UnknownIncomplete/
// UnknownNoAdmitted/UnknownInvalidReference. Unknown costs are -1.
struct MemoryEvidenceInput {
  tgs::SurfaceMap admitted;
  std::vector<tgs::Region> floor_candidates;
  Json::Value side_review;
  tgs::Cloud xyz_reference;
  tgs::GlobalParameters parameters;
  bool candidate_evidence_complete=false,side_review_complete=false;
  // Per-query positive authorization produced by actual bounded completion.
  // This never fabricates an old Region or bypasses rejected classification.
  // Outside admitted support, free requires BOTH this bit and complete evidence.
  std::vector<bool> positive_completion;
};
struct MemoryEvidenceResult {
  std::vector<std::int32_t> costs;
  std::vector<std::uint8_t> status;
  Json::Value diagnostics;
};
__attribute__((visibility("default"))) MemoryEvidenceResult classifyLegacyMemoryEvidence(
    MemoryEvidenceInput input);
// Source-only isolated prototype. One invocation prepares old fields ONCE and
// queries the entire supplied batch. Repeated invocations repeat preparation;
// this is not a persistent chunked-query handle. No NPY or old map files read.
// Invoke at a serial stage barrier; the original helper owns process globals.
__attribute__((visibility("default"))) BatchResult classifyLegacyBatch(BatchInput input);
} // namespace legacy_v8_memory
