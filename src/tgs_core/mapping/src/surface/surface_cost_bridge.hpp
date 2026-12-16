#pragma once
#include "surface_types.hpp"
#include "tgs/global_planner.hpp"
#include <memory>
#include <string>
#include <vector>

namespace tgs {struct SurfaceMap;struct Region;}
namespace Json {class Value;}
namespace unified_surface {
struct LegacyCostEvidence;
using LegacyCostHandle=std::shared_ptr<const LegacyCostEvidence>;
enum class LegacyCostStatus : std::uint8_t {
  Free=0,Blocked=1,UnknownIncompleteEvidence=2,UnknownNoAdmittedSupport=3,
  UnknownInvalidReference=4
};
struct LegacyCostBatch {
  // Unknown entries are always -1, never implicitly free.
  std::vector<std::int32_t> costs;
  std::vector<LegacyCostStatus> status;
  std::string diagnostics_json;
};
// The map contains original finite domains/metadata and EXACT old prepared
// static+protected observations with already-remapped protected IDs. No old map
// files or rebuilt geometry are read. Completeness flags must describe reality.
LegacyCostHandle makeLegacyCostEvidence(tgs::SurfaceMap admitted,
    std::vector<tgs::Region> floor_candidates,Json::Value side_review,
    bool candidate_evidence_complete,bool side_review_complete);
// Each Point is centroid XY and ORIGINAL pre-weld source-reference Z.
// This call prepares old fields once for the complete supplied batch.
LegacyCostBatch queryLegacyCosts(const LegacyCostHandle& evidence,
    const std::vector<Point>& source_reference_xyz,
    const std::vector<bool>& positive_completion={});
// Optional audit snapshot of this exact live context. Replays old numeric
// predicates with TGS_COST_NO_PRECOMPUTED_REJECTED=1; completeness flags remain
// explicit. No exporter runs unless the caller asks for it.
Json::Value exportLegacyCostEvidence(const LegacyCostHandle& evidence,
    const std::string& directory);
const tgs::SurfaceMap& legacyCostAdmittedMap(const LegacyCostEvidence& evidence);
const std::vector<tgs::Region>& legacyCostFloorCandidates(const LegacyCostEvidence& evidence);
const tgs::Cloud& legacyCostPlannerObservations(const LegacyCostEvidence& evidence);
const char* legacyCostStatusName(LegacyCostStatus status);
} // namespace unified_surface
