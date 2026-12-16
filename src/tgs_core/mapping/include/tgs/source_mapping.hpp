#pragma once
#include "tgs/global_planner.hpp"
#include "tgs/mapping.hpp"
#include "tgs/walk_surface.hpp"
namespace tgs {
struct RegionalReconstruction {
  SurfaceMap surface;
  Json::Value report;
};
// Source-stage reconstruction. Final measured layer selection and contact
// discovery follow this stage before a deployable map is serialized.
RegionalReconstruction reconstructMeasuredSource(const Cloud& raw, const Cloud& normals,
                                                 const Cloud& ground_path,
                                                 const MappingParameters& config = {});
RegionalReconstruction refitObservedFloors(const Cloud& raw, const Cloud& normals,
                                           const RegionalReconstruction& source);
RegionalReconstruction growObservedSource(const Cloud& raw, const Cloud& normals,
                                          const RegionalReconstruction& source);
struct SharedMappingEvidence;
RegionalReconstruction repairObservedSurfaceGapsShared(const Cloud&,const Cloud&,
    const RegionalReconstruction&,bool,SharedMappingEvidence*);
RegionalReconstruction discoverMeasuredFloorEvidence(const Cloud&,const Cloud&,
    const Cloud&,const Cloud&,RegionalReconstruction,const Cloud&,bool,int,SharedMappingEvidence&);
std::vector<Region> retainObservedLayerRegionsShared(const std::vector<Region>&,
    const std::vector<Region>&,const WalkSurface&,const Cloud&,const Cloud&,
    const Json::Value&,Json::Value&,SharedMappingEvidence*);
RegionalReconstruction repairObservedSurfaceGaps(const Cloud& raw, const Cloud& normals,
                                                 const RegionalReconstruction& input,
                                                 bool cross_chart = false);
RegionalReconstruction discoverMeasuredFloors(const Cloud& raw, const Cloud& normals,
                                              const Cloud& prior, const Cloud& obstacles,
                                              const RegionalReconstruction& source,
                                              const Cloud& verified_ground = {},
                                              bool global_ground = false, int threads = 2);
std::vector<Region> reviewDiscoveredSurfaceSides(const std::vector<Region>& regions,
                                                 const Cloud& raw, const Cloud& sensors,
                                                 const WalkSurface& walk, Json::Value& report);
std::vector<Region> excludeQuarantinedSurfaceSides(const std::vector<Region>& regions,
                                                  const Json::Value& side_review);
Json::Value discoverSurfaceContacts(const std::vector<Region>& regions);
std::vector<Region> trajectoryAnchoredRegions(const std::vector<Region>& candidates,
                                              const WalkSurface& walk, const Cloud& obstacles,
                                              Json::Value& report, bool trusted_execution = true);
std::vector<Region> retainObservedLayerRegions(
    const std::vector<Region>& candidates, const std::vector<Region>& anchored,
    const WalkSurface& walk, const Cloud& raw, const Cloud& normals,
    const Json::Value& authority, Json::Value& report);
struct WalkReconstruction {
  SurfaceMap surface;
  Json::Value report;
  WalkSurface walk;
};
// Associate measured support with observed ground height near the trajectory.
// The reference creates neither navigation geometry nor obstacle exemptions.
WalkReconstruction assembleObservedSupport(const Cloud& raw, const Cloud& normals,
                                           const Cloud& obstacles, const Cloud& sensors,
                                           const Cloud& ground_prior, const SurfaceMap& source,
                                           const Json::Value& source_report);
void normalizeWalkMap(WalkReconstruction& result);
WalkSurface constructObservedRecordedWalk(const Cloud& raw, const Cloud& normals,
                                          const Cloud& obstacles, const Cloud& sensors,
                                          const Cloud& ground_prior,
                                          const WalkParameters& config = {});
SurfaceMap rejectedSurfaceMap(const std::vector<Region>& candidates, const SurfaceMap& admitted,
                              const Json::Value& side_review = {});
WalkReconstruction enforceRecordedWalk(const Cloud& raw, const Cloud& normals,
                                       const Cloud& obstacles, const Cloud& sensors,
                                       const Cloud& ground_prior, const SurfaceMap& source,
                                       const Json::Value& source_report, bool trusted,
                                       const WalkParameters& config = {},
                                       const WalkSurface* prepared_walk = nullptr);
}  // namespace tgs
