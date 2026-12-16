#pragma once
#include "spatial.hpp"
#include "tgs/mapping.hpp"
#include "tgs/trajectory_loft.hpp"
#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>

namespace tgs {
struct MappingRegion;
struct MappingEvidence;
// One scoped, immutable observation pair per source reconstruction. No static
// pointer cache: the owner outlives every worker and every index query.
class PreparedObservationContext {
 public:
  PreparedObservationContext(const Cloud& raw,const Cloud& normals);
  void requirePair(const Cloud& raw,const Cloud& normals) const;
  const XYIndex& xyIndex();
  // Owner-thread query after fitting workers have joined.
  bool hasXYIndex() const {return bool(xy_);}
  Json::Value diagnostics() const;
  std::atomic<std::uint64_t> region_calls{0},loft_calls{0};
  std::atomic<std::uint64_t> reused_collect_calls{0},reused_collect_rows{0};
 private:
  const Cloud *raw_,*normals_;
  const Point *raw_data_,*normal_data_;
  std::size_t rows_;
  std::once_flag index_once_;
  std::unique_ptr<XYIndex> xy_;
  std::uint64_t index_builds_=0;
  double validation_seconds_=0,index_seconds_=0;
};
bool fitTerrainRegionPrepared(const Cloud& raw,const Cloud& normals,const Cloud& segment,
    int identifier,const MappingParameters& parameters,MappingRegion& region,
    MappingEvidence* diagnostics,const Point* stationary_anchor,
    PreparedObservationContext* prepared);
LoftResult fitTrajectoryRegionPrepared(const Cloud& raw,const Cloud& normals,
    const Cloud& path,const LoftParameters& parameters,PreparedObservationContext* prepared);
struct RegionalReconstruction;
RegionalReconstruction reconstructMeasuredSourcePrepared(const Cloud& raw,const Cloud& normals,
    const Cloud& ground_path,const MappingParameters& config,PreparedObservationContext* prepared);
RegionalReconstruction refitObservedFloorsPrepared(const Cloud& raw,const Cloud& normals,
    const RegionalReconstruction& input,PreparedObservationContext* prepared);
} // namespace tgs
