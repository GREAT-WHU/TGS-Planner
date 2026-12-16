#include "prepared_observations.hpp"
#include <chrono>
#include <stdexcept>
namespace tgs {
using PreparedClock=std::chrono::steady_clock;
PreparedObservationContext::PreparedObservationContext(const Cloud& raw,const Cloud& normals)
 :raw_(&raw),normals_(&normals),raw_data_(raw.data()),normal_data_(normals.data()),rows_(raw.size()) {
 const auto start=PreparedClock::now();
 if(raw.empty()||raw.size()!=normals.size())throw std::invalid_argument("Prepared observations require nonempty aligned RAW/normals");
 for(const auto* cloud:{&raw,&normals})for(const auto& p:*cloud)
  if(!finite(p))throw std::invalid_argument("Nonfinite prepared observation");
 validation_seconds_=std::chrono::duration<double>(PreparedClock::now()-start).count();
}
void PreparedObservationContext::requirePair(const Cloud& raw,const Cloud& normals) const {
 if(raw_!=&raw||normals_!=&normals||raw.data()!=raw_data_||normals.data()!=normal_data_||raw.size()!=rows_||normals.size()!=rows_)
  throw std::invalid_argument("Prepared observation pair changed; use an independent context for changed normals");
}
const XYIndex& PreparedObservationContext::xyIndex(){
 std::call_once(index_once_,[&]{const auto start=PreparedClock::now();xy_.reset(new XYIndex(*raw_));index_builds_=1;index_seconds_=std::chrono::duration<double>(PreparedClock::now()-start).count();});
 return *xy_;
}
Json::Value PreparedObservationContext::diagnostics() const {
 // Called by the owner only after the source workers and terminal fitting end.
 Json::Value report;report["enabled"]=true;report["raw_rows"]=Json::UInt64(rows_);
 report["validated_rows_once"]=Json::UInt64(2*rows_);report["validation_seconds"]=validation_seconds_;
 report["region_calls"]=Json::UInt64(region_calls.load());report["loft_calls"]=Json::UInt64(loft_calls.load());
 report["xy_index_builds"]=Json::UInt64(index_builds_);report["xy_index_build_seconds"]=index_seconds_;
 report["reused_collect_calls"]=Json::UInt64(reused_collect_calls.load());report["reused_collect_rows"]=Json::UInt64(reused_collect_rows.load());
 report["index_rows_and_traversal_changed"]=false;report["point_or_grid_cap"]=Json::nullValue;
 return report;
}
} // namespace tgs
