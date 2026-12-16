#pragma once
#include "candidate_index.hpp"
#include "tgs/source_mapping.hpp"
#include "prepared_observations.hpp"
#include <chrono>
#include <cstdlib>
#include <memory>
#include <set>
#include <string>
namespace tgs {
// Same set order and first-observation identity as std::set<array<double,2>>,
// stored contiguously. Stable ordering preserves +0/-0 from the first duplicate.
class StableXYRows {
 using XY=std::array<double,2>;
 std::vector<XY> values_;bool finalized_=false;
 void finalize(){if(finalized_)return;std::stable_sort(values_.begin(),values_.end());values_.erase(std::unique(values_.begin(),values_.end()),values_.end());finalized_=true;}
 public:
 void insert(const XY& p){if(finalized_)throw std::logic_error("Insert after XY finalization");values_.push_back(p);}
 size_t size(){finalize();return values_.size();}
 std::vector<XY>::const_iterator begin(){finalize();return values_.begin();}
 std::vector<XY>::const_iterator end(){finalize();return values_.end();}
};
// Explicitly owned for one immutable support/normal pair, shared across growth
// and refit. It only supplies conservative original-row candidates. Old normal,
// height, Delaunay, finite-boundary and priority predicates still run unchanged.
class SurfaceEvidenceContext {
 const Cloud *raw_,*normals_;const Point *raw_data_,*normal_data_;size_t size_,expected_;
 std::unique_ptr<AffineCandidateIndex> height_index_;
 size_t calls_=0,candidates_=0,scans_=0;double build_seconds_=0;
 public:
 SurfaceEvidenceContext(const Cloud& raw,const Cloud& normals,size_t expected):raw_(&raw),normals_(&normals),raw_data_(raw.data()),normal_data_(normals.data()),size_(raw.size()),expected_(expected){if(raw.size()!=normals.size())throw std::invalid_argument("Unaligned shared surface evidence");}
 std::vector<size_t> rows(const Cloud& raw,const Cloud& normals,const Point& plane,double band){
  if(&raw!=raw_||&normals!=normals_||raw.data()!=raw_data_||normals.data()!=normal_data_||raw.size()!=size_||normals.size()!=size_)throw std::invalid_argument("Shared surface evidence pair changed");
  ++calls_;scans_+=size_;std::vector<size_t> result;
  if(expected_<4){result.resize(size_);std::iota(result.begin(),result.end(),0);}
  else {if(!height_index_){const auto start=std::chrono::steady_clock::now();height_index_.reset(new AffineCandidateIndex(raw));build_seconds_=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();}result=height_index_->candidates({plane,-band,band});}
  candidates_+=result.size();return result;
 }
 Json::Value diagnostics()const{Json::Value j;j["calls"]=Json::UInt64(calls_);j["candidate_rows"]=Json::UInt64(candidates_);j["original_dense_tests"]=Json::UInt64(scans_);j["shared_height_index_builds"]=height_index_?1:0;j["index_build_seconds"]=build_seconds_;j["original_row_order_and_predicates_preserved"]=true;j["global_domain_cropped"]=false;return j;}
};
RegionalReconstruction growObservedSourceEvidence(const Cloud&,const Cloud&,const RegionalReconstruction&,SurfaceEvidenceContext*);
RegionalReconstruction refitObservedFloorsEvidence(const Cloud&,const Cloud&,const RegionalReconstruction&,PreparedObservationContext*,SurfaceEvidenceContext*);
} // namespace tgs
