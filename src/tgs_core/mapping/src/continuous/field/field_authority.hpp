#pragma once
#include "observed_models.hpp"
#include <cstdint>
#include <memory>
namespace trajectory_surface {
struct FieldContext {tgs::Point plane{{0,0,0}};double minimum_height=0,maximum_height=0;std::size_t original_component=tgs::observed_models::no_id;};
struct FieldAuthorityStats {std::size_t contexts=0,context_samples=0,candidate_components=0,contextual_components=0,components_without_original_support=0,nearest_queries=0,components_with_local_ground_evidence=0,measured_contact_queries=0,ungrounded_context_pairs_rejected=0,sample_tests=0,common_predicate_evaluations=0,common_predicate_reuses=0;double vertices_seconds=0,raw_shape_seconds=0,ground_role_seconds=0,measured_contact_seconds=0,numeric_query_seconds=0;};
// Only initially admitted measured domains and valid recorded core patches
// become contexts. Contextual admissions never enter this fixed index.
class FieldAuthority {
 public:
  FieldAuthority(const tgs::observed_models::Catalog&,const std::vector<tgs::observed_models::CorePatch>&,const tgs::Cloud&,const tgs::Cloud&,std::size_t raw_rows,const std::vector<unsigned char>* verified_ground_seeds=nullptr);
  ~FieldAuthority();
  std::size_t contextForComponent(std::size_t component);
  bool compatibleCell(std::size_t context,const tgs::Point& original_plane,std::int64_t x,std::int64_t y,double resolution)const;
  const FieldAuthorityStats& statistics()const;
 private:struct Impl;std::unique_ptr<Impl> impl_;
};
}
