#pragma once
#include "measured_branch_cluster.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>
namespace trajectory_surface {
// Inputs are actual immutable measured planes in stable original-source order.
// Geometry is selected once from original RAW, before fit attribution. A member
// can never refresh the anchor or grant its successor additional height range.
struct FixedMeasuredSample {std::size_t row;unified_surface::Point point,normal;};
struct FixedMeasuredAnchor {
 std::size_t candidate=0;std::vector<std::size_t> members;
 std::vector<std::size_t> common_rows,own_rows,independent_rows;
 std::size_t band_support=0;double median_absolute_residual=-1;
};
struct NoncarryingMeasuredAlternative {std::size_t candidate=0,anchor=0;};
struct FixedMeasuredResolution {
 std::vector<FixedMeasuredAnchor> anchors;
 std::vector<NoncarryingMeasuredAlternative> alternatives;
 std::vector<std::size_t> unsupported_XY_only;
};
inline bool fixedMeasuredCompatible(const unified_surface::Point&a,const unified_surface::Point&b,
 std::int64_t x,std::int64_t y,double r){
 const auto ah=planeCellHeights(a,x,y,r),bh=planeCellHeights(b,x,y,r);
 const bool wide=std::hypot(a[0]-b[0],a[1]-b[1])<=.15;
 if(std::abs(ah.centre-bh.centre)>(wide?.10:.055))return false;
 for(int k=0;k<4;++k)if(std::abs(ah.corners[k]-bh.corners[k])>(wide?.12:.08))return false;
 return true;
}
inline FixedMeasuredResolution resolveFixedMeasuredAnchors(const std::vector<unified_surface::Point>&planes,
 const std::vector<FixedMeasuredSample>&samples,std::int64_t x,std::int64_t y,double r,
 const std::vector<unsigned char>&traceable_without_local_RAW={}){
 FixedMeasuredResolution out;if(planes.empty())return out;
 const std::size_t count=planes.size(),rows=samples.size();
 if(!traceable_without_local_RAW.empty()&&traceable_without_local_RAW.size()!=count)throw std::invalid_argument("Unaligned original measurement eligibility");
 std::vector<std::vector<double>> residual(count,std::vector<double>(rows));
 std::vector<std::vector<unsigned char>> own(count,std::vector<unsigned char>(rows)),compatible(count,std::vector<unsigned char>(count));
 struct Score{int category=2;double median=INFINITY;std::size_t support=0;std::vector<std::size_t> common;};
 std::vector<Score>scores(count);
 for(std::size_t i=0;i<count;++i){const auto&p=planes[i];const double pl=std::sqrt(1+p[0]*p[0]+p[1]*p[1]);
  for(std::size_t j=0;j<rows;++j){const auto&s=samples[j];const auto&q=s.point;const auto&n=s.normal;
   residual[i][j]=std::abs(q[2]-((p[0]*q[0]+p[1]*q[1])+p[2]));
   const double nl=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
   own[i][j]=residual[i][j]<=.065&&std::abs(n[2])>=.8&&nl>0&&std::abs(-p[0]*n[0]-p[1]*n[1]+n[2])>=.94*nl*pl;
  }
  for(std::size_t j=0;j<count;++j)compatible[i][j]=fixedMeasuredCompatible(p,planes[j],x,y,r);
 }
 for(std::size_t i=0;i<count;++i){auto&score=scores[i];std::vector<double>errors;
  for(std::size_t j=0;j<rows;++j){if(std::abs(samples[j].normal[2])<.8)continue;bool common=false;
   for(std::size_t k=0;k<count;++k)if(compatible[i][k]&&residual[k][j]<=.065){common=true;break;}
   if(common){score.common.push_back(j);errors.push_back(residual[i][j]);score.support+=residual[i][j]<=.065;}
  }
  if(!errors.empty()){auto m=errors.begin()+errors.size()/2;std::nth_element(errors.begin(),m,errors.end());score.median=errors.size()%2?*m:.5*(*m+*std::max_element(errors.begin(),m));}
  score.category=std::find(own[i].begin(),own[i].end(),1)!=own[i].end()?0:(!score.common.empty()?1:2);
 }
 std::vector<std::size_t>order(count);std::iota(order.begin(),order.end(),0);
 std::sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b){const auto&u=scores[a];const auto&v=scores[b];
  if(u.category!=v.category)return u.category<v.category;if(u.median!=v.median)return u.median<v.median;
  if(u.support!=v.support)return u.support>v.support;return a<b;});
 auto independent=[&](std::size_t a,std::size_t b){bool any_a=false,any_b=false;
  for(std::size_t j=0;j<rows;++j){any_a=any_a||own[a][j];any_b=any_b||own[b][j];if(own[a][j]&&own[b][j])return false;}
  if(!any_a||!any_b)return false;
  const auto ah=planeCellHeights(planes[a],x,y,r),bh=planeCellHeights(planes[b],x,y,r);bool above=true,below=true;
  for(int k=0;k<4;++k){const double d=ah.corners[k]-bh.corners[k];above=above&&d>.065;below=below&&d<-.065;}
  return above||below;
 };
 std::vector<unsigned char>assigned(count),explained(rows);
 for(auto i:order){if(assigned[i])continue;
  // A catalog plane has independent global original measurement provenance.
  // A recorded patch without local aligned RAW supplies finite execution XY,
  // never an independent height merely from a sensor/trajectory Z reference.
  if(!traceable_without_local_RAW.empty()&&!traceable_without_local_RAW[i]&&std::find(own[i].begin(),own[i].end(),1)==own[i].end())continue;
  std::vector<std::size_t>new_rows,own_rows;
  for(std::size_t j=0;j<rows;++j)if(own[i][j]){own_rows.push_back(samples[j].row);if(!explained[j])new_rows.push_back(samples[j].row);}
  if(!out.anchors.empty()&&!own_rows.empty()&&new_rows.empty()){
   // This fit has no independent original measurement left. Keep its complete
   // source identity as noncarrying evidence; do not invent another layer.
   std::size_t target=0,best=0;for(std::size_t a=0;a<out.anchors.size();++a){std::size_t shared=0;
    for(std::size_t j=0;j<rows;++j)shared+=own[i][j]&&own[out.anchors[a].candidate][j];if(shared>best){best=shared;target=a;}}
   out.alternatives.push_back({i,target});assigned[i]=1;continue;
  }
  FixedMeasuredAnchor anchor;anchor.candidate=i;anchor.own_rows=std::move(own_rows);anchor.independent_rows=std::move(new_rows);
  const auto&score=scores[i];anchor.band_support=score.support;anchor.median_absolute_residual=score.common.empty()?-1:score.median;
  for(auto j:score.common)anchor.common_rows.push_back(samples[j].row);
  for(auto j:order)if(!assigned[j]&&compatible[i][j]&&(j==i||!independent(i,j))){assigned[j]=1;anchor.members.push_back(j);}
  if(anchor.members.empty()||std::find(anchor.members.begin(),anchor.members.end(),i)==anchor.members.end())throw std::logic_error("Fixed measured anchor lost its actual source");
  out.anchors.push_back(std::move(anchor));for(std::size_t j=0;j<rows;++j)explained[j]=explained[j]||own[i][j];
 }
 for(std::size_t i=0;i<count;++i)if(!assigned[i])out.unsupported_XY_only.push_back(i);
 return out;
}
} // namespace trajectory_surface
