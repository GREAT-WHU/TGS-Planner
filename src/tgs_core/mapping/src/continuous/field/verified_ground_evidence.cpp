#include "verified_ground_evidence.hpp"
#include "tgs/mapping.hpp"
#include "tgs/geometry.hpp"
#include "spatial.hpp"
#include <cmath>
#include <stdexcept>
namespace trajectory_surface {
VerifiedGroundEvidence prepareVerifiedGroundEvidence(
    const tgs::Cloud& raw,const tgs::Cloud& auxiliary_ground,
    const tgs::Cloud& support,const tgs::Cloud& original_normals,int threads) {
  if(raw.empty()||support.size()!=original_normals.size()||support.size()<raw.size()||threads<1||threads>64)
    throw std::invalid_argument("Verified ground needs aligned complete evidence");
  if(!std::equal(raw.begin(),raw.end(),support.begin()))
    throw std::invalid_argument("Verified ground requires ordered original RAW prefix");
  VerifiedGroundEvidence result;result.model_normals=original_normals;
  if(auxiliary_ground.empty())return result;
  tgs::Cloud verified;verified.reserve(auxiliary_ground.size());
  { tgs::XYZIndex observed(raw);
    for(const auto& p:auxiliary_ground) {
      const auto j=observed.nearestWithin(p,.15);
      if(j!=std::size_t(-1)&&tgs::distance3(p,raw[j])<=.15)verified.push_back(p);
    }
  }
  result.verified_input_rows=verified.size();
  if(verified.empty())return result;
  const tgs::XYZIndex ground(verified);
  const auto normals=tgs::estimateHybridNormals(verified,.15,32,threads);
  std::vector<unsigned char> dense(verified.size(),0),seed(support.size(),0),repaired(support.size(),0);
#pragma omp parallel for num_threads(threads) schedule(static)
  for(std::size_t i=0;i<verified.size();++i)dense[i]=ground.radiusAtLeast(verified[i],.15,6);
#pragma omp parallel for num_threads(threads) schedule(static)
  for(std::size_t i=0;i<support.size();++i) {
    const auto j=ground.nearestWithin(support[i],1e-6);
    if(j==std::size_t(-1)||tgs::distance3(support[i],verified[j])>1e-6)continue;
    seed[i]=1;
    if(dense[j]&&std::abs(normals[j][2])>=.75) {result.model_normals[i]=normals[j];repaired[i]=1;}
  }
  for(std::size_t i=0;i<support.size();++i) {
    if(seed[i]) {result.seed_rows.push_back(i);result.matched_raw_prefix_rows+=i<raw.size();}
    result.repaired_normal_rows+=repaired[i];
  }
  return result;
}
}
