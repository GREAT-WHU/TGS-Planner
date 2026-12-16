#pragma once
#include "tgs/core.hpp"
#include <cstddef>
#include <vector>
namespace trajectory_surface {
struct VerifiedGroundEvidence {
  tgs::Cloud model_normals;
  std::vector<std::size_t> seed_rows;
  std::size_t verified_input_rows=0, matched_raw_prefix_rows=0, repaired_normal_rows=0;
};
// Reproduce the old global-floor evidence contract. Auxiliary returns first
// need original RAW within .15m; only support rows within 1e-6m of those actual
// verified returns are ground seeds. The .15m bound is NOT a seed dilation.
// Walk fitting keeps its original normals; the returned normals are only for
// independent measured-model discovery.
VerifiedGroundEvidence prepareVerifiedGroundEvidence(
    const tgs::Cloud& raw,const tgs::Cloud& auxiliary_ground,
    const tgs::Cloud& support,const tgs::Cloud& original_normals,int threads);
}
