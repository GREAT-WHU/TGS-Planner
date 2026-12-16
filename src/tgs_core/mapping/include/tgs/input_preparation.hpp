#pragma once
#include "tgs/core.hpp"
namespace tgs {
struct GroundPrior {
  Cloud points;
  std::vector<bool> used_fallback;
  size_t measured = 0, normal_candidates = 0;
};
// Measured-height estimator for trajectory-guided surface mapping.
GroundPrior prepareGroundPrior(const Cloud& raw, const Cloud& trajectory, double fallback = .396,
                               int threads = 2);
// Preserve every ordered RAW row; append only distinct, RAW-supported ground rows.
Cloud composeTerrainObservations(const Cloud& terrain, const Cloud& ground,
                                 size_t* verified_ground_rows = nullptr);
}  // namespace tgs
