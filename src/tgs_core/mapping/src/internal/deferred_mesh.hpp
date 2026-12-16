#pragma once
#include <cstdlib>
#include <cstring>
namespace tgs {
// Read per call: diagnostic programs can compare both modes in one process.
// Only the explicit value 1 selects a region-evidence producer, never a saved
// navigation map with a fabricated placeholder triangle.
inline bool deferIntermediateMesh() {
  const auto* value=std::getenv("TGS_EVIDENCE_ONLY");
  return value && std::strcmp(value,"1")==0;
}
}
