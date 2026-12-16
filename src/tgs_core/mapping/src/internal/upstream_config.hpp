#pragma once
#include <cstdlib>
#include <cstring>
#include <stdexcept>
namespace tgs {
inline bool upstreamIndexEnabled() {
  const char* value = std::getenv("TGS_UPSTREAM_MODE");
  if (!value || !std::strcmp(value,"indexed")) return true;
  if (!std::strcmp(value,"reference")) return false;
  throw std::invalid_argument("TGS_UPSTREAM_MODE must be indexed or reference");
}
}  // namespace tgs
