#include "tgs/core.hpp"
#include <cmath>

namespace tgs {
bool finite(const Point& point) {
  for (const double coordinate : point)
    if (!std::isfinite(coordinate)) return false;
  return true;
}
}  // namespace tgs
