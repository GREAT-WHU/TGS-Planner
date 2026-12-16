#pragma once
#include <array>
#include <deque>
#include <vector>

namespace tgs {
using Point = std::array<double, 3>;
using Cloud = std::vector<Point>;
using Triangle = std::array<Point, 3>;
bool finite(const Point& p);

}  // namespace tgs
