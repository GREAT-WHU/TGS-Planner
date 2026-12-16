#pragma once
#include "tgs/core.hpp"
#include <string>
#include <cstdint>
namespace tgs {
struct NumericArray {
  std::vector<size_t> shape;
  std::string dtype;
  std::vector<unsigned char> bytes;
  std::vector<double> doubles() const;
};
NumericArray readNpy(const std::string& path);
NumericArray readNpz(const std::string& path, const std::string& key);
void writeNpy(const std::string& path, const Cloud& values);
void writeSurfaceMesh(const std::string& path, const std::vector<Triangle>& triangles,
                      const std::vector<int>& owners, bool allow_empty = false);
std::vector<Triangle> readSurfaceMesh(const std::string& path, bool allow_empty = false);
Cloud readTrajectory(const std::string& path, const std::string& format, double pose_height);
}  // namespace tgs
