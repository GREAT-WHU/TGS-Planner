#pragma once
#include "surface_types.hpp"
#include <filesystem>
namespace unified_surface {
void saveModel(const std::filesystem::path&,const SurfaceModel&,const TriangleMesh&);
void verifySaved(const std::filesystem::path&,const TriangleMesh&);
}
