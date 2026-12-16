#pragma once
#include "spatial.hpp"
#include <algorithm>
#include <cmath>
#include <vector>
namespace tgs {
// A conservative candidate set only. The caller still executes the unchanged
// nearest-path, hypot, height and normal predicates in original RAW row order.
inline std::vector<size_t> recordedPathCandidates(const XYIndex& raw_index,
    size_t raw_rows,const Cloud& path){
 std::vector<unsigned char> selected(raw_rows,0);std::vector<size_t> result;
 double radius=1.;for(int k=0;k<16;++k)radius=std::nextafter(radius,INFINITY);
 for(const auto& p:path){Point lo{std::nextafter(p[0]-radius,-INFINITY),std::nextafter(p[1]-radius,-INFINITY),0};
  Point hi{std::nextafter(p[0]+radius,INFINITY),std::nextafter(p[1]+radius,INFINITY),0};
  for(auto row:raw_index.box(lo,hi))if(!selected[row]){selected[row]=1;result.push_back(row);}
 }
 std::sort(result.begin(),result.end());return result;
}
} // namespace tgs
