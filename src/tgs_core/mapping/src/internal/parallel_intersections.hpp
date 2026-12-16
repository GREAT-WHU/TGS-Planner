#pragma once
#include "tgs/geometry.hpp"
#include <atomic>
#include <algorithm>
#include <exception>
#include <future>
#include <memory>

namespace tgs {
struct HeightClipInput {Geometry domain;Point plane;bool empty=false;};
// Independent exact overlays with private GEOS contexts. Input/output order,
// every original operation and empty operand are preserved. Serialize doubles
// losslessly, join ALL workers, then hand geometries back to the serial union.
inline std::vector<Geometry> intersectHeightOrdered(const Geometry& domain,const Point& plane,
    const std::vector<HeightClipInput>& inputs,size_t workers,double tolerance,bool* used_parallel=nullptr) {
  if(used_parallel)*used_parallel=false;
  size_t jobs=0;for(const auto& input:inputs)if(!input.empty && input.domain.floatingXY())++jobs;
  std::vector<Geometry> output;output.reserve(inputs.size());
  if(workers<=1 || jobs<12 || !domain.floatingXY()) {
    for(const auto& input:inputs) {
      if(input.empty)output.emplace_back();
      else output.push_back(domain.intersection(input.domain).heightCompatible(plane,input.plane,tolerance));
    }
    return output;
  }
  const auto source=domain.wkb();
  std::vector<std::string> serialized(inputs.size());
  std::vector<size_t> rows;
  std::vector<std::unique_ptr<Geometry>> ready(inputs.size());
  std::vector<std::exception_ptr> errors(inputs.size());
  for(size_t k=0;k<inputs.size();++k)if(!inputs[k].empty) {
    // WKB carries coordinates and SRID, but not the precision model. Never
    // marshal fixed-precision or non-XY inputs through a floating XY copy.
    if(inputs[k].domain.floatingXY()) {serialized[k]=inputs[k].domain.wkb();rows.push_back(k);}
    else try {ready[k].reset(new Geometry(domain.intersection(inputs[k].domain).heightCompatible(plane,inputs[k].plane,tolerance)));}
         catch(...) {errors[k]=std::current_exception();}
  }
  std::atomic<size_t> next{0};
  std::vector<std::future<void>> futures;
  if(used_parallel)*used_parallel=true;
  for(size_t k=0;k<std::min(workers,jobs);++k)futures.push_back(std::async(std::launch::async,[&] {
    const auto local_domain=Geometry::wkb(source);
    for(size_t row=next.fetch_add(1);row<rows.size();row=next.fetch_add(1)) {
      const size_t id=rows[row];
      try {
        const auto other=Geometry::wkb(serialized[id]);
        ready[id].reset(new Geometry(local_domain.intersection(other).heightCompatible(plane,inputs[id].plane,tolerance)));
      }catch(...) {errors[id]=std::current_exception();}
    }
  }));
  for(auto& future:futures)future.get();
  for(size_t k=0;k<inputs.size();++k) {
    if(errors[k])std::rethrow_exception(errors[k]);
    if(ready[k])output.push_back(std::move(*ready[k]));else output.emplace_back();
  }
  return output;
}
}
