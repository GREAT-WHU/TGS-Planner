#pragma once
#include "tgs/geometry.hpp"
#include <jsoncpp/json/json.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

namespace tgs {
inline std::string gapHex(const std::string& bytes) {
  static const char digits[]="0123456789abcdef";
  std::string hex;hex.reserve(2*bytes.size());
  for(unsigned char c:bytes){hex.push_back(digits[c>>4]);hex.push_back(digits[c&15]);}
  return hex;
}
inline Geometry gapAreaOnly(const Geometry& input) {
  if(input.type()==GEOS_POLYGON || input.type()==GEOS_MULTIPOLYGON)return input;
  return Geometry::unite(input.parts(GEOS_POLYGON));
}
inline double gapAreaDifference(const Geometry& left,const Geometry& right,double grid) {
  // Fixed-precision overlay can return collapsed contact lines along with
  // polygons. An area-enclosure check is explicitly a 2D set calculation.
  return gapAreaOnly(left).difference(gapAreaOnly(right),grid).area();
}

// Keep the original floating overlay. Retry only a topology failure, with
// signed-set enclosures checked against BOTH original operands. This is not a
// gap-size/coverage relaxation and does not discard a failed source region.
inline Geometry gapProposalDifference(const Geometry& left,const Geometry& right,Json::Value& audit) {
  try {return left.difference(right);}
  catch(const std::runtime_error& error) {
    if(std::string(error.what()).find("TopologyException")==std::string::npos)throw;
    // A nearly self-touching input may itself fail the strict validity test.
    // Do not silently discard it: the same enclosure checks below must bound
    // every accepted correction, including this exceptional case.
    const bool left_valid=left.valid(),right_valid=right.valid();
    if(const char* capture=std::getenv("TGS_GAP_FAILURE_CAPTURE")) {
      Json::Value failure;failure["original_failure"]=error.what();
      failure["left_valid"]=left_valid;failure["right_valid"]=right_valid;
      failure["left_wkb_hex"]=gapHex(left.wkb());failure["right_wkb_hex"]=gapHex(right.wkb());
      std::ofstream file(capture);file<<failure<<'\n';
      if(!file)throw std::runtime_error("Cannot preserve gap failure operands");
    }
    const double grid=1e-9,envelope=5e-9;
    // Closing can return a polygon whose shell and a hole touch at almost
    // identical coordinates. Zero-distance buffering regularizes its area;
    // makeValid is unsuitable here because an exterior hole can become a new
    // island. The enclosure is
    // still computed from the ORIGINAL operands, never these repaired copies.
    // The proposal is a 2D area. Precision overlay rejects collections that
    // also contain zero-area contact lines; discard those only in this checked
    // exceptional retry, never from the normal planning-domain operation.
    const auto lhs=gapAreaOnly(left_valid?left:left.buffer(0));
    const auto rhs=gapAreaOnly(right_valid?right:right.buffer(0));
    auto repaired=lhs.difference(rhs,grid);
    auto outer=gapAreaOnly(left.buffer(envelope)).difference(gapAreaOnly(right.buffer(-envelope)),grid);
    auto inner=gapAreaOnly(left.buffer(-envelope)).difference(gapAreaOnly(right.buffer(envelope)),grid);
    const double outside=gapAreaDifference(repaired,outer,grid);
    const double missing=gapAreaDifference(inner,repaired,grid);
    const double uncertainty=std::max(0.,outer.area()-inner.area());
    const double bound=8*envelope*(left.length()+right.length())+1e-10;
    audit["original_failure"]=error.what();
    audit["left_valid"]=left_valid;audit["right_valid"]=right_valid;
    audit["precision_m"]=grid;audit["envelope_error_bound_m"]=envelope;
    audit["outside_outer_envelope_m2"]=outside;audit["missing_inner_envelope_m2"]=missing;
    audit["uncertainty_area_m2"]=uncertainty;audit["area_error_bound_m2"]=bound;
    audit["repaired_valid"]=repaired.valid();
    if(!repaired.valid() || outside>1e-12 || missing>1e-12 || uncertainty>bound) {
      Json::StreamWriterBuilder writer;writer["indentation"]="";
      throw std::runtime_error("Gap proposal difference repair exceeds signed-set error bounds: "+Json::writeString(writer,audit));
    }
    audit["left_wkb_hex"]=gapHex(left.wkb());audit["right_wkb_hex"]=gapHex(right.wkb());
    audit["repaired_wkb_hex"]=gapHex(repaired.wkb());
    return repaired;
  }
}
} // namespace tgs
