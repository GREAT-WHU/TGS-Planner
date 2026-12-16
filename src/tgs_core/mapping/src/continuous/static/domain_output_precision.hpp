#pragma once
#include "tgs/geometry.hpp"
namespace trajectory_surface {
struct DomainPrecisionStats {std::size_t domains=0, collapsed_domains=0, thin_extensions_removed=0;double symmetric_difference_area_m2=0, area_error_bound_m2=0, maximum_hausdorff_m=0;};
// A single explicit output precision for each finite source-cell polygon.
// The model and RAW provenance stay unchanged. Cell boundaries remain exact;
// holes/filaments below representation precision may collapse and are charged
// to a perimeter-based area displacement certificate, never silently removed.
tgs::Geometry normalizeOutputDomain(const tgs::Geometry&,double x0,double y0,double x1,double y1,DomainPrecisionStats&);
}
