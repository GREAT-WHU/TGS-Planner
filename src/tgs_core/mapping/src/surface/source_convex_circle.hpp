#pragma once
#include "tgs/geometry.hpp"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <exception>
#include <vector>

namespace tgs { namespace source_convex_detail {
// A sufficient certificate only. Cache exact original vertex/edge order; never
// repair, simplify, reorient, snap, or replace the geometry used by GEOS.
struct CircleCertificate {
  struct Edge {double x,y,nx,ny,length;};
  std::vector<Edge> edges;
  enum class Rejection {None,NonXY,TypeOrEmpty,Holes,Invalid,Ring,Ambiguous,Exception};
  Rejection rejection=Rejection::TypeOrEmpty;
  bool usable=false;
  // actual_xy is read from the existing prepared-boundary WKB copy. Fixed
  // precision metadata is allowed: these are the ALREADY-quantized actual
  // vertices used by both original predicates, never ideal input vertices.
  CircleCertificate(const Geometry& g,bool actual_xy) {
    try {
      if(!actual_xy){rejection=Rejection::NonXY;return;}
      if(g.empty() || g.type()!=GEOS_POLYGON)return;
      if(g.interiorRings()){rejection=Rejection::Holes;return;}
      if(!g.valid()){rejection=Rejection::Invalid;return;}
      auto vertices=g.coordinates();rejection=Rejection::Ring;
      if(vertices.size()<4 || vertices.size()>65 || vertices.front()[0]!=vertices.back()[0] || vertices.front()[1]!=vertices.back()[1])return;
      vertices.pop_back();
      for(const auto& p:vertices)if(!std::isfinite(p[0])||!std::isfinite(p[1]))return;
      rejection=Rejection::Ambiguous;int orientation=0;
      // Strict convexity: every other vertex is provably on the same interior
      // side of every edge. Collinear/nearly degenerate cases retain GEOS.
      for(size_t i=0;i<vertices.size();++i){
        const auto& p=vertices[i];const auto& q=vertices[(i+1)%vertices.size()];
        const long double dx=(long double)q[0]-p[0],dy=(long double)q[1]-p[1];
        for(size_t j=0;j<vertices.size();++j){if(j==i || j==(i+1)%vertices.size())continue;
          const long double vx=(long double)vertices[j][0]-p[0],vy=(long double)vertices[j][1]-p[1];
          const long double a=dx*vy,b=dy*vx,cross=a-b;
          const long double scale=1+std::abs(dx)+std::abs(dy)+std::abs(vx)+std::abs(vy);
          const long double guard=256*DBL_EPSILON*scale*scale;
          if(!std::isfinite(cross)||!std::isfinite(guard)||std::abs(cross)<=guard)return;
          const int side=cross>0?1:-1;if(orientation && side!=orientation)return;orientation=side;
        }
        const double ex=q[0]-p[0],ey=q[1]-p[1],length=std::hypot(ex,ey);
        if(!std::isfinite(length)||length<=0)return;
        edges.push_back({p[0],p[1],-orientation*ey/length,orientation*ex/length,length});
      }
      if(!orientation)return;
      usable=true;rejection=Rejection::None;
    }catch(const std::exception&){edges.clear();rejection=Rejection::Exception;}
  }
  // Return only strict inside/outside. Zero means use the unchanged original
  // prepared-boundary-distance plus covers predicate, including tangencies.
  int relation(const Point& centre,double radius)const {
    if(!usable || !std::isfinite(centre[0])||!std::isfinite(centre[1])||!std::isfinite(radius)||radius<0)return 0;
    bool inside=true;
    for(const auto& e:edges){
      const double dx=centre[0]-e.x,dy=centre[1]-e.y;
      const double d=e.nx*dx+e.ny*dy;
      // Conservative absolute error budget for endpoint subtraction, hypot,
      // normal division, products and sum. Large coordinates simply widen the
      // undecided band. Nonfinite arithmetic can never certify a result.
      const double guard=512*DBL_EPSILON*(1+std::abs(centre[0])+std::abs(centre[1])+std::abs(e.x)+std::abs(e.y)+std::abs(dx)+std::abs(dy)+e.length+radius);
      const double threshold=std::nextafter(radius+guard,INFINITY);
      if(!std::isfinite(d)||!std::isfinite(threshold))return 0;
      if(d < -threshold)return -1;
      if(!(d>threshold))inside=false;
    }
    return inside?1:0;
  }
};
} }
