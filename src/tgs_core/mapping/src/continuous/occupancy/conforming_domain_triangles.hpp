#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace trajectory_surface { namespace domain_diagonals {
using XY=std::array<double,2>;
inline long double orient(const XY&a,const XY&b,const XY&c){
 return (static_cast<long double>(b[0])-a[0])*(static_cast<long double>(c[1])-a[1])-
        (static_cast<long double>(b[1])-a[1])*(static_cast<long double>(c[0])-a[0]);
}
template<class Triangle> long double altitude(const Triangle&t){
 long double longest=0;for(int e=0;e<3;++e){const long double x=static_cast<long double>(t[e][0])-t[(e+1)%3][0];
  const long double y=static_cast<long double>(t[e][1])-t[(e+1)%3][1];longest=std::max(longest,std::sqrt(x*x+y*y));}
 return longest>0?std::abs(orient(t[0],t[1],t[2]))/longest:0;
}
// Constrained Delaunay optimizes angles, and may prefer a diagonal whose
// third vertex is <1 representation quantum off that diagonal. Flip ONLY a
// shared INTERNAL edge of a strictly convex pair when both replacement
// triangles have a strictly greater minimum altitude. Boundary edges and
// every original XY coordinate are retained; the exact polygon union stays
// the same. No snapping, coverage removal, or new physical gap fill occurs.
template<class Triangles> std::size_t condition(Triangles&triangles){
 constexpr long double quantum=0x1p-30L;std::size_t count=0;bool changed=true;
 while(changed){changed=false;
  for(std::size_t i=0;i<triangles.size()&&!changed;++i){
   if(altitude(triangles[i])>=quantum)continue;
   for(std::size_t j=0;j<triangles.size()&&!changed;++j){if(i==j)continue;
    std::vector<XY> shared;const XY *p=nullptr,*q=nullptr;
    for(const auto&a:triangles[i]){bool found=false;for(const auto&b:triangles[j])found=found||a==b;
     if(found)shared.push_back(a);else p=&a;}
    if(shared.size()!=2||!p)continue;
    for(const auto&b:triangles[j])if(b!=shared[0]&&b!=shared[1])q=&b;
    if(!q)continue;const auto&a=shared[0];const auto&b=shared[1];
    const auto s=orient(a,b,*p),t=orient(a,b,*q),u=orient(*p,*q,a),v=orient(*p,*q,b);
    if(!((s>0&&t<0)||(s<0&&t>0))||!((u>0&&v<0)||(u<0&&v>0)))continue;
    auto first=triangles[i],second=triangles[j];first={*p,*q,a};second={*q,*p,b};
    const auto before=std::min(altitude(triangles[i]),altitude(triangles[j]));
    const auto after=std::min(altitude(first),altitude(second));
    if(!(after>before))continue;
    // Preserve each source triangle's winding convention.
    if(orient(first[0],first[1],first[2])*orient(triangles[i][0],triangles[i][1],triangles[i][2])<0)std::swap(first[1],first[2]);
    if(orient(second[0],second[1],second[2])*orient(triangles[j][0],triangles[j][1],triangles[j][2])<0)std::swap(second[1],second[2]);
    triangles[i]=first;triangles[j]=second;++count;changed=true;
   }
  }
 }
 return count;
}
}} // namespace trajectory_surface::domain_diagonals
