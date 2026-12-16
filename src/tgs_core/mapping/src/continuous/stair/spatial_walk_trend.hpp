#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace trajectory_surface { namespace spatial_trend {
using Point=std::array<double,3>;
struct Estimate {Point gradient{{0,0,0}};double z=0,walk_z=0;unsigned samples=0;bool fitted=false;};
inline double median(std::vector<double> values){
  const auto middle=values.begin()+values.size()/2;std::nth_element(values.begin(),middle,values.end());
  return values.size()%2?*middle:.5*(*middle+*std::max_element(values.begin(),middle));
}

// At most seven spatial samples and 21 scalar secants. Every original pose
// and finite XY patch remains available to mapping; no pose thinning occurs.
inline Estimate estimate(const std::vector<Point>& path,const std::vector<double>& arc,
                         const std::vector<std::size_t>& breaks,std::size_t interval,
                         double target,double resolution,const Point& measured){
  Estimate out;out.gradient=measured;
  const auto block=breaks.at(interval);
  const std::size_t first=std::lower_bound(breaks.begin(),breaks.end(),block)-breaks.begin();
  const std::size_t last=std::upper_bound(breaks.begin(),breaks.end(),block)-breaks.begin()-1;
  auto at=[&](double s){
    s=std::max(arc[first],std::min(arc[last],s));
    auto it=std::lower_bound(arc.begin()+first,arc.begin()+last+1,s);
    const auto b=std::size_t(it-arc.begin());
    if(b<=first)return path[first];if(b>last)return path[last];
    const auto a=b-1;const double span=arc[b]-arc[a];
    const double t=span>1e-12?(s-arc[a])/span:0.;Point p;
    for(int k=0;k<3;++k)p[k]=path[a][k]+t*(path[b][k]-path[a][k]);return p;
  };
  const auto centre=at(target);out.z=out.walk_z=centre[2];
  struct Sample {double s;Point point;};std::vector<Sample> samples;samples.reserve(7);
  for(int k=-3;k<=3;++k){const double s=std::max(arc[first],std::min(arc[last],target+k*resolution));
    if(samples.empty()||s-samples.back().s>1e-9)samples.push_back({s,at(s)});}
  out.samples=samples.size();std::vector<double> slopes;
  for(std::size_t i=0;i<samples.size();++i)for(std::size_t j=i+1;j<samples.size();++j){
    const double ds=samples[j].s-samples[i].s;
    if(ds>=2*resolution-1e-9)slopes.push_back((samples[j].point[2]-samples[i].point[2])/ds);
  }
  if(slopes.empty())return out;
  const auto a=at(target-2*resolution),b=at(target+2*resolution);
  const double length=std::hypot(b[0]-a[0],b[1]-a[1]);if(length<resolution)return out;
  const double ux=(b[0]-a[0])/length,uy=(b[1]-a[1])/length;
  const double along=median(slopes),cross=-uy*measured[0]+ux*measured[1];
  out.gradient={{along*ux-cross*uy,along*uy+cross*ux,0}};
  std::vector<double> heights;heights.reserve(samples.size());
  for(const auto& p:samples)heights.push_back(p.point[2]-along*(p.s-target));
  out.z=median(heights);out.fitted=true;return out;
}
}} // namespace trajectory_surface::spatial_trend
