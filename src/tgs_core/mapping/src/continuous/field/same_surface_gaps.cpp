#include "same_surface_gaps.hpp"
#include <map>
#include <set>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace trajectory_surface {
std::vector<FieldCellXY>bracketedSameSurfaceGaps(const std::vector<FieldCellXY>&source,double r,double span){using I=std::int64_t;using Key=std::pair<I,I>;if(!std::isfinite(r)||r<=0||!std::isfinite(span)||span<0)throw std::invalid_argument("Invalid same-surface gap bounds");
 std::map<I,std::vector<I>>rows,columns;std::set<Key>actual,added;for(const auto&p:source){if(!actual.emplace(p.x,p.y).second)continue;rows[p.y].push_back(p.x);columns[p.x].push_back(p.y);}
 const long double bound=std::floor(static_cast<long double>(span)/r+16*std::numeric_limits<double>::epsilon());if(bound>=std::numeric_limits<I>::max())throw std::range_error("Gap span not representable");
 auto collect=[&](auto&lines,bool swap){for(auto&row:lines){auto&values=row.second;std::sort(values.begin(),values.end());for(std::size_t j=1;j<values.size();++j){const long double n=static_cast<long double>(values[j])-values[j-1]-1;if(n<=0||n>bound)continue;
   for(I t=values[j-1]+1;t<values[j];++t){Key p=swap?Key{row.first,t}:Key{t,row.first};if(!actual.count(p))added.insert(p);}}}};
 collect(rows,false);collect(columns,true);std::vector<FieldCellXY>out;out.reserve(added.size());for(const auto&p:added)out.push_back({p.first,p.second});return out;
}
}
