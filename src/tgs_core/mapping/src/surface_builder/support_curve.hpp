#include <iostream>
#pragma once
#include "surface_types.hpp"
#include "tgs/mapping.hpp"
#include <json/json.h>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <stdexcept>

// Local, single-flight experiment. Its XY chart must be an ordered flight,
// not an entire building or a folded/returning trajectory. Raw observations
// set all fitted heights; sensor height is only a soft branch-selection cue.
namespace stair_curve {
using unified_surface::Point;
using Key=std::pair<long,long>;
inline double median(std::vector<double> v){
 if(v.empty())throw std::runtime_error("No measured height");
 auto m=v.begin()+v.size()/2;std::nth_element(v.begin(),m,v.end());
 return v.size()%2?*m:.5*(*m+*std::max_element(v.begin(),m));
}
struct Chart {
 Point origin{},along{},across{};
 std::vector<double> s,z,tilt,tangent,observed;
 std::vector<unsigned char> valid;
 std::vector<double> tread_base_z,tread_base_tangent,tread_center_u;

 struct ExecutionBridge {double first,last,z0,z1,m0,m1,t0,t1;std::vector<double>shape_s,shape_z;};
 std::vector<ExecutionBridge> execution_bridges;
 const ExecutionBridge* executionBridge(double x)const{
  auto at=std::upper_bound(execution_bridges.begin(),execution_bridges.end(),x,
    [](double value,const ExecutionBridge&b){return value<b.first;});
  if(at==execution_bridges.begin())return nullptr;--at;
  return x>at->first&&x<at->last?&*at:nullptr;
 }
 std::size_t bindExecutedGaps(const std::vector<Point>&poses,const unified_surface::Config&cfg){
  if(!execution_bridges.empty())throw std::logic_error("Execution bridges already bound");
  for(std::size_t first=0;first<valid.size();){
   if(valid[first]){++first;continue;}
   std::size_t after=first;while(after<valid.size()&&!valid[after])++after;
   if(first==0||after==valid.size()){first=after;continue;}
   const auto a=first-1,b=after;const double span=s[b]-s[a];first=after;
   if(span<=cfg.max_gap_span||span>cfg.trajectory_max_segment)continue;
   if(std::abs(observed[b]-observed[a])>cfg.max_step+.85*span)continue;
   std::size_t inside=0;bool continuous=true;
   for(std::size_t k=0;k<poses.size();++k){const double q=coordinate(poses[k]);
    inside+=q>s[a]&&q<s[b];
    if(k){const double previous=coordinate(poses[k-1]);
     if(std::min(q,previous)<=s[b]&&std::max(q,previous)>=s[a]&&
        std::hypot(poses[k][0]-poses[k-1][0],poses[k][1]-poses[k-1][1])>cfg.trajectory_max_segment)continuous=false;}
   }
   if(!continuous||inside<2)continue;
   std::vector<std::pair<double,double>>sensor;
   for(const auto&p:poses)sensor.push_back({coordinate(p),p[2]});
   std::sort(sensor.begin(),sensor.end());
   // Relative vertical shape is a weak bounded cue. Its unknown constant
   // mount height cancels; absolute heights remain the two RAW modes.
   auto sensorAt=[&](double x){
    auto at=std::lower_bound(sensor.begin(),sensor.end(),std::make_pair(x,-double(INFINITY)));
    if(at==sensor.begin())return at->second;if(at==sensor.end())return sensor.back().second;
    const auto&lo=*(at-1);const auto&hi=*at;const double u=(x-lo.first)/std::max(1e-12,hi.first-lo.first);
    return (1-u)*lo.second+u*hi.second;
   };
   const double sensor_left=sensorAt(this->s[a]),sensor_right=sensorAt(this->s[b]);
   const double slope=(observed[b]-observed[a])/span;
   auto tangent=[&](double value){return slope>=0?std::max(0.,std::min(3*slope,value)):
                                                    std::min(0.,std::max(3*slope,value));};
   double ma=tangent(this->tangent[a]),mb=tangent(this->tangent[b]);
   if(slope!=0){const double norm=std::hypot(ma/slope,mb/slope);if(norm>3){ma*=3/norm;mb*=3/norm;}}
   execution_bridges.push_back({s[a],s[b],observed[a],observed[b],ma,mb,tilt[a],tilt[b]});
   auto&bridge=execution_bridges.back();
   std::vector<double>knots{bridge.first,bridge.last};
   for(const auto&p:sensor)if(p.first>bridge.first&&p.first<bridge.last)knots.push_back(p.first);
   std::sort(knots.begin(),knots.end());knots.erase(std::unique(knots.begin(),knots.end()),knots.end());
   for(double x:knots){const double u=(x-bridge.first)/span;
    const double reference=(1-u)*sensor_left+u*sensor_right;
    const double shape=std::max(-cfg.corner_spread,std::min(cfg.corner_spread,sensorAt(x)-reference));
    bridge.shape_s.push_back(x);bridge.shape_z.push_back(shape);
   }

   std::cerr<<"MEASURED_EXECUTION_BRIDGE "<<s[a]<<' '<<s[b]<<' '<<observed[a]<<' '<<observed[b]<<' '<<z[a]<<' '<<z[b]<<'\n';
  }
  return execution_bridges.size();
 }

 double coordinate(const Point&p)const{return (p[0]-origin[0])*along[0]+(p[1]-origin[1])*along[1];}
 double lateral(const Point&p)const{return (p[0]-origin[0])*across[0]+(p[1]-origin[1])*across[1];}
 size_t interval(double x)const{
  auto it=std::upper_bound(s.begin(),s.end(),x);
  return std::min(s.size()-2,it==s.begin()?size_t(0):size_t(it-s.begin()-1));
 }
 bool supported(double x)const{
  if(s.size()<2||x<s.front()||x>s.back())return false;
  const size_t j=interval(x);return (valid[j]&&valid[j+1])||executionBridge(x);
 }
 double height(const Point&p)const{
  const double x=coordinate(p),u=lateral(p);
  if(const auto*b=executionBridge(x)){
   const double d=b->last-b->first,t=(x-b->first)/d;
   auto at=std::upper_bound(b->shape_s.begin(),b->shape_s.end(),x);
   const auto j=std::min(b->shape_s.size()-2,at==b->shape_s.begin()?std::size_t(0):std::size_t(at-b->shape_s.begin()-1));
   const double q=(x-b->shape_s[j])/std::max(1e-12,b->shape_s[j+1]-b->shape_s[j]);
   const double shape=(1-q)*b->shape_z[j]+q*b->shape_z[j+1];
   return (1-t)*b->z0+t*b->z1+shape+u*((1-t)*b->t0+t*b->t1);
  }
  const size_t j=interval(x);
  const double d=s[j+1]-s[j],t=std::max(0.,std::min(1.,(x-s[j])/d));
  const double h=(2*t*t*t-3*t*t+1)*z[j]+(t*t*t-2*t*t+t)*d*tangent[j]
                +(-2*t*t*t+3*t*t)*z[j+1]+(t*t*t-t*t)*d*tangent[j+1];
  double value=h;
  if(!tread_base_z.empty()){
   const double base=(2*t*t*t-3*t*t+1)*tread_base_z[j]+(t*t*t-2*t*t+t)*d*tread_base_tangent[j]
    +(-2*t*t*t+3*t*t)*tread_base_z[j+1]+(t*t*t-t*t)*d*tread_base_tangent[j+1];
   const double centre_u=(1-t)*tread_center_u[j]+t*tread_center_u[j+1];
   const double distance=std::abs(u-centre_u);
   const double fade=std::max(0.,std::min(1.,(.35-distance)/.175));
   const double weight=fade*fade*(3-2*fade);
   value=base+weight*(h-base);
  }
  return value+((1-t)*tilt[j]+t*tilt[j+1])*u;
 }
};
struct Result {
 unified_surface::SurfaceModel model;
 std::vector<Point> path,normals;
 std::vector<std::array<double,4>> profile;
 std::vector<std::array<std::uint64_t,2>> sources; // cell, original input row
 Json::Value report;
 Chart chart;
};
inline std::vector<double> regularize(const std::vector<double>&value,const std::vector<double>&weight,double lambda){
 const int n=int(value.size());std::vector<Eigen::Triplet<double>> triplets;Eigen::VectorXd rhs(n);
 for(int i=0;i<n;++i){triplets.emplace_back(i,i,weight[i]+1e-9);rhs[i]=weight[i]*value[i];}
 for(int i=1;i+1<n;++i)for(int a=0;a<3;++a)for(int b=0;b<3;++b)
  triplets.emplace_back(i+a-1,i+b-1,lambda*(a==1?-2:1)*(b==1?-2:1));
 Eigen::SparseMatrix<double> matrix(n,n);matrix.setFromTriplets(triplets.begin(),triplets.end());
 Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(matrix);
 if(solver.info()!=Eigen::Success)throw std::runtime_error("Curve factorization failed");
 Eigen::VectorXd solution=solver.solve(rhs);if(!solution.allFinite())throw std::runtime_error("Nonfinite curve");
 return std::vector<double>(solution.data(),solution.data()+n);
}
inline Result build(const unified_surface::EvidenceInput&input,const unified_surface::Config&cfg,const std::vector<Point>* reused_normals=nullptr){
 using namespace unified_surface;Result out;out.model.config=cfg;auto&c=out.chart;
 if(input.trajectory.size()<2)throw std::runtime_error("Need ordered flight trajectory");
 c.origin=input.trajectory.front();c.along=input.trajectory.back();
 c.along[0]-=c.origin[0];c.along[1]-=c.origin[1];c.along[2]=0;
 const double length=std::hypot(c.along[0],c.along[1]),r=cfg.resolution;
 if(length<.5)throw std::runtime_error("Flight too short for this prototype");
 c.along[0]/=length;c.along[1]/=length;c.across={{-c.along[1],c.along[0],0}};
 std::vector<std::array<double,3>> pose;
 double backward=0,previous=-INFINITY;
 for(const auto&p:input.trajectory){const double s=c.coordinate(p);backward=std::max(backward,previous-s);previous=std::max(previous,s);pose.push_back({s,c.lateral(p),p[2]});}
 if(backward>.50)throw std::runtime_error("Returning trajectory requires multiple charts; no forced single fit");
 std::sort(pose.begin(),pose.end());
 auto pathAt=[&](double x,int k){auto it=std::lower_bound(pose.begin(),pose.end(),std::array<double,3>{{x,-INFINITY,-INFINITY}});
  if(it==pose.begin())return pose.front()[k];if(it==pose.end())return pose.back()[k];
  const auto&a=*(it-1);const auto&b=*it;const double t=(x-a[0])/std::max(1e-12,b[0]-a[0]);return a[k]*(1-t)+b[k]*t;};
 out.normals=reused_normals?*reused_normals:tgs::estimateNormals(input.raw,32,cfg.threads);
 const size_t n=size_t(std::ceil(length/r))+1;c.s.resize(n);c.observed.assign(n,NAN);c.valid.assign(n,0);
 for(size_t i=0;i<n;++i)c.s[i]=length*double(i)/(n-1);
 const double ds=length/(n-1);
 struct Mode{double z,count,score;int previous;};
 std::vector<std::vector<std::pair<double,size_t>>> bins(n);
 for(size_t row=0;row<input.raw.size();++row){const auto&q=input.raw[row];if(std::abs(out.normals[row][2])<.70)continue;
  const double s=c.coordinate(q),u=c.lateral(q);if(s<0||s>length)continue;
  if(std::abs(u-pathAt(s,1))>.30)continue;
  // Broad physical sensor-side gate; no sensor-Z target is fitted.
  const double below=pathAt(s,2)-q[2];if(below<.15||below>1.50)continue;
  const int home=int(std::lround(s/ds));
  for(int j=std::max(0,home-1);j<=std::min(int(n)-1,home+1);++j)
   if(std::abs(s-c.s[j])<=.08)bins[j].push_back({q[2],row});
 }
 std::vector<std::vector<Mode>> modes(n);std::vector<size_t> stations;
 for(size_t i=0;i<n;++i){auto&b=bins[i];std::sort(b.begin(),b.end());
  for(size_t first=0;first<b.size();){size_t last=first+1;while(last<b.size()&&b[last].first-b[last-1].first<=.04)++last;
   if(last-first>=3){std::vector<double>zs;for(size_t k=first;k<last;++k)zs.push_back(b[k].first);
    modes[i].push_back({median(zs),double(last-first),INFINITY,-1});}first=last;
  }if(!modes[i].empty())stations.push_back(i);
 }
 if(stations.size()<4)throw std::runtime_error("Too few original tread observations");
 // Ordered measured mode selection: continuity is local to this flight.
 // Disconnected observation blocks remain disconnected instead of extrapolating.
 size_t blocks=0;
 for(size_t first=0;first<stations.size();){size_t last=first+1;while(last<stations.size()&&c.s[stations[last]]-c.s[stations[last-1]]<=cfg.max_gap_span)++last;
  for(size_t k=first;k<last;++k){const size_t i=stations[k];for(auto&m:modes[i]){
   const double cue=(m.z-(pathAt(c.s[i],2)-cfg.sensor_height))/.30;
   // Only the first measured station selects a vertical branch using the
   // calibrated sensor cue. Reusing sensor Z at every knot biased which side
   // of a tread edge was selected and made a dense/sparse trace change heights.
   const double unary=(k==first?.10*cue*cue:0.)-.02*std::log1p(m.count);
   if(k==first){m.score=unary;continue;}
   const size_t prev=stations[k-1];const double distance=c.s[i]-c.s[prev];
   for(size_t a=0;a<modes[prev].size();++a){const auto&old=modes[prev][a];const double dz=m.z-old.z;
    if(std::abs(dz)>cfg.max_step+.85*distance)continue;
    const double score=old.score+unary+.25*dz*dz/(cfg.max_step*cfg.max_step+distance*distance);
    if(score<m.score){m.score=score;m.previous=int(a);}
   }
  }}
  const auto&end=modes[stations[last-1]];int chosen=int(std::min_element(end.begin(),end.end(),[](const Mode&a,const Mode&b){return a.score<b.score;})-end.begin());
  if(std::isfinite(end[chosen].score)){
   for(size_t k=last;k-->first;){const size_t i=stations[k];const auto&m=modes[i][chosen];c.observed[i]=m.z;c.valid[i]=1;chosen=m.previous;}
   // Missing stations get bounded interpolation, never new measured authority.
   for(size_t k=first;k+1<last;++k){size_t a=stations[k],b=stations[k+1];for(size_t i=a+1;i<b;++i){const double t=double(i-a)/(b-a);c.observed[i]=(1-t)*c.observed[a]+t*c.observed[b];c.valid[i]=1;}}
   ++blocks;
  }
  first=last;
 }
 if(!blocks)throw std::runtime_error("No continuous measured height branch");
 // Fill numerical values outside valid domains only to define the solver;
 // those stations never authorize output geometry.
 for(size_t i=0;i<n;++i)if(!std::isfinite(c.observed[i])){size_t best=n;for(size_t j=0;j<n;++j)if(c.valid[j]&&(best==n||std::abs(double(i)-j)<std::abs(double(i)-best)))best=j;c.observed[i]=c.observed[best];}
 std::vector<double> weights(n);for(size_t i=0;i<n;++i)weights[i]=c.valid[i]?1.:.001;
 c.z=regularize(c.observed,weights,1.0);
 for(size_t i=0;i<n;++i)c.z[i]=std::max(c.observed[i]-.08,std::min(c.observed[i]+.08,c.z[i]));
 c.tangent.assign(n,0);std::vector<double>secants(n-1);
 for(size_t i=0;i+1<n;++i)secants[i]=(c.z[i+1]-c.z[i])/ds;
 c.tangent.front()=secants.front();c.tangent.back()=secants.back();
 for(size_t i=1;i+1<n;++i)if(secants[i-1]*secants[i]>0)c.tangent[i]=2*secants[i-1]*secants[i]/(secants[i-1]+secants[i]);
 c.tilt.assign(n,0);std::vector<double>xx(n,0),xz(n,0);
 // Transverse trend uses measured returns, independently of trajectory Z.
 for(size_t row=0;row<input.raw.size();++row){const auto&q=input.raw[row];if(std::abs(out.normals[row][2])<.70)continue;
  const double s=c.coordinate(q),u=c.lateral(q);if(!c.supported(s))continue;const double delta=q[2]-c.height(q);if(std::abs(delta)>.14)continue;
  const size_t i=std::min(n-1,size_t(std::lround(s/ds)));const double w=1./std::sqrt(1+std::pow(delta/.06,2));xx[i]+=w*u*u;xz[i]+=w*u*delta;
 }
 std::vector<double>tilt(n),tw(n);
 for(size_t i=0;i<n;++i){tilt[i]=xx[i]>.01?std::max(-.25,std::min(.25,xz[i]/xx[i])):0;tw[i]=xx[i]>.01?1.:.01;}
 c.tilt=regularize(tilt,tw,2.0);
 struct Cell{std::vector<size_t>rows;bool inferred=false;};std::map<Key,Cell> cells;
 size_t accepted_returns=0;
 for(size_t row=0;row<input.raw.size();++row){const auto&q=input.raw[row];if(std::abs(out.normals[row][2])<.70||!c.supported(c.coordinate(q)))continue;
  if(std::abs(q[2]-c.height(q))>.14)continue;
  cells[{long(std::floor(q[0]/r)),long(std::floor(q[1]/r))}].rows.push_back(row);++accepted_returns;
 }
 // One bounded completion pass from original measured occupancy, both sides
 // required. It cannot recursively grow, bridge a layer, or run to infinity.
 const auto measured=cells;std::map<long,std::vector<long>>rows,cols;
 for(const auto&e:measured){rows[e.first.first].push_back(e.first.second);cols[e.first.second].push_back(e.first.first);}
 auto fill=[&](auto&lines,bool transpose){for(auto&line:lines){auto&v=line.second;std::sort(v.begin(),v.end());for(size_t j=1;j<v.size();++j){
   if((v[j]-v[j-1]-1)*r>cfg.max_gap_span+1e-12)continue;
   for(long x=v[j-1]+1;x<v[j];++x){Key key=transpose?Key{x,line.first}:Key{line.first,x};Point p{{(key.first+.5)*r,(key.second+.5)*r,0}};
    if(c.supported(c.coordinate(p))&&!cells.count(key))cells[key].inferred=true;
   }
  }}};fill(rows,false);fill(cols,true);
 // Keep only measured-domain components touched by the original ordered XY.
 // This bounds lateral extent without a fixed 0.75m stair-width cut-off.
 std::map<Key,size_t>component;size_t components=0;std::set<size_t>authorized;
 for(const auto&e:cells)if(!component.count(e.first)){std::queue<Key>todo;todo.push(e.first);component[e.first]=components;
  while(!todo.empty()){auto a=todo.front();todo.pop();for(Key d:std::vector<Key>{{1,0},{-1,0},{0,1},{0,-1}}){Key b{a.first+d.first,a.second+d.second};if(cells.count(b)&&!component.count(b)){component[b]=components;todo.push(b);}}}++components;}
 for(const auto&p:input.trajectory){Key k{long(std::floor(p[0]/r)),long(std::floor(p[1]/r))};for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy){auto f=component.find({k.first+dx,k.second+dy});if(f!=component.end())authorized.insert(f->second);}}
 std::map<Key,size_t>vertex,owner;size_t inferred=0;
 for(const auto&e:cells){if(!authorized.count(component.at(e.first)))continue;const auto k=e.first;
  Point centre{{(k.first+.5)*r,(k.second+.5)*r,0}};if(!c.supported(c.coordinate(centre)))continue;
  SurfaceCell cell;cell.x=k.first;cell.y=k.second;cell.reference_valid=true;cell.evidence=e.second.inferred?BoundedCompletion:RawSupport;cell.support_area=r*r;cell.confidence=e.second.inferred?.4:1.;inferred+=e.second.inferred;
  for(unsigned j=0;j<4;++j){Key corner{k.first+int(j&1),k.second+int(j>>1)};auto it=vertex.emplace(corner,out.model.vertices.size());
   if(it.second){Point p{{corner.first*r,corner.second*r,0}};p[2]=c.height(p);out.model.vertices.push_back(p);}cell.vertex[j]=it.first->second;cell.z[j]=out.model.vertices[it.first->second][2];}
  const double gx=((cell.z[1]-cell.z[0])+(cell.z[3]-cell.z[2]))/(2*r),gy=((cell.z[2]-cell.z[0])+(cell.z[3]-cell.z[1]))/(2*r);
  const double middle=(cell.z[0]+cell.z[1]+cell.z[2]+cell.z[3])/4;
  cell.reference_plane={{gx,gy,middle-gx*centre[0]-gy*centre[1]}};
  const size_t id=out.model.cells.size();owner[k]=id;out.model.cells.push_back(cell);
  for(auto row:e.second.rows)out.sources.push_back({id,row});
 }
 for(const auto&e:owner)for(Key d:std::vector<Key>{{1,0},{0,1}}){auto found=owner.find({e.first.first+d.first,e.first.second+d.second});if(found!=owner.end())out.model.links.push_back({e.second,found->second,false});}
 for(auto p:input.trajectory){p[2]=c.height(p);out.path.push_back(p);}
 for(size_t i=0;i<n;++i)out.profile.push_back({c.s[i],c.z[i],c.tilt[i],double(c.valid[i])});
 out.report["measured_height_stations"]=Json::UInt64(stations.size());out.report["observed_height_blocks"]=Json::UInt64(blocks);
 out.report["accepted_original_tread_returns"]=Json::UInt64(accepted_returns);out.report["bounded_completion_cells"]=Json::UInt64(inferred);
 out.report["cells"]=Json::UInt64(out.model.cells.size());out.report["curve_knots"]=Json::UInt64(n);out.report["flight_length_m"]=length;
 out.report["maximum_backward_progress_m"]=backward;out.report["geometry_source"]="joint original-tread height profile and measured transverse trend; monotone cubic evaluation, shared grid vertices";
 out.report["local_trial_only"]=true;out.report["sensor_Z_used_as_fitted_height"]=false;out.report["sensor_Z_used_for_soft_branch_association"]=true;
 out.report["sensor_height_cue_scope"]="first measured station of each disconnected observed block only";
 out.report["new_obstacle_exemptions"]=false;out.report["max_bounded_gap_m"]=cfg.max_gap_span;
 return out;
}
}
