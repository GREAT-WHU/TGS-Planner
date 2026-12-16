// A finite executed chart can contain both a grated tread and its lower
// construction. Select a spatially supported exposed tread mode, then fit
// one continuous residual field. This does not create a new XY domain.
#pragma once

namespace exposed_tread {
struct Sample {double s,u,z;std::size_t row;};

inline bool fit(const std::vector<Sample>&q,std::size_t first,std::size_t last,
                double s,double u,double r,double&z) {
 if(last-first<6)return false;
 Eigen::Matrix3d gram=Eigen::Matrix3d::Zero();Eigen::Vector3d rhs=Eigen::Vector3d::Zero();
 double sx=0,sy=0,sxx=0,syy=0,sxy=0;
 for(auto k=first;k<last;++k){const double x=q[k].s-s,y=q[k].u-u;
  const Eigen::Vector3d a(x,y,1.);gram+=a*a.transpose();rhs+=a*q[k].z;
  sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;}
 const double n=last-first,xx=sxx-sx*sx/n,yy=syy-sy*sy/n,xy=sxy-sx*sy/n;
 const double minimum=.5*(xx+yy-std::hypot(xx-yy,2*xy))/n;
 if(minimum<.01*r*r)return false;
 const auto solver=gram.ldlt();if(solver.info()!=Eigen::Success)return false;
 const Eigen::Vector3d p=solver.solve(rhs);
 if(!p.allFinite()||std::hypot(p[0],p[1])>.85)return false;
 std::vector<double>errors;errors.reserve(last-first);
 for(auto k=first;k<last;++k)errors.push_back(std::abs(q[k].z-p[0]*(q[k].s-s)-p[1]*(q[k].u-u)-p[2]));
 std::sort(errors.begin(),errors.end());
 if(errors[std::min(errors.size()-1,std::size_t(.9*errors.size()))]>.065)return false;
 z=p[2];return true;
}

template<class Curve>
Json::Value refine(Curve&curve,const unified_surface::EvidenceInput&input,
                  const std::vector<Point>&normals,const Config&cfg) {
 Json::Value report;const auto n=curve.s.size();const double r=cfg.resolution;
 std::vector<std::array<double,3>>poses;
 for(const auto&p:input.trajectory)poses.push_back({curve.coordinate(p),curve.lateral(p),p[2]});
 std::sort(poses.begin(),poses.end());
 auto poseAt=[&](double s,int k){auto it=std::lower_bound(poses.begin(),poses.end(),std::array<double,3>{s,-INFINITY,-INFINITY});
  if(it==poses.begin())return it->at(k);if(it==poses.end())return poses.back()[k];
  const auto&a=*(it-1);const auto&b=*it;const double t=(s-a[0])/std::max(1e-12,b[0]-a[0]);return (1-t)*a[k]+t*b[k];};
 std::vector<std::vector<Sample>>bins(n);
 const double ds=curve.s.back()/double(n-1);
 for(std::size_t row=0;row<input.raw.size();++row){const auto&p=input.raw[row];
  if(std::abs(normals[row][2])<.70)continue;
  const double s=curve.coordinate(p),u=curve.lateral(p);
  if(!curve.supported(s)||std::abs(u-poseAt(s,1))>.35)continue;
  const double below=poseAt(s,2)-p[2];if(below<.15||below>1.5)continue;
  if(std::abs(p[2]-curve.height(p))>cfg.max_step)continue;
  const int home=int(std::lround(s/ds));
  for(int j=std::max(0,home-1);j<=std::min(int(n)-1,home+1);++j)
   if(std::abs(s-curve.s[j])<=.08)bins[j].push_back({s,u,p[2],row});
 }
 std::vector<double>residual(n,0),weight(n,1.);std::size_t supported=0,up=0;
 for(std::size_t i=0;i<n;++i){if(!curve.valid[i])continue;
  auto&q=bins[i];std::sort(q.begin(),q.end(),[](const auto&a,const auto&b){return a.z<b.z;});
  double highest=-INFINITY;const double u=poseAt(curve.s[i],1);
  Point p{{curve.origin[0]+curve.s[i]*curve.along[0]+u*curve.across[0],
           curve.origin[1]+curve.s[i]*curve.along[1]+u*curve.across[1],0}};
  for(std::size_t first=0;first<q.size();){auto last=first+1;
   while(last<q.size()&&q[last].z-q[last-1].z<=.04&&q[last].z-q[first].z<=2*.065)++last;
   double z;if(fit(q,first,last,curve.s[i],u,r,z)&&std::abs(z-curve.height(p))<=cfg.max_step)
    highest=std::max(highest,z);first=last;
  }
  if(std::isfinite(highest)){residual[i]=highest-curve.height(p);weight[i]=4.;++supported;up+=residual[i]>.025;}
 }
 report["supported_stations"]=Json::UInt64(supported);report["raised_stations"]=Json::UInt64(up);
 if(supported<4){report["applied"]=false;return report;}
 curve.tread_base_z=curve.z;curve.tread_base_tangent=curve.tangent;
 curve.tread_center_u.resize(n);for(std::size_t i=0;i<n;++i)curve.tread_center_u[i]=poseAt(curve.s[i],1);
 const auto correction=stair_curve::regularize(residual,weight,1.);
 double maximum=0;
 for(std::size_t i=0;i<n;++i){const double d=std::max(-cfg.max_step,std::min(cfg.max_step,correction[i]));
  if(curve.valid[i])curve.z[i]+=d;maximum=std::max(maximum,std::abs(d));}
 std::vector<double>secants(n-1);for(std::size_t i=0;i+1<n;++i)secants[i]=(curve.z[i+1]-curve.z[i])/ds;
 curve.tangent.assign(n,0);curve.tangent.front()=secants.front();curve.tangent.back()=secants.back();
 for(std::size_t i=1;i+1<n;++i)if(secants[i-1]*secants[i]>0)
  curve.tangent[i]=2*secants[i-1]*secants[i]/(secants[i-1]+secants[i]);
 report["applied"]=true;report["maximum_correction_m"]=maximum;
 report["height_source"]="original finite horizontal RAW tread modes; trajectory supplies ordering and XY corridor only";
 return report;
}

template<class Curve>
bool ownsTread(const XY&xy,const Curve&curve,const std::vector<Point>&raw,
               const std::vector<Point>&normals,const Columns&columns,double r) {
 const auto f=columns.find(xy);if(f==columns.end())return false;
 std::vector<Sample>q;
 for(auto row:f->second.rows)if(std::abs(normals[row][2])>=.70&&
  std::abs(raw[row][2]-curve.height(raw[row]))<=.065)
   q.push_back({raw[row][0],raw[row][1],raw[row][2],row});
 double z;return fit(q,0,q.size(),(xy.x+.5)*r,(xy.y+.5)*r,r,z);
}
} // namespace exposed_tread
