#pragma once
// A local spatial consensus repairs isolated ground-association switches.
// Corrections require actual near-horizontal PCD witnesses at the new height.
inline void stabilizeMeasuredTrace(tgs::Cloud&path,tgs::Cloud&gradients,const tgs::Cloud&raw,
 const tgs::Cloud&normals,const tgs::XYIndex&tree,Json::Value&report){
 if(path.size()<3)return;const auto original=path;std::vector<double>arc(path.size(),0);
 for(size_t i=1;i<path.size();++i)arc[i]=arc[i-1]+std::hypot(path[i][0]-path[i-1][0],path[i][1]-path[i-1][1]);
 size_t corrected=0;double maximum=0;
 for(size_t i=0;i<path.size();++i){std::vector<size_t>ids;
  for(int k=-3;k<=3;++k){const double target=arc[i]+k*.15;if(target<arc.front()||target>arc.back())continue;
   auto it=std::lower_bound(arc.begin(),arc.end(),target);size_t j=std::min(size_t(it-arc.begin()),path.size()-1);
   if(j&&std::abs(arc[j-1]-target)<std::abs(arc[j]-target))--j;if(ids.empty()||ids.back()!=j)ids.push_back(j);}
  if(ids.size()<4)continue;std::vector<double>slopes;
  for(size_t a=0;a<ids.size();++a)for(size_t b=a+1;b<ids.size();++b){const auto u=ids[a],v=ids[b];const double d=arc[v]-arc[u];if(d>=.20)slopes.push_back((original[v][2]-original[u][2])/d);}
  if(slopes.empty())continue;// Constrained regression: a short staircase window can have a large
  // secant because of quantized treads. Project its slope onto the existing
  // admissible range instead of disabling the association repair altogether.
  // Original local PCD witnesses are still required for every height change.
  const double slope=std::max(-.85,std::min(.85,quantile(slopes,.5)));
  std::vector<double>predictions;for(auto j:ids)predictions.push_back(original[j][2]-slope*(arc[j]-arc[i]));const double z=quantile(predictions,.5);
  if(std::abs(z-original[i][2])<=.10)continue;tgs::Cloud support;
  for(auto row:tree.radius(original[i],.30))if(std::abs(normals[row][2])>=.55&&std::abs(raw[row][2]-z)<=.09)support.push_back(raw[row]);
  if(support.size()<3)continue;const double measured=medianZ(support);path[i][2]=measured;gradients[i]={{NAN,NAN,0}};
  ++corrected;maximum=std::max(maximum,std::abs(measured-original[i][2]));
 }
 // A stair flight is represented as a continuous support ramp. Integrate
 // in distance, not frame count, and keep every correction within 0.10 m of
 // the selected observed height and 0.14 m of original horizontal returns.
 const auto corrected_trace=path;size_t ramped=0;double ramp_maximum=0;
 auto at=[&](double target){target=std::max(arc.front(),std::min(arc.back(),target));auto it=std::lower_bound(arc.begin(),arc.end(),target);size_t b=it-arc.begin();
  if(!b)return corrected_trace[0][2];if(b>=arc.size())return corrected_trace.back()[2];const size_t a=b-1;const double d=arc[b]-arc[a];
  const double t=d>1e-12?(target-arc[a])/d:0.;return corrected_trace[a][2]*(1-t)+corrected_trace[b][2]*t;};
 for(size_t i=0;i<path.size();++i){double z=0,w=0;for(int k=-2;k<=2;++k){const double weight=3-std::abs(k);z+=weight*at(arc[i]+k*.10);w+=weight;}z/=w;
  const double shift=std::abs(z-corrected_trace[i][2]);if(shift> .10||shift<1e-4)continue;size_t supported=0;
  for(auto row:tree.radius(corrected_trace[i],.30))if(std::abs(normals[row][2])>=.55&&std::abs(raw[row][2]-z)<=.14)++supported;
  if(supported<3)continue;path[i][2]=z;gradients[i]={{NAN,NAN,0}};++ramped;ramp_maximum=std::max(ramp_maximum,shift);
 }
 report["distance_based_stair_ramp_poses"]=Json::UInt64(ramped);report["maximum_bounded_ramp_shift_m"]=ramp_maximum;
 report["spatial_measured_association_repairs"]=Json::UInt64(corrected);report["maximum_measured_association_repair_m"]=maximum;
 report["association_repair_uses_sensor_Z"]=false;
 report["stair_regression_slope_constrained_not_discarded"]=true;
}
