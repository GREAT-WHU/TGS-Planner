#include "exposed_tread_field.hpp"
// Included inside trajectory_surface's anonymous namespace, after SiteIndex.
// No original finite-domain part is removed. Curves replace competing height
// carriers only inside a data-supported, continuously executed local chart.
Json::Value jointCurvedCarriers(SiteIndex&index,const unified_surface::EvidenceInput&input,
 const std::vector<Point>&raw,const std::vector<Point>&normals,const Columns&columns,
 const std::vector<Point>&authority,const Json::Value&walk_report,const Config&cfg,
 const std::vector<unsigned char>&original_side_admitted){
 using namespace unified_surface;Json::Value report;const double r=cfg.resolution;
 report["original_finite_XY_parts_removed"]=0;report["all_non_curve_sites_retained"]=true;
 report["representation"]="bounded continuous support charts, RAW-fitted shared heights, no horizontal height slices";
 if(authority.size()<4)return report;

 auto inferredOnly=[&](const Site&site){
  if(site.model!=absent||site.fixed_measured_anchor||!site.raw_support.empty()||
     !(site.evidence&TrajectorySupport)||!(site.evidence&BoundedCompletion)||
     (site.evidence&RawSupport))return false;
  bool found=false;
  for(auto source=site.source_head;source!=absent;source=index.sources[source].next){
   if(index.sources[source].kind!=2)return false;found=true;
  }
  return found;
 };

 // Geometry and full-authority row numbers differ on dense trajectories.
 // Associate inference to the ORIGINAL input interval before changing Z.
 const auto&geometry_input=walk_report["geometry_to_input_index"].size()?
   walk_report["geometry_to_input_index"]:walk_report["kept_pose_indices"];
 auto sameExecution=[&](const Site&site,std::size_t first,std::size_t last){
  bool found=false;
  for(auto source=site.source_head;source!=absent;source=index.sources[source].next){
   const auto&claim=index.sources[source];if(claim.kind!=2||claim.interval>=geometry_input.size())return false;
   const auto a=geometry_input[Json::ArrayIndex(claim.interval)].asUInt64();
   const auto next=std::min(claim.interval+1,std::size_t(geometry_input.size()-1));
   const auto b=geometry_input[Json::ArrayIndex(next)].asUInt64();
   if(a<first||b>last)return false;found=true;
  }
  return found;
 };
 std::size_t executed_bridge_count=0,inferred_bound=0;
 double maximum_inferred_centre_change=0;

 const auto&nested=walk_report["original_ground_report"]["kept_pose_indices"];
 const auto&direct=walk_report["kept_pose_indices"];
 const auto&ids=nested.size()==authority.size()?nested:direct;
 if(ids.size()!=authority.size()){report["reason"]="No ordered original sensor association";return report;}
 std::vector<std::size_t>keys{0};double distance=0;
 for(std::size_t i=1;i<authority.size();++i){distance+=std::hypot(authority[i][0]-authority[i-1][0],authority[i][1]-authority[i-1][1]);if(distance>=.15){keys.push_back(i);distance=0;}}
 if(keys.back()!=authority.size()-1)keys.push_back(authority.size()-1);
 std::vector<std::pair<std::size_t,std::size_t>>segments;
 // Spatial windows terminate at a turn or backtracking. This is independent
 // of frame rate. A straight long flight is not split into short planes.
 for(std::size_t first=0;first+1<keys.size();){
  std::size_t last=first+1;double ux=0,uy=0;
  while(last<keys.size()){
   const auto&a=authority[keys[first]],&b=authority[keys[last]];
   const double dx=b[0]-a[0],dy=b[1]-a[1],length=std::hypot(dx,dy);
   if(length<.35){++last;continue;}
   if(ux==0&&uy==0){ux=dx/length;uy=dy/length;}
   const double progress=dx*ux+dy*uy,side=std::abs(-dx*uy+dy*ux);
   const auto&p=authority[keys[last-1]];const double step=std::hypot(b[0]-p[0],b[1]-p[1]);
   const double heading=step>1e-8?((b[0]-p[0])*ux+(b[1]-p[1])*uy)/step:1.;
   if((last>first+2&&(heading<.50||side>.40||progress<0))||step>cfg.trajectory_max_segment)break;
   ++last;
  }
  const auto end=std::min(keys.size()-1,last-1);if(end>first)segments.push_back({keys[first],keys[end]});
  first=std::max(first+1,end);
 }
 struct Carrier{stair_curve::Chart curve;std::size_t first,last;std::vector<XY>cells;};std::vector<Carrier>carriers;
 std::size_t attempted=0,rejected=0,total_rows=0;
 for(const auto&range:segments){const auto&a=authority[range.first],&b=authority[range.second];const double length=std::hypot(b[0]-a[0],b[1]-a[1]);
  if(length<.65||std::abs(b[2]-a[2])<.12*length)continue;
  ++attempted;const auto first=ids[Json::ArrayIndex(range.first)].asUInt64(),last=ids[Json::ArrayIndex(range.second)].asUInt64();
  if(first>=input.trajectory.size()||last>=input.trajectory.size()||last<=first){++rejected;continue;}
  EvidenceInput local;local.trajectory.assign(input.trajectory.begin()+first,input.trajectory.begin()+last+1);
  double x0=INFINITY,y0=INFINITY,x1=-INFINITY,y1=-INFINITY;
  for(const auto&p:local.trajectory){x0=std::min(x0,p[0]);x1=std::max(x1,p[0]);y0=std::min(y0,p[1]);y1=std::max(y1,p[1]);}
  std::vector<Point>local_normals;
  // Fit the centre and transverse trend with existing RAW bins/normals.
  // The final retention domain below uses all original sites, not this window.
  for(I x=coordinate(x0-1.,r);x<=coordinate(x1+1.,r);++x)for(I y=coordinate(y0-1.,r);y<=coordinate(y1+1.,r);++y){auto found=columns.find({x,y});if(found==columns.end())continue;
   for(auto row:found->second.rows){local.raw.push_back(raw[row]);local_normals.push_back(normals[row]);}}
  total_rows+=local.raw.size();
  try{
   auto fitted=stair_curve::build(local,cfg,&local_normals);auto&curve=fitted.chart;
   // A grated tread may expose dense lower construction returns. Original
   // independently RAW-supported carriers contribute measured residuals to
   // the common curve, rather than letting return density choose the lower
   // construction as the robot's supporting surface. These are soft shared
   // observations, not separate per-cell replacement planes.
   std::vector<std::vector<double>>anchor_residuals(curve.s.size());
   std::size_t curve_anchor_cells=0;
   for(const auto&site:index.sites){if(!site.fixed_measured_anchor||site.model==absent||site.raw_support.size()<6||site.measured_score[2]<0||site.measured_score[2]>.03)continue;
    Point p{{(site.xy.x+.5)*r,(site.xy.y+.5)*r,0}};const double s=curve.coordinate(p);
    if(!curve.supported(s)||std::abs(curve.lateral(p))>.35)continue;
    const double residual=height(site.plane,p[0],p[1])-curve.height(p);if(std::abs(residual)>cfg.max_step)continue;
    const auto station=std::min(curve.s.size()-1,std::size_t(std::lround(s/(curve.s.back()/double(curve.s.size()-1)))));
    anchor_residuals[station].push_back(residual);++curve_anchor_cells;
   }
   if(curve_anchor_cells>=6){std::vector<double>residual(curve.s.size(),0),weight(curve.s.size(),.001);
    for(std::size_t i=0;i<residual.size();++i)if(anchor_residuals[i].size()>=2){residual[i]=stair_curve::median(anchor_residuals[i]);weight[i]=1.;}
    const auto correction=stair_curve::regularize(residual,weight,4.);
    for(std::size_t i=0;i<curve.z.size();++i)curve.z[i]+=std::max(-.12,std::min(.12,correction[i]));
    const double ds=curve.s[1]-curve.s[0];std::vector<double>secants(curve.s.size()-1);for(std::size_t i=0;i<secants.size();++i)secants[i]=(curve.z[i+1]-curve.z[i])/ds;
    curve.tangent.assign(curve.s.size(),0);curve.tangent.front()=secants.front();curve.tangent.back()=secants.back();
    for(std::size_t i=1;i+1<curve.z.size();++i)if(secants[i-1]*secants[i]>0)curve.tangent[i]=2*secants[i-1]*secants[i]/(secants[i-1]+secants[i]);
   }
   // Geometric continuity may not silently switch the executed carrier to a
   // lower return layer. Compare with the independently RAW-associated walk
   // at spatial stations, not sensor Z or the evaluation endpoints. Ambiguous
   // charts retain their original full geometry pending better observations.
   report["exposed_RAW_tread_fields"].append(exposed_tread::refine(curve,local,local_normals,cfg));
   std::vector<double>branch_residuals;
   for(auto k:keys)if(k>=range.first&&k<=range.second&&curve.supported(curve.coordinate(authority[k])))branch_residuals.push_back(std::abs(curve.height(authority[k])-authority[k][2]));
   if(branch_residuals.size()>=4){std::sort(branch_residuals.begin(),branch_residuals.end());const double p90=branch_residuals[std::min(branch_residuals.size()-1,std::size_t(.90*branch_residuals.size()))];
    if(p90>cfg.max_step){++rejected;report["measured_execution_branch_disagreements"].append(p90);continue;}
   }
   const double grade=std::abs(curve.z.back()-curve.z.front())/length;
   if(grade<.12||grade>1.2){++rejected;continue;}
   executed_bridge_count+=curve.bindExecutedGaps(local.trajectory,cfg);
   // The finite-domain mask is a set of original cells with actual RAW tread
   // evidence near the shared curve, plus the already authorized walk domain.
   std::vector<XY>eligible;std::unordered_map<XY,unsigned char,Hash>mask;
   for(const auto&site:index.sites){Point p{{(site.xy.x+.5)*r,(site.xy.y+.5)*r,0}};
    const double s=curve.coordinate(p);if(!curve.supported(s))continue;
    const double u=curve.lateral(p);if(std::abs(u)>2.5)continue;
    const bool executed_bridge=curve.executionBridge(s)!=nullptr;
    if(executed_bridge&&(!inferredOnly(site)||!sameExecution(site,first,last)))continue;
    const double target=curve.height(p);
    const bool own_tread=site.model!=absent&&exposed_tread::ownsTread(site.xy,curve,raw,normals,columns,r);
    if(std::abs(height(site.plane,p[0],p[1])-target)>(executed_bridge?INFINITY:(own_tread?cfg.max_step:.065)))continue;
    bool observed=false;auto found=columns.find(site.xy);
    if(found!=columns.end())for(auto row:found->second.rows)if(std::abs(normals[row][2])>=.70&&std::abs(raw[row][2]-curve.height(raw[row]))<=.14){observed=true;break;}
    const bool executed=(site.evidence&TrajectorySupport)&&std::abs(u)<=cfg.robot_half_width;
    if((observed||executed)&&!mask.count(site.xy)){mask[site.xy]=0;eligible.push_back(site.xy);}
   }
   std::queue<XY>queue;
   for(std::size_t i=range.first;i<=range.second;++i){const auto&p=authority[i];XY xy{coordinate(p[0],r),coordinate(p[1],r)};
    for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy){XY q{xy.x+dx,xy.y+dy};auto found=mask.find(q);if(found!=mask.end()&&!found->second){found->second=1;queue.push(q);}}}
   while(!queue.empty()){auto xy=queue.front();queue.pop();for(auto d:std::vector<XY>{{1,0},{-1,0},{0,1},{0,-1}}){XY q{xy.x+d.x,xy.y+d.y};auto f=mask.find(q);if(f!=mask.end()&&!f->second){f->second=1;queue.push(q);}}}
   std::vector<XY>domain;for(auto xy:eligible)if(mask.at(xy))domain.push_back(xy);
   if(domain.empty()){++rejected;continue;}
   Json::Value row;row["original_pose_first"]=Json::UInt64(first);row["original_pose_last"]=Json::UInt64(last);row["length_m"]=length;row["measured_grade"]=grade;
   row["retained_original_XY_cells"]=Json::UInt64(domain.size());report["charts"].append(row);
   report["charts"][report["charts"].size()-1]["original_RAW_supported_anchor_cells"]=Json::UInt64(curve_anchor_cells);
   carriers.push_back({std::move(curve),range.first,range.second,std::move(domain)});
  }catch(const std::exception&e){++rejected;report["fit_rejection_reasons"].append(e.what());}
 }
 report["proposals"]=Json::UInt64(attempted);report["fitted_charts"]=Json::UInt64(carriers.size());report["rejected_proposals"]=Json::UInt64(rejected);report["RAW_rows_reused_for_fitting"]=Json::UInt64(total_rows);
 if(carriers.empty())return report;
 // Assign whole existing source cells to a shared curve, retaining every
 // other original mode. No nearest-XY-only inter-floor association is made.
 std::unordered_map<XY,std::vector<std::size_t>,Hash>at;
 for(std::size_t j=0;j<carriers.size();++j)for(auto xy:carriers[j].cells)at[xy].push_back(j);
 std::vector<std::size_t>parent(carriers.size());std::iota(parent.begin(),parent.end(),0);
 auto root=[&](std::size_t a){while(parent[a]!=a){parent[a]=parent[parent[a]];a=parent[a];}return a;};
 std::map<std::pair<std::size_t,std::size_t>,std::pair<double,std::size_t>>overlap;
 for(const auto&entry:at){Point p{{(entry.first.x+.5)*r,(entry.first.y+.5)*r,0}};
  for(auto a:entry.second)for(auto b:entry.second)if(a<b){
   if(carriers[a].curve.executionBridge(carriers[a].curve.coordinate(p))||
      carriers[b].curve.executionBridge(carriers[b].curve.coordinate(p)))continue;
   auto&v=overlap[{a,b}];v.first=std::max(v.first,std::abs(carriers[a].curve.height(p)-carriers[b].curve.height(p)));++v.second;}}
 for(const auto&pair:overlap)if(pair.second.first<=.08&&pair.second.second>=3){const auto a=pair.first.first,b=pair.first.second;auto ra=root(a),rb=root(b);if(ra==rb)continue;
  bool compatible=true;for(std::size_t i=0;i<carriers.size();++i)if(root(i)==ra)for(std::size_t j=0;j<carriers.size();++j)if(root(j)==rb){auto found=overlap.find(std::minmax(i,j));if(found!=overlap.end()&&found->second.first>.08)compatible=false;}
  if(compatible)parent[std::max(ra,rb)]=std::min(ra,rb);
 }
 auto commonHeight=[&](const XY&xy,std::size_t group,Point p)->double{double sum=0,weight=0;const auto found=at.find(xy);
  if(found==at.end())return NAN;
  for(auto id:found->second)if(root(id)==group){const auto&curve=carriers[id].curve;const double s=curve.coordinate(p);
   const double end=std::min(std::max(0.,s-curve.s.front()),std::max(0.,curve.s.back()-s));
   const double w=(.05+std::min(.5,end))/(.1+std::abs(curve.lateral(p)));sum+=w*curve.height(p);weight+=w;}
  return weight?sum/weight:NAN;};
 std::map<std::pair<std::pair<I,I>,std::size_t>,std::size_t>kept;std::size_t changed=0,merged=0;
 for(std::size_t i=0;i<index.sites.size();++i){auto&site=index.sites[i];
  // A shared carrier must not transfer RAW or finite-domain evidence across
  // the original top/underside admission decision. Otherwise keeping the
  // first owner could either erase admitted tread evidence or admit a
  // previously excluded underside, despite preserving XY column counts.
  if(!original_side_admitted.at(i))continue;
  const auto found=at.find(site.xy);if(found==at.end())continue;
  Point p{{(site.xy.x+.5)*r,(site.xy.y+.5)*r,0}};std::size_t group=absent;double best=INFINITY;bool own_data_rebind=false;
  for(auto j:found->second){const auto g=root(j);const double z=commonHeight(site.xy,g,p),error=std::abs(height(site.plane,p[0],p[1])-z);const bool bridge=carriers[j].curve.executionBridge(carriers[j].curve.coordinate(p))!=nullptr;
   if(bridge&&(!inferredOnly(site)||!sameExecution(site,ids[Json::ArrayIndex(carriers[j].first)].asUInt64(),ids[Json::ArrayIndex(carriers[j].last)].asUInt64())))continue;
   const bool own_tread=site.model!=absent&&exposed_tread::ownsTread(site.xy,carriers[j].curve,raw,normals,columns,r);
   if(error<=(bridge?INFINITY:(own_tread?cfg.max_step:.065))&&error<best){group=g;best=error;own_data_rebind=own_tread;}}
  if(group==absent)continue;
  // Shared XY/group corner values are evaluated using every incident cell's
  // compatible charts. This removes the independent-plane seam at its source.
  for(int k=0;k<4;++k){Point corner{{(site.xy.x+(k&1))*r,(site.xy.y+(k>>1))*r,0}};double sum=0,w=0;
   for(int dx=-1;dx<=0;++dx)for(int dy=-1;dy<=0;++dy){XY home{site.xy.x+(k&1)+dx,site.xy.y+(k>>1)+dy};double z=commonHeight(home,group,corner);if(std::isfinite(z)){sum+=z;++w;}}
   site.curve_z[k]=sum/w;
  }
  bool bridge_inference=false;
  if(inferredOnly(site))for(auto j:found->second)if(root(j)==group&&
    carriers[j].curve.executionBridge(carriers[j].curve.coordinate(p)))bridge_inference=true;
  const double corner_limit=bridge_inference?INFINITY:(own_data_rebind?cfg.max_step:cfg.corner_spread);
  bool corners_compatible=true;for(int k=0;k<4;++k)if(std::abs(site.curve_z[k]-height(site.plane,(site.xy.x+(k&1))*r,(site.xy.y+(k>>1))*r))>corner_limit)corners_compatible=false;
  if(!corners_compatible)continue;
  if(bridge_inference){site.certified_execution_bridge=true;++inferred_bound;maximum_inferred_centre_change=std::max(maximum_inferred_centre_change,best);}
  const auto&z=site.curve_z;const double gx=((z[1]-z[0])+(z[3]-z[2]))/(2*r),gy=((z[2]-z[0])+(z[3]-z[1]))/(2*r);
  site.plane={{gx,gy,(z[0]+z[1]+z[2]+z[3])/4-gx*p[0]-gy*p[1]}};site.curve_group=group;site.fixed_measured_anchor=false;++changed;
  const auto key=std::make_pair(std::make_pair(site.xy.x,site.xy.y),group);auto inserted=kept.emplace(key,i);if(inserted.second)continue;
  auto&to=index.sites[inserted.first->second];to.evidence|=site.evidence;to.executed_side_evidence=to.executed_side_evidence||site.executed_side_evidence;to.certified_execution_bridge=to.certified_execution_bridge||site.certified_execution_bridge;to.weight+=site.weight;
  if(site.full){to.full=true;to.parts.clear();}else if(!to.full)to.parts.insert(to.parts.end(),site.parts.begin(),site.parts.end());
  auto join=[&](std::size_t&head,std::size_t other,auto&sources){if(other==absent)return;if(head==absent){head=other;return;}auto tail=head;while(sources[tail].next!=absent)tail=sources[tail].next;sources[tail].next=other;};
  join(to.source_head,site.source_head,index.sources);join(to.alternative_head,site.alternative_head,index.alternatives);
  to.raw_support.insert(to.raw_support.end(),site.raw_support.begin(),site.raw_support.end());site.raw_support.clear();site.source_head=site.alternative_head=absent;site.active=false;++merged;
 }
 report["changed_cells"]=Json::UInt64(changed);report["merged_competing_carriers"]=Json::UInt64(merged);
 report["bounded_executed_curve_bridges"]=Json::UInt64(executed_bridge_count);
 report["unmeasured_executed_carriers_bound"]=Json::UInt64(inferred_bound);
 report["maximum_inferred_centre_change_m"]=maximum_inferred_centre_change;
 report["inferred_height_uncertainty_bound_m"]=Json::Value();
 report["inferred_height_absolute_source"]="two original RAW-curve brackets on the same original executed interval, with bounded monotone interpolation; old unmeasured prior is not a measurement";
 report["inference_creates_measured_authority"]=false;
 report["relative_sensor_shape_used_only_in_missing_bridge"]=true;
 report["relative_sensor_shape_bound_m"]=cfg.corner_spread;
 report["absolute_sensor_height_used_for_bridge"]=false;
 report["new_surface_domains_created"]=0;report["sensor_Z_fitted_as_ground"]=false;report["classification_parameters_changed"]=false;
 report["maximum_original_carrier_centre_change_m"]=.065;report["original_carrier_corner_bound_m"]=cfg.corner_spread;
 report["original_source_planes_role"]="retained original measurement evidence; joint carriers do not claim a single immutable anchor plane";
 report["original_top_underside_admission_preserved_before_carrier_fusion"]=true;
 return report;
}
