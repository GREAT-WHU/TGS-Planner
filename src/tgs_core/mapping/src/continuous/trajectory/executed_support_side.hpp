// Positive, RAW-backed executed support is independent of visibility inferred
// from arbitrary poses of an accumulated cloud. Resolve a conflict only in
// the original finite cell and executed corridor, never for the whole plane.
void preserveMeasuredExecutedSides(SiteIndex&index,const Columns&columns,
 const std::vector<Point>&raw,const std::vector<Point>&normals,std::size_t original_rows,
 const std::vector<Point>&authority,const Config&cfg,std::vector<unsigned char>&admitted,
 Json::Value&report){
 const double spacing=std::max(.5,cfg.resolution),padding=cfg.robot_half_width+cfg.resolution;
 struct Segment{Point a,b;double d2;std::size_t interval;};std::vector<Segment>segments;
 std::unordered_map<XY,std::vector<std::size_t>,Hash>buckets;
 for(std::size_t i=1;i<authority.size();++i){const auto&a=authority[i-1],&b=authority[i];const double dx=b[0]-a[0],dy=b[1]-a[1],d2=dx*dx+dy*dy;
  if(std::sqrt(d2)>cfg.trajectory_max_segment||(d2<1e-12&&std::abs(b[2]-a[2])>cfg.max_step))continue;
  const auto id=segments.size();segments.push_back({a,b,d2,i-1});
  for(I x=coordinate(std::min(a[0],b[0])-padding,spacing);x<=coordinate(std::max(a[0],b[0])+padding,spacing);++x)
   for(I y=coordinate(std::min(a[1],b[1])-padding,spacing);y<=coordinate(std::max(a[1],b[1])+padding,spacing);++y)buckets[{x,y}].push_back(id);
 }
 std::size_t kept=0;
 for(std::size_t i=0;i<index.sites.size();++i){auto&site=index.sites[i];if(admitted[i]||!(site.evidence&unified_surface::TrajectorySupport))continue;
  std::size_t own=0;for(const auto&row:site.raw_support)own+=(row[1]&2)!=0;if(own<6)continue;
  const double x=(site.xy.x+.5)*cfg.resolution,y=(site.xy.y+.5)*cfg.resolution;
  auto bucket=buckets.find({coordinate(x,spacing),coordinate(y,spacing)});if(bucket==buckets.end())continue;
  std::size_t interval=absent;double best=INFINITY;
  for(auto id:bucket->second){const auto&s=segments[id];const double dx=s.b[0]-s.a[0],dy=s.b[1]-s.a[1];
   const double t=s.d2>1e-12?std::max(0.,std::min(1.,((x-s.a[0])*dx+(y-s.a[1])*dy)/s.d2)):0.;
   const double px=s.a[0]+t*dx,py=s.a[1]+t*dy,d=(px-x)*(px-x)+(py-y)*(py-y);
   if(d>cfg.robot_half_width*cfg.robot_half_width||std::abs(height(site.plane,px,py)-(s.a[2]+t*(s.b[2]-s.a[2])))>cfg.support_band)continue;
   if(d<best){best=d;interval=s.interval;}
  }
  if(interval==absent)continue;std::size_t witness=absent;
  if(!hasOriginalRAWSupport(site.xy,site.plane,columns,raw,normals,original_rows,&witness))continue;
  admitted[i]=1;site.executed_side_evidence=true;++kept;
  Json::Value proof;proof["original_site"]=Json::UInt64(i);proof["x"]=Json::Int64(site.xy.x);proof["y"]=Json::Int64(site.xy.y);
  proof["authority_interval"]=Json::UInt64(interval);proof["original_RAW_witness"]=Json::UInt64(witness);proof["original_own_ground_rows"]=Json::UInt64(own);
  for(double q:site.plane)proof["original_measured_plane"].append(q);for(double q:raw[witness])proof["RAW_xyz"].append(q);
  report["measured_execution_side_conflicts"].append(proof);
 }
 report["measured_execution_side_conflicts_preserved"]=Json::UInt64(kept);
 report["positive_contact_scope"]="Original finite cells, trajectory support flag, six own original RAW ground rows, original normal/plane certificate, same RAW-associated executed branch within original support band and robot half-width";
 report["whole_underside_components_exempted"]=false;report["sensor_height_offset_used_by_conflict_certificate"]=false;
}
