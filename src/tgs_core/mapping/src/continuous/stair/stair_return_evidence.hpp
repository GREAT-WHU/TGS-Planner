#pragma once
// Temporary classification evidence only. These bins never create a surface,
// replace a measured anchor, enlarge an XY domain or join navigation layers.
struct StairReturnEvidence {
 struct Key {I x,y,z;bool operator==(const Key&b)const{return x==b.x&&y==b.y&&z==b.z;}};
 struct KeyHash {std::size_t operator()(const Key&k)const{return mix(U(k.x))^(mix(U(k.y))<<1)^(mix(U(k.z))>>1);}};
 struct Node {Key key;Point sum{{0,0,0}};U count=0,parent=0;bool seed=false;};
 std::vector<unsigned char> ground;
 std::vector<double> branch_z;
 std::unordered_map<Key,double,KeyHash> accepted_voxels;
 Json::Value report;
 StairReturnEvidence(const unified_surface::EvidenceInput&input,const PathIndex&path,double resolution,double max_step){
  ground.assign(input.raw.size(),0);branch_z.assign(input.raw.size(),NAN);
  if(input.legacy_raw_normals.size()!=input.raw.size()){report["available"]=false;return;}
  const double vertical=.06;std::unordered_map<Key,U,KeyHash>index;std::vector<Node>nodes;std::vector<U>owner(input.raw.size(),absent);
  // Independent horizontal returns in the executed centre are fixed evidence
  // for the tread height at each longitudinal station. A neighbouring upper
  // tread cannot authorize an unrelated box top at this station merely because
  // both belong to one connected component. No smoothed path height is used
  // as the fine-scale height target here.
  struct Core {double arc,z;};std::unordered_map<I,std::vector<Core>>core;
  U core_count=0;
  for(U row=0;row<input.raw.size();++row){const auto&q=input.raw[row];
   if(std::abs(input.legacy_raw_normals[row][2])<.55)continue;
   const auto near=path.match(q[0],q[1],q[2],.45,.18);
   if(!near.found||near.grade<.20||near.grade>1.20)continue;
   core[coordinate(near.arc,resolution)].push_back({near.arc,q[2]});++core_count;
  }
  auto sameTread=[&](const PathMatch&near,double z){
   const I home=coordinate(near.arc,resolution);U support=0;
   for(int delta=-1;delta<=1;++delta){I bin;if(!shifted(home,delta,bin))continue;auto found=core.find(bin);if(found==core.end())continue;
    for(const auto&w:found->second)if(std::abs(w.arc-near.arc)<=.10&&std::abs(w.z-z)<=.08)if(++support>=3)return true;
   }return false;
  };
  U candidates=0,station_rejected=0;
  for(U row=0;row<input.raw.size();++row){const auto&q=input.raw[row];
   if(std::abs(input.legacy_raw_normals[row][2])<.55)continue;
   const auto near=path.match(q[0],q[1],q[2],.45,.75);
   if(!near.found||near.grade<.20||near.grade>1.20)continue;
   if(!sameTread(near,q[2])){++station_rejected;continue;}
   const Key key{coordinate(q[0],resolution),coordinate(q[1],resolution),coordinate(q[2],vertical)};
   auto found=index.emplace(key,nodes.size());if(found.second){Node n;n.key=key;n.parent=nodes.size();nodes.push_back(n);}
   const U id=found.first->second;auto&n=nodes[id];for(int k=0;k<3;++k)n.sum[k]+=q[k];++n.count;
   n.seed=n.seed||(near.squared<=.16*.16&&std::abs(q[2]-near.z)<=.10);
   owner[row]=id;branch_z[row]=near.z;++candidates;
  }
  auto root=[&](U a){while(nodes[a].parent!=a){nodes[a].parent=nodes[nodes[a].parent].parent;a=nodes[a].parent;}return a;};
  for(auto&n:nodes)for(auto&v:n.sum)v/=n.count;
  const int zb=int(std::ceil(max_step/vertical))+1;U edges=0;
  for(U a=0;a<nodes.size();++a){const auto&A=nodes[a];
   for(int dx=-1;dx<=1;++dx)for(int dy=-1;dy<=1;++dy){if(dx==0&&dy==0)continue;
    I x,y;if(!shifted(A.key.x,dx,x)||!shifted(A.key.y,dy,y))continue;
    for(int dz=-zb;dz<=zb;++dz){I z;if(!shifted(A.key.z,dz,z))continue;auto found=index.find({x,y,z});if(found==index.end()||found->second<=a)continue;
     const U b=found->second;const auto&B=nodes[b];
     if(std::abs(A.sum[2]-B.sum[2])>max_step||std::hypot(A.sum[0]-B.sum[0],A.sum[1]-B.sum[1])>1.8*resolution)continue;
     const U ra=root(a),rb=root(b);if(ra!=rb)nodes[std::max(ra,rb)].parent=std::min(ra,rb);++edges;
    }
   }
  }
  struct Group {U nodes=0;bool seed=false;double x0=INFINITY,y0=INFINITY,x1=-INFINITY,y1=-INFINITY;};
  std::vector<Group>groups(nodes.size());
  for(U i=0;i<nodes.size();++i){auto&g=groups[root(i)];const auto&n=nodes[i];++g.nodes;g.seed=g.seed||n.seed;g.x0=std::min(g.x0,n.sum[0]);g.x1=std::max(g.x1,n.sum[0]);g.y0=std::min(g.y0,n.sum[1]);g.y1=std::max(g.y1,n.sum[1]);}
  U accepted=0,components=0,risers=0;
  for(const auto&g:groups)components+=g.seed&&g.nodes>=12&&std::max(g.x1-g.x0,g.y1-g.y0)>=.60&&std::min(g.x1-g.x0,g.y1-g.y0)>=.20;
  for(U row=0;row<owner.size();++row)if(owner[row]!=absent){const auto&g=groups[root(owner[row])];
   if(g.seed&&g.nodes>=12&&std::max(g.x1-g.x0,g.y1-g.y0)>=.60&&std::min(g.x1-g.x0,g.y1-g.y0)>=.20){ground[row]=1;++accepted;}}
  // A riser is explained only BETWEEN two original horizontal-support
  // witnesses of the same measured component. Newly explained riser points
  // never become witnesses and cannot propagate up a wall.
  for(U row=0;row<input.raw.size();++row){if(ground[row])continue;const auto&q=input.raw[row];
   const auto near=path.match(q[0],q[1],q[2],.45,.75);if(!near.found||near.grade<.20||near.grade>1.20)continue;
   const Key home{coordinate(q[0],resolution),coordinate(q[1],resolution),coordinate(q[2],vertical)};
   std::vector<U>low,high;
   for(int dx=-2;dx<=2;++dx)for(int dy=-2;dy<=2;++dy)for(int dz=-zb;dz<=zb;++dz){
    I x,y,z;if(!shifted(home.x,dx,x)||!shifted(home.y,dy,y)||!shifted(home.z,dz,z))continue;
    const auto found=index.find({x,y,z});if(found==index.end())continue;const U id=found->second;const auto&n=nodes[id];const auto&g=groups[root(id)];
    if(!g.seed||g.nodes<12||std::max(g.x1-g.x0,g.y1-g.y0)<.60||std::min(g.x1-g.x0,g.y1-g.y0)<.20)continue;
    if(std::hypot(q[0]-n.sum[0],q[1]-n.sum[1])>.20||std::abs(q[2]-n.sum[2])>max_step)continue;
    if(n.sum[2]<=q[2]+.035)low.push_back(id);if(n.sum[2]>=q[2]-.035)high.push_back(id);
   }
   bool explained=false;
   for(U a:low){for(U b:high){const auto&A=nodes[a].sum;const auto&B=nodes[b].sum;const double rise=B[2]-A[2];
     if(root(a)!=root(b)||rise<.06||rise>max_step)continue;
     const double dx=B[0]-A[0],dy=B[1]-A[1],den=dx*dx+dy*dy;
     const double t=den>1e-12?std::max(0.,std::min(1.,((q[0]-A[0])*dx+(q[1]-A[1])*dy)/den)):0;
     if(std::hypot(q[0]-A[0]-t*dx,q[1]-A[1]-t*dy)<=.08){explained=true;break;}
    }if(explained)break;}
   if(explained){ground[row]=1;branch_z[row]=near.z;++risers;}
  }
  for(U row=0;row<input.raw.size();++row){
   if(!ground[row])continue;
   const auto&q=input.raw[row];
   const Key vk{coordinate(q[0],resolution),coordinate(q[1],resolution),coordinate(q[2],vertical)};
   accepted_voxels.emplace(vk,branch_z[row]);
  }
  report["available"]=true;report["candidate_original_returns"]=Json::UInt64(candidates);report["accepted_original_returns"]=Json::UInt64(accepted);
  report["evidence_bins"]=Json::UInt64(nodes.size());report["accepted_components"]=Json::UInt64(components);report["local_step_edges"]=Json::UInt64(edges);
  report["bracketed_original_riser_returns"]=Json::UInt64(risers);report["new_risers_propagate_evidence"]=false;
  report["fixed_centre_horizontal_witnesses"]=Json::UInt64(core_count);report["horizontal_returns_rejected_without_same_station_support"]=Json::UInt64(station_rejected);
  report["fine_height_authority"]="original central PCD tread returns at the same path station; not the smoothed ground trace";
  report["normal_source"]="reused original PCD normals computed during ground construction";
  report["scope"]="measured connected stair evidence only; original finite geometry, label radius and body band unchanged";
 }
 bool explains(U row,double local_ground,double band)const{return row<ground.size()&&ground[row]&&std::abs(local_ground-branch_z[row])<=band;}
 bool explainsPoint(const Point& q,double local_ground,double band,double resolution)const{
  if(accepted_voxels.empty())return false;
  const double vertical=.06;
  const Key home{coordinate(q[0],resolution),coordinate(q[1],resolution),coordinate(q[2],vertical)};
  for(int dz=-1;dz<=1;++dz){
   I z;
   if(!shifted(home.z,dz,z))continue;
   const auto found=accepted_voxels.find({home.x,home.y,z});
   if(found!=accepted_voxels.end()&&std::abs(local_ground-found->second)<=band)return true;
  }
  return false;
 }
};
