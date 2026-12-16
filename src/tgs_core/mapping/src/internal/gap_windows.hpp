#pragma once
#include "tgs/global_planner.hpp"
#include "spatial.hpp"
#include <cfloat>
#include <cmath>
#include <cstdlib>
namespace tgs {
struct GapWindowStats {
 size_t queries=0,windows=0,rows=0,audited_old_rows=0;
 void add(const GapWindowStats& s){queries+=s.queries;windows+=s.windows;rows+=s.rows;audited_old_rows+=s.audited_old_rows;}
 Json::Value json()const{Json::Value j;j["localized_queries"]=Json::UInt64(queries);j["component_windows"]=Json::UInt64(windows);j["candidate_rows"]=Json::UInt64(rows);j["audited_original_circle_rows"]=Json::UInt64(audited_old_rows);return j;}
};
// The original radius query emits a subset of one fixed parent/left/right KD
// preorder. Store that rank once so a union of local boxes keeps EXACTLY the
// original observation order after removing duplicates and the same circle gate.
class GapObservationWindows {
 const Cloud& raw_;const XYIndex& tree_;std::vector<size_t> rank_,order_;
 public:
 GapObservationWindows(const Cloud& raw,const XYIndex& tree):raw_(raw),tree_(tree),rank_(raw.size()){
  auto order=tree.box({-INFINITY,-INFINITY,0},{INFINITY,INFINITY,0});
  if(order.size()!=raw.size())throw std::runtime_error("Gap query preorder is incomplete");
  for(size_t k=0;k<order.size();++k)rank_[order[k]]=k;
  order_=std::move(order);
 }

 void originalBufferCandidates(const std::vector<std::array<double,4>>& boxes,const Point& centre,double radius,std::vector<size_t>& output,GapWindowStats& stats)const{
   std::vector<size_t> ids;
   for(auto b:boxes){const double pad=1e-7+64*DBL_EPSILON*(1+std::abs(b[0])+std::abs(b[1])+std::abs(b[2])+std::abs(b[3]));
     auto local=tree_.box({b[0]-pad,b[1]-pad,0},{b[2]+pad,b[3]+pad,0});ids.insert(ids.end(),local.begin(),local.end());}
   std::sort(ids.begin(),ids.end(),[&](size_t a,size_t b){return rank_[a]<rank_[b];});ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
   const double r2=radius*radius;
   ids.erase(std::remove_if(ids.begin(),ids.end(),[&](size_t id){const auto& p=raw_[id];double d=0;for(int k=0;k<2;++k)d+=(centre[k]-p[k])*(centre[k]-p[k]);return d>r2;}),ids.end());
   ++stats.queries;stats.windows+=boxes.size();stats.rows+=ids.size();output=std::move(ids);
 }
 private:
 // The preorder has the same balanced subtree sizes as PointIndex::build.
 // Visit every matching node at most once, retaining parent/left/right order.
 void unionRange(size_t offset,size_t count,int axis,
                 const std::vector<std::array<double,4>>& boxes,
                 const std::vector<size_t>& active,size_t depth,
                 std::array<std::vector<size_t>,64>& scratch,
                 const Point& centre,double r2,std::vector<size_t>& output)const {
   if(!count||active.empty())return;
   const size_t id=order_[offset];const auto& q=raw_[id];
   double d=0;for(int k=0;k<2;++k)d+=(centre[k]-q[k])*(centre[k]-q[k]);
   if(!(d>r2))for(auto j:active){const auto& b=boxes[j];
     if(q[0]>=b[0]&&q[0]<=b[2]&&q[1]>=b[1]&&q[1]<=b[3]){output.push_back(id);break;}}
   if(count==1)return; // Leaf: no child scratch slot is needed.
   const size_t left=count/2,right=count-left-1;
   const double delta=centre[axis]-q[axis];
   auto& child=scratch[depth+1];
   if(left&&(delta<=0||delta*delta<=r2)){
     child.clear();for(auto j:active)if(boxes[j][axis]<=q[axis])child.push_back(j);
     unionRange(offset+1,left,(axis+1)%2,boxes,child,depth+1,scratch,centre,r2,output);
   }
   if(right&&(delta>=0||delta*delta<=r2)){
     child.clear();for(auto j:active)if(boxes[j][axis+2]>=q[axis])child.push_back(j);
     unionRange(offset+left+1,right,(axis+1)%2,boxes,child,depth+1,scratch,centre,r2,output);
   }
 }
 public:
 void bufferCandidates(const std::vector<std::array<double,4>>& source,const Point& centre,double radius,std::vector<size_t>& output,GapWindowStats& stats)const{
   if(!std::getenv("TGS_GAP_MULTIWINDOW_KD"))return originalBufferCandidates(source,centre,radius,output,stats);
   auto boxes=source;
   for(auto& b:boxes){const double pad=1e-7+64*DBL_EPSILON*(1+std::abs(b[0])+std::abs(b[1])+std::abs(b[2])+std::abs(b[3]));
     b[0]-=pad;b[1]-=pad;b[2]+=pad;b[3]+=pad;}
   std::array<std::vector<size_t>,64> scratch;
   scratch[0].resize(boxes.size());std::iota(scratch[0].begin(),scratch[0].end(),0);
   output.clear();unionRange(0,order_.size(),0,boxes,scratch[0],0,scratch,centre,radius*radius,output);
   if(std::getenv("TGS_AUDIT_MULTIWINDOW_KD")){
     std::vector<size_t> original;GapWindowStats ignored;
     originalBufferCandidates(source,centre,radius,original,ignored);
     if(original!=output)throw std::logic_error("Multi-window KD changed original candidate row sequence");
   }
   ++stats.queries;stats.windows+=boxes.size();stats.rows+=output.size();
 }

 bool candidates(const Geometry& near,const Point& centre,double radius,std::vector<size_t>& output,GapWindowStats& stats)const{
  try{
   const auto overall=near.bounds();const double area=(overall[2]-overall[0])*(overall[3]-overall[1]);
   // Dispatch thresholds only: the complete original query is the fallback.
   if(!std::isfinite(area)||area<4.||near.area()>.65*area)return false;
   if(near.type()!=GEOS_POLYGON&&near.type()!=GEOS_MULTIPOLYGON)return false;
   const auto parts=near.componentBounds();if(parts.size()<2)return false;
   std::vector<std::array<double,4>> boxes;double summed=0;
   for(const auto& part:parts){auto b=part;const double pad=1e-7+64*DBL_EPSILON*(1+std::abs(b[0])+std::abs(b[1])+std::abs(b[2])+std::abs(b[3]));
    b[0]-=pad;b[1]-=pad;b[2]+=pad;b[3]+=pad;summed+=(b[2]-b[0])*(b[3]-b[1]);boxes.push_back(b);
    if(!std::isfinite(summed)||summed>.65*area)return false;
   }
   std::vector<size_t> ids;
   for(const auto& b:boxes){auto local=tree_.box({b[0],b[1],0},{b[2],b[3],0});ids.insert(ids.end(),local.begin(),local.end());}
   std::sort(ids.begin(),ids.end(),[&](size_t a,size_t b){return rank_[a]<rank_[b];});ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
   const double r2=radius*radius;
   ids.erase(std::remove_if(ids.begin(),ids.end(),[&](size_t id){const auto& p=raw_[id];double d=0;for(int k=0;k<2;++k)d+=(centre[k]-p[k])*(centre[k]-p[k]);return d>r2;}),ids.end());
   if(std::getenv("TGS_AUDIT_GAP_WINDOWS")){
    auto original=tree_.radius(centre,radius);stats.audited_old_rows+=original.size();
    std::vector<size_t> a,b;for(auto id:original)if(near.coversXY(raw_[id]))a.push_back(id);for(auto id:ids)if(near.coversXY(raw_[id]))b.push_back(id);
    if(a!=b)throw std::logic_error("Local gap windows lost or reordered covered original observations");
   }
   ++stats.queries;stats.windows+=boxes.size();stats.rows+=ids.size();output=std::move(ids);return true;
  }catch(const std::runtime_error&){return false;}
 }
};
}
