#pragma once
#include "tgs/geometry.hpp"
#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace tgs {
// Exact-any accelerator in the owning region's (x,y,z-plane_region) frame.
// The aligned height is the original double residual, not a fitted surrogate.
class PotentialResidualIndex {
 public:
  struct Query {
    Point plane;double lower,upper;
    std::array<double,4> xy{{-INFINITY,-INFINITY,INFINITY,INFINITY}};
  };
  PotentialResidualIndex(const Cloud& raw,std::vector<size_t> selected,Point reference)
      : raw_ids_(std::move(selected)),reference_(reference) {
    if(!finite(reference_))throw std::invalid_argument("Finite residual reference required");
    aligned_.reserve(raw_ids_.size());
    for(auto i:raw_ids_) {
      if(i>=raw.size() || !finite(raw[i]))throw std::invalid_argument("Invalid residual observation");
      const auto& q=raw[i];const double h=q[2]-planeHeight(reference_,q);
      if(!std::isfinite(h))throw std::invalid_argument("Finite aligned residual required");
      aligned_.push_back({q[0],q[1],h});raw_z_scale_=std::max(raw_z_scale_,std::abs(q[2]));
    }
    order_.resize(raw_ids_.size());std::iota(order_.begin(),order_.end(),0);
    nodes_.reserve(order_.size()/8+1);if(!order_.empty())build(0,order_.size());
  }
  template<class Predicate>
  bool any(const Query& query,const Predicate& exact,size_t& point_tests,size_t& node_tests)const {
    if(!(query.lower<=query.upper) || !(query.xy[0]<=query.xy[2]) ||
       !(query.xy[1]<=query.xy[3]) || !finite(query.plane))
      throw std::invalid_argument("Invalid residual existence query");
    return !nodes_.empty() && visit(0,query,exact,point_tests,node_tests);
  }
 private:
  struct Node {std::array<double,6> bounds;size_t begin,end,left=size_t(-1),right=size_t(-1);};
  std::vector<size_t> raw_ids_,order_;Cloud aligned_;Point reference_;double raw_z_scale_=0;
  std::vector<Node> nodes_;
  size_t build(size_t begin,size_t end) {
    Node node;node.begin=begin;node.end=end;
    node.bounds={{INFINITY,INFINITY,INFINITY,-INFINITY,-INFINITY,-INFINITY}};
    for(size_t k=begin;k<end;++k)for(int axis=0;axis<3;++axis) {
      const double v=aligned_[order_[k]][axis];
      node.bounds[axis]=std::min(node.bounds[axis],v);node.bounds[axis+3]=std::max(node.bounds[axis+3],v);
    }
    const size_t id=nodes_.size();nodes_.push_back(node);if(end-begin<=32)return id;
    int axis=0;for(int k=1;k<3;++k)
      if((long double)node.bounds[k+3]-node.bounds[k]>(long double)node.bounds[axis+3]-node.bounds[axis])axis=k;
    const size_t middle=begin+(end-begin)/2;
    std::nth_element(order_.begin()+begin,order_.begin()+middle,order_.begin()+end,[&](size_t a,size_t b){
      return aligned_[a][axis]!=aligned_[b][axis]?aligned_[a][axis]<aligned_[b][axis]:a<b;
    });
    const auto left=build(begin,middle),right=build(middle,end);nodes_[id].left=left;nodes_[id].right=right;return id;
  }
  bool excluded(const Node& node,const Query& query)const {
    const auto& b=node.bounds;
    if(b[3]<query.xy[0] || b[0]>query.xy[2] || b[4]<query.xy[1] || b[1]>query.xy[3])return true;
    // q.z-plane_other(q) = h-(plane_other-plane_reference)(q),
    // up to the rounding of BOTH original double plane/residual expressions.
    long double low=(long double)b[2]-((long double)query.plane[2]-reference_[2]);
    long double high=(long double)b[5]-((long double)query.plane[2]-reference_[2]);
    long double scale=1+2*(long double)raw_z_scale_+std::abs((long double)b[2])+std::abs((long double)b[5])+
      std::abs((long double)reference_[2])+std::abs((long double)query.plane[2]);
    for(int axis=0;axis<2;++axis) {
      const long double delta=(long double)query.plane[axis]-reference_[axis];
      const long double first=delta*b[axis],last=delta*b[axis+3];
      low-=std::max(first,last);high-=std::min(first,last);
      scale+=(std::abs((long double)reference_[axis])+std::abs((long double)query.plane[axis]))*
             std::max(std::abs((long double)b[axis]),std::abs((long double)b[axis+3]));
    }
    const long double margin=64*(long double)DBL_EPSILON*scale;
    return high+margin<query.lower || low-margin>query.upper;
  }
  template<class Predicate>
  bool visit(size_t id,const Query& query,const Predicate& exact,size_t& point_tests,size_t& node_tests)const {
    ++node_tests;const auto& node=nodes_[id];if(excluded(node,query))return false;
    if(node.left==size_t(-1)) {
      for(size_t k=node.begin;k<node.end;++k) {
        ++point_tests;const auto i=order_[k];const auto& p=aligned_[i];
        if(p[0]>=query.xy[0] && p[0]<=query.xy[2] && p[1]>=query.xy[1] && p[1]<=query.xy[3] && exact(raw_ids_[i]))return true;
      }
      return false;
    }
    return visit(node.left,query,exact,point_tests,node_tests)||visit(node.right,query,exact,point_tests,node_tests);
  }
};
} // namespace tgs
