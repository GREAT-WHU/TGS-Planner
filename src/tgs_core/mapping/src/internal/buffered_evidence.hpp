#pragma once
#include "ordered_bounds_index.hpp"
#include <memory>
#include <cstdlib>
namespace tgs {
// Positive buffer distributes over the union of its connected components.
// Consumers here need only point membership, not a new map polygon. Retain
// each local buffer and never union it into a huge temporary footprint.
class BufferedEvidence {
  Geometry source_;double radius_;int segments_;
  std::vector<Geometry> pieces_;OrderedBoundsIndex index_;
  std::array<double,4> bounds_{{INFINITY,INFINITY,-INFINITY,-INFINITY}};
  mutable std::unique_ptr<Geometry> original_;
  bool split_=false,audit_=std::getenv("TGS_AUDIT_BUFFER_EVIDENCE")!=nullptr;
  const Geometry& original()const{if(!original_)original_.reset(new Geometry(source_.buffer(radius_,segments_)));return *original_;}
 public:
  BufferedEvidence(const Geometry& g,double radius,int segments):source_(g),radius_(radius),segments_(segments){
    const bool enabled=std::getenv("TGS_LOCAL_BUFFER_EVIDENCE")!=nullptr;
    if(enabled&&radius>0&&(g.type()==GEOS_MULTIPOLYGON||g.type()==GEOS_GEOMETRYCOLLECTION)){
      auto parts=g.parts();split_=parts.size()>1;
      if(split_)for(const auto& p:parts){auto b=p.buffer(radius,segments);if(b.empty())continue;
        const auto box=b.bounds();bounds_[0]=std::min(bounds_[0],box[0]);bounds_[1]=std::min(bounds_[1],box[1]);
        bounds_[2]=std::max(bounds_[2],box[2]);bounds_[3]=std::max(bounds_[3],box[3]);
        index_.insert(pieces_.size(),b);pieces_.push_back(std::move(b));}
    }
    if(!split_)bounds_=original().bounds();
  }
  std::array<double,4> bounds()const{return bounds_;}
  bool coversXY(const Point& p)const{
    if(!split_)return original().coversXY(p);
    bool answer=false;
    for(auto id:index_.query({p[0],p[1],p[0],p[1]}))if(pieces_[id].coversXY(p)){answer=true;break;}
    if(audit_&&answer!=original().coversXY(p))throw std::logic_error("Component buffer changed an observation membership predicate");
    return answer;
  }
  const Geometry& full()const{return original();}
  bool split()const{return split_;}
  std::vector<std::array<double,4>> boxes()const{
    std::vector<std::array<double,4>> out;for(const auto& g:pieces_)out.push_back(g.bounds());return out;
  }
};
}
