#pragma once
#include "ordered_bounds_index.hpp"
#include <memory>
#include <cstdlib>
namespace tgs {
// Positive buffer distributes over the union of its connected components.
// Consumers here need only point membership, not a new map polygon. Retain
// each local buffer and never union it into a huge temporary footprint.
class GapBufferedEvidence {
  using Entry=upstream_bounds_detail::Entry;
  using Rtree=boost::geometry::index::rtree<Entry,boost::geometry::index::quadratic<16>>;
  Rtree direct_index_;std::vector<size_t> fallback_;
  std::vector<std::array<double,4>> piece_bounds_;
  int direct_mode_=std::getenv("TGS_GAP_BUFFER_DIRECT_QUERY")?std::atoi(std::getenv("TGS_GAP_BUFFER_DIRECT_QUERY")):0;
  mutable std::array<double,2> cached_cell_{{INFINITY,INFINITY}};
  mutable std::vector<size_t> cached_ids_;
  bool lazy_=std::getenv("TGS_GAP_BUFFER_LAZY")!=nullptr;
  mutable std::vector<std::unique_ptr<Geometry>> lazy_buffers_;
  bool pieceCovers(size_t id,const Point& point)const{
    if(!lazy_)return pieces_[id].coversXY(point);
    if(!lazy_buffers_[id])lazy_buffers_[id].reset(new Geometry(pieces_[id].buffer(radius_,segments_)));
    return lazy_buffers_[id]->coversXY(point);
  }
  Geometry source_;double radius_;int segments_;
  std::vector<Geometry> pieces_;OrderedBoundsIndex index_;
  std::array<double,4> bounds_{{INFINITY,INFINITY,-INFINITY,-INFINITY}};
  mutable std::unique_ptr<Geometry> original_;
  bool split_=false,audit_=std::getenv("TGS_AUDIT_BUFFER_EVIDENCE")!=nullptr;
  const Geometry& original()const{if(!original_)original_.reset(new Geometry(source_.buffer(radius_,segments_)));return *original_;}
 public:
  GapBufferedEvidence(const Geometry& g,double radius,int segments):source_(g),radius_(radius),segments_(segments){
    lazy_=lazy_&&g.floatingXY(); // Fixed-precision inputs retain eager buffering.
    const bool enabled=std::getenv("TGS_LOCAL_BUFFER_EVIDENCE")!=nullptr;
    if(enabled&&radius>0&&(g.type()==GEOS_MULTIPOLYGON||g.type()==GEOS_GEOMETRYCOLLECTION)){
      auto parts=g.parts();split_=parts.size()>1;
      if(split_)for(const auto& p:parts){auto b=lazy_?p:p.buffer(radius,segments);if(b.empty())continue;
        auto box=b.bounds();
        if(lazy_){
          const double pad=1e-7+64*std::numeric_limits<double>::epsilon()*(1+std::abs(box[0])+std::abs(box[1])+std::abs(box[2])+std::abs(box[3]));
          box[0]-=radius+pad;box[1]-=radius+pad;box[2]+=radius+pad;box[3]+=radius+pad;
        }bounds_[0]=std::min(bounds_[0],box[0]);bounds_[1]=std::min(bounds_[1],box[1]);
        bounds_[2]=std::max(bounds_[2],box[2]);bounds_[3]=std::max(bounds_[3],box[3]);
        if(direct_mode_||lazy_){
          if(upstream_bounds_detail::usable(box))direct_index_.insert({upstream_bounds_detail::box(box),pieces_.size()});
          else fallback_.push_back(pieces_.size());
        }else index_.insert(pieces_.size(),b);
        piece_bounds_.push_back(box);pieces_.push_back(std::move(b));if(lazy_)lazy_buffers_.emplace_back();}
    }
    if(!split_)bounds_=original().bounds();
  }
  std::array<double,4> bounds()const{return bounds_;}
  bool coversXY(const Point& p)const{
    if(!split_)return original().coversXY(p);
    bool answer=false;
    if((direct_mode_||lazy_) && std::isfinite(p[0]) && std::isfinite(p[1])){
      namespace bgi=boost::geometry::index;
      if(direct_mode_==2&&std::abs(p[0])<std::numeric_limits<double>::max()*.1&&std::abs(p[1])<std::numeric_limits<double>::max()*.1){
        const std::array<double,2> cell{{std::floor(p[0]/.1),std::floor(p[1]/.1)}};
        if(cell!=cached_cell_){
          cached_cell_=cell;cached_ids_.clear();
          const double x=cell[0]*.1,y=cell[1]*.1;
          const double pad=1e-8+std::max(std::abs(x),std::abs(y))*1e-14;
          const auto query=upstream_bounds_detail::box({x-pad,y-pad,x+.1+pad,y+.1+pad});
          for(auto it=direct_index_.qbegin(bgi::intersects(query));it!=direct_index_.qend();++it)cached_ids_.push_back(it->second);
        }
        for(auto id:cached_ids_){const auto& b=piece_bounds_[id];
          if(p[0]<b[0]||p[0]>b[2]||p[1]<b[1]||p[1]>b[3])continue;
          if(pieceCovers(id,p)){answer=true;break;}}
      }else{
        const auto query=upstream_bounds_detail::box({p[0],p[1],p[0],p[1]});
        for(auto it=direct_index_.qbegin(bgi::intersects(query));it!=direct_index_.qend();++it)
          if(pieceCovers(it->second,p)){answer=true;break;}
      }
      if(!answer)for(auto id:fallback_)if(pieceCovers(id,p)){answer=true;break;}
    }else if(direct_mode_||lazy_){
      for(size_t id=0;id<pieces_.size();++id)if(pieceCovers(id,p)){answer=true;break;}
    }else for(auto id:index_.query({p[0],p[1],p[0],p[1]}))if(pieceCovers(id,p)){answer=true;break;}
    if(audit_&&answer!=original().coversXY(p))throw std::logic_error("Component buffer changed an observation membership predicate");
    return answer;
  }
  const Geometry& full()const{return original();}
  size_t componentCount()const{return pieces_.size();}
  size_t constructedBuffers()const{if(!lazy_)return pieces_.size();size_t count=0;for(const auto& g:lazy_buffers_)if(g)++count;return count;}
  bool lazy()const{return lazy_&&split_;}
  bool split()const{return split_;}
  std::vector<std::array<double,4>> boxes()const{
    std::vector<std::array<double,4>> out;for(const auto& b:piece_bounds_)out.push_back(b);return out;
  }
};
}
