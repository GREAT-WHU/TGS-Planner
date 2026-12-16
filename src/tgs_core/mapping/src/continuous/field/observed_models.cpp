#include "observed_models.hpp"
#include "candidate_index.hpp"
#include "shared_mapping_evidence.hpp"
#include <Eigen/Dense>
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/geometry/geometries/point.hpp>
#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/strategies/strategies.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <chrono>
#include <exception>

namespace tgs { namespace observed_models { namespace {
using Rat=boost::multiprecision::cpp_rational;
using Int=boost::multiprecision::cpp_int;
struct P { Rat x,y; };
using Poly=std::vector<P>;
using RTri=std::array<P,3>;
Rat exact(double x) {
 if(!std::isfinite(x))throw std::invalid_argument("Nonfinite observed-model value");
 std::uint64_t bits;std::memcpy(&bits,&x,sizeof(bits));
 const unsigned e=unsigned((bits>>52)&2047);const auto f=bits&((std::uint64_t(1)<<52)-1);
 if(!e&&!f)return 0;
 Int n=e?((std::uint64_t(1)<<52)|f):f;if(bits>>63)n=-n;
 const int power=e?int(e)-1023-52:-1074;Rat r(n);
 if(power>=0)r*=Int(1)<<power;else r/=Int(1)<<-power;return r;
}
P point(const Point& p){return {exact(p[0]),exact(p[1])};}
Rat cross(const P&a,const P&b,const P&c){return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);}
Rat absolute(const Rat& x){return x<0?-x:x;}
Rat area2(const Poly&p){Rat a=0;for(std::size_t i=0;i<p.size();++i){const auto&u=p[i];const auto&v=p[(i+1)%p.size()];a+=u.x*v.y-u.y*v.x;}return a;}
template<class F> Poly clip(Poly p,F value) {
 if(p.empty())return p;
 Poly q;P previous=p.back();Rat dp=value(previous);
 for(const auto& current:p){Rat dc=value(current);if((dp>=0)!=(dc>=0)){Rat t=dp/(dp-dc);q.push_back({previous.x+t*(current.x-previous.x),previous.y+t*(current.y-previous.y)});}if(dc>=0)q.push_back(current);previous=current;dp=dc;}return q;
}
Poly intersect(Poly p,const RTri&t){const Rat orientation=cross(t[0],t[1],t[2]);if(orientation==0)return {};
 for(int k=0;k<3&&!p.empty();++k){const auto a=t[k],b=t[(k+1)%3];p=clip(std::move(p),[&](const P&q)->Rat{Rat d=cross(a,b,q);return orientation<0?-d:d;});}return p;}
double height(const Point&p,const Point&q){return (q[0]*p[0]+q[1]*p[1])+p[2];}
Bounds bounds(const Triangle&t){return {{std::min({t[0][0],t[1][0],t[2][0]}),std::min({t[0][1],t[1][1],t[2][1]}),std::max({t[0][0],t[1][0],t[2][0]}),std::max({t[0][1],t[1][1],t[2][1]})}};}
bool overlap(const Bounds&a,const Bounds&b){return a[0]<=b[2]&&b[0]<=a[2]&&a[1]<=b[3]&&b[1]<=a[3];}
Bounds unite(Bounds a,const Bounds&b){a[0]=std::min(a[0],b[0]);a[1]=std::min(a[1],b[1]);a[2]=std::max(a[2],b[2]);a[3]=std::max(a[3],b[3]);return a;}
Triangle triangle(const Model&m,std::size_t id){Triangle t;const auto&f=m.domain->faces[id];for(int k=0;k<3;++k){t[k]=m.domain->vertices_xy[f[k]];t[k][2]=height(m.plane,t[k]);}return t;}
RTri rational(const Triangle&t){return {{point(t[0]),point(t[1]),point(t[2])}};}
namespace bg=boost::geometry;namespace bgi=boost::geometry::index;
using BP=bg::model::point<double,2,bg::cs::cartesian>;using BB=bg::model::box<BP>;
struct BoundsIndex {
 using Entry=std::pair<BB,std::size_t>;
 bgi::rtree<Entry,bgi::quadratic<16>> tree;
 void insert(std::size_t id,const Bounds&b){tree.insert({BB(BP(b[0],b[1]),BP(b[2],b[3])),id});}
 void bulk(const measured_domain::FiniteMeasuredDomain&domain,const std::vector<std::size_t>&ids){std::vector<Entry>entries;entries.reserve(ids.size());for(auto id:ids){const auto&b=domain.face_bounds[id];entries.push_back({BB(BP(b[0],b[1]),BP(b[2],b[3])),id});}tree=decltype(tree)(entries.begin(),entries.end());}
 std::vector<std::size_t> query(const Bounds&b)const{std::vector<Entry> take;tree.query(bgi::intersects(BB(BP(b[0],b[1]),BP(b[2],b[3]))),std::back_inserter(take));std::vector<std::size_t> ids;for(const auto&e:take)ids.push_back(e.second);std::sort(ids.begin(),ids.end());return ids;}
};
struct DSU {std::vector<std::size_t> p;explicit DSU(std::size_t n):p(n){std::iota(p.begin(),p.end(),0);}std::size_t root(std::size_t i){while(i!=p[i]){p[i]=p[p[i]];i=p[i];}return i;}void join(std::size_t a,std::size_t b){a=root(a);b=root(b);if(a!=b)p[std::max(a,b)]=std::min(a,b);}};
std::vector<Component> components(const Model&m){const auto&d=*m.domain;DSU sets(d.faces.size());std::vector<std::array<std::size_t,3>> edges;edges.reserve(3*d.faces.size());
 for(std::size_t f=0;f<d.faces.size();++f)for(int k=0;k<3;++k){auto a=d.faces[f][k],b=d.faces[f][(k+1)%3];if(a>b)std::swap(a,b);edges.push_back({a,b,f});}
 std::sort(edges.begin(),edges.end());for(std::size_t i=1;i<edges.size();++i)if(edges[i][0]==edges[i-1][0]&&edges[i][1]==edges[i-1][1])sets.join(edges[i][2],edges[i-1][2]);
 std::map<std::size_t,std::size_t> ids;std::vector<Component> out;
 for(std::size_t f=0;f<d.faces.size();++f){auto root=sets.root(f);auto at=ids.find(root);if(at==ids.end()){Component c;c.bounds=d.face_bounds[f];at=ids.emplace(root,out.size()).first;out.push_back(std::move(c));}auto&c=out[at->second];c.face_ids.push_back(f);c.bounds=unite(c.bounds,d.face_bounds[f]);auto t=triangle(m,f);const double twice=(t[1][0]-t[0][0])*(t[2][1]-t[0][1])-(t[1][1]-t[0][1])*(t[2][0]-t[0][0]);c.area_xy+=std::abs(twice)*.5;}
 return out;
}
double segmentDistance(const Point&p,const Point&a,const Point&b){const double dx=b[0]-a[0],dy=b[1]-a[1],den=dx*dx+dy*dy;const double t=den>0?std::max(0.,std::min(1.,((p[0]-a[0])*dx+(p[1]-a[1])*dy)/den)):0;return std::hypot(p[0]-a[0]-t*dx,p[1]-a[1]-t*dy);}
bool seedNearComponent(const Model&m,const Component&c,const Cloud&raw,const BoundsIndex&index){if(c.area_xy<.08)return false;
 for(auto row:m.seed_rows){const auto&p=raw[row];if(p[0]<c.bounds[0]-.15||p[0]>c.bounds[2]+.15||p[1]<c.bounds[1]-.15||p[1]>c.bounds[3]+.15)continue;
  const double pad=.15+64*std::numeric_limits<double>::epsilon()*(1+std::abs(c.bounds[0])+std::abs(c.bounds[1])+std::abs(c.bounds[2])+std::abs(c.bounds[3]));
  for(auto f:index.query({{p[0]-pad,p[1]-pad,p[0]+pad,p[1]+pad}})){if(!std::binary_search(c.face_ids.begin(),c.face_ids.end(),f))continue;auto t=triangle(m,f);if(measured_domain::closedTriangleContainsXY(t[0],t[1],t[2],{{p[0],p[1]}}))return true;for(int k=0;k<3;++k)if(segmentDistance(p,t[k],t[(k+1)%3])<=.15)return true;}
 }return false;
}
// Ported verbatim algebra and admission from mapping_floor.cpp::fitModel.
bool fitModel(const Cloud&q,Point seed,int minimum,double tolerance,double ratio,double max_slope,double min_singular,double seed_tolerance,Point&plane){
 if(q.size()<std::size_t(minimum))return false;
 Eigen::Vector2d origin=Eigen::Vector2d::Zero();for(auto p:q)origin+=Eigen::Vector2d(p[0],p[1]);origin/=q.size();Eigen::MatrixXd a(q.size(),3);Eigen::VectorXd z(q.size());for(std::size_t i=0;i<q.size();++i){a.row(i)<<q[i][0]-origin[0],q[i][1]-origin[1],1.;z[i]=q[i][2];}Eigen::JacobiSVD<Eigen::MatrixXd>svd(a,Eigen::ComputeThinU|Eigen::ComputeThinV);if(svd.singularValues().tail(1)[0]<min_singular)return false;Eigen::Vector3d fit=svd.solve(z);std::vector<int>keep;
 for(int pass=0;pass<3;++pass){keep.clear();for(int i=0;i<a.rows();++i)if(std::abs(a.row(i).dot(fit)-z[i])<=tolerance)keep.push_back(i);if(keep.size()<std::size_t(minimum))break;Eigen::MatrixXd in(keep.size(),3);Eigen::VectorXd target(keep.size());for(std::size_t i=0;i<keep.size();++i){in.row(i)=a.row(keep[i]);target[i]=z[keep[i]];}fit=in.jacobiSvd(Eigen::ComputeThinU|Eigen::ComputeThinV).solve(target);}
 if(keep.size()<std::size_t(minimum)||double(keep.size())/q.size()<ratio||fit.head<2>().norm()>max_slope)return false;
 fit[2]-=origin.dot(fit.head<2>());plane={{fit[0],fit[1],fit[2]}};return std::abs(seed[2]-height(plane,seed))<=seed_tolerance;
}
long long seedCoordinate(double x,double step){const double value=std::floor(x/step);if(!std::isfinite(value)||(long double)value<std::numeric_limits<long long>::min()||(long double)value>std::numeric_limits<long long>::max())throw std::overflow_error("Observed seed coordinate not representable");return (long long)value;}
std::size_t rowHash(const std::vector<std::size_t>&rows){std::size_t h=rows.size();for(auto i:rows)h^=i+0x9e3779b97f4a7c15ULL+(h<<6)+(h>>2);return h;}
struct Interval {Rat lo,hi;};
std::vector<Interval> merge(std::vector<Interval> a){std::sort(a.begin(),a.end(),[](const Interval&x,const Interval&y){return x.lo<y.lo||(x.lo==y.lo&&x.hi<y.hi);});std::vector<Interval> out;for(const auto&i:a){if(out.empty()||i.lo>out.back().hi)out.push_back(i);else out.back().hi=std::max(out.back().hi,i.hi);}return out;}
bool lineTriangle(const RTri&t,const P&p,const P&d,Interval&out){const Rat orient=cross(t[0],t[1],t[2]);if(orient==0)return false;bool lower=false,upper=false;Rat lo,hi;
 for(int k=0;k<3;++k){const auto&a=t[k];const auto&b=t[(k+1)%3];Rat constant=cross(a,b,p),slope=(b.x-a.x)*d.y-(b.y-a.y)*d.x;if(orient<0){constant=-constant;slope=-slope;}if(slope==0){if(constant<0)return false;continue;}Rat bound=-constant/slope;if(slope>0){if(!lower||bound>lo){lo=bound;lower=true;}}else if(!upper||bound<hi){hi=bound;upper=true;}}
 if(!lower||!upper||lo>hi)return false;
 out={lo,hi};return true;
}
bool lineMayCross(const Bounds&b,const Point&delta){long double lo=delta[2],hi=delta[2],scale=1+std::abs((long double)delta[2]);for(int k=0;k<2;++k){long double x=(long double)delta[k]*b[k],y=(long double)delta[k]*b[k+2];lo+=std::min(x,y);hi+=std::max(x,y);scale+=std::abs(x)+std::abs(y);}const long double margin=64*std::numeric_limits<double>::epsilon()*scale;return lo<=margin&&hi>=-margin;}
} // namespace

class DomainIndexCache {
 std::map<std::size_t,std::unique_ptr<BoundsIndex>> indices_;
 std::size_t builds_=0,reuses_=0;
 public:
 const BoundsIndex& get(const Catalog&catalog,std::size_t component){auto&slot=indices_[component];if(!slot){const auto&c=catalog.components.at(component);const auto&m=catalog.models.at(c.model_id);slot.reset(new BoundsIndex);slot->bulk(*m.domain,c.face_ids);++builds_;}else ++reuses_;return *slot;}
 std::array<std::size_t,2>statistics()const{return {{builds_,reuses_}};}
};
namespace {
SeamResult seam(const Catalog&catalog,std::size_t first,std::size_t second,DomainIndexCache&indices){const auto&a=catalog.components.at(first);const auto&b=catalog.components.at(second);const auto&ma=catalog.models.at(a.model_id);const auto&mb=catalog.models.at(b.model_id);Point delta;for(int k=0;k<3;++k)delta[k]=ma.plane[k]-mb.plane[k];const double change=std::hypot(delta[0],delta[1]);if(!(change>=.01&&change<=.15&&std::hypot(ma.plane[0],ma.plane[1])<=.55&&std::hypot(mb.plane[0],mb.plane[1])<=.55)||!overlap(a.bounds,b.bounds))return {};
 Bounds contact{{std::max(a.bounds[0],b.bounds[0]),std::max(a.bounds[1],b.bounds[1]),std::min(a.bounds[2],b.bounds[2]),std::min(a.bounds[3],b.bounds[3])}};
 if(!finite(delta))throw std::invalid_argument("Nonfinite measured seam plane difference");
 // Reuse the original conservative line predicate on the COMPLETE contact
 // bounds before visiting every contained triangle or constructing its index.
 // A line excluded here cannot intersect any of those original triangles.
 if(!lineMayCross(contact,delta))return {};
 const Rat A=exact(delta[0]),B=exact(delta[1]),C=exact(delta[2]);P p,d{-B,A};if(A!=0)p={-C/A,0};else p={0,-C/B};
 auto intervals=[&](std::size_t id,const Component&component,const Model&m){std::vector<Interval> list;for(auto f:indices.get(catalog,id).query(contact)){if(!std::binary_search(component.face_ids.begin(),component.face_ids.end(),f)||!lineMayCross(m.domain->face_bounds[f],delta))continue;Interval interval;if(lineTriangle(rational(triangle(m,f)),p,d,interval))list.push_back(std::move(interval));}return merge(std::move(list));};
 const auto ia=intervals(first,a,ma),ib=intervals(second,b,mb);std::size_t i=0,j=0;Rat longest=0;while(i<ia.size()&&j<ib.size()){Rat lo=std::max(ia[i].lo,ib[j].lo),hi=std::min(ia[i].hi,ib[j].hi);if(hi>=lo)longest=std::max(longest,Rat(hi-lo));if(ia[i].hi<ib[j].hi)++i;else ++j;}
 const Rat squared=longest*longest*(d.x*d.x+d.y*d.y);const Rat minimum=exact(.10);SeamResult result;result.at_least_point_one_m=squared>=minimum*minimum;result.length_m=std::sqrt(squared.convert_to<double>());return result;
}
// Exact finite contact, without unioning the whole model. Area is summed
// over nonoverlapping clipped triangle pairs. For zero/tiny-area contact,
// collinear boundary events cancel interior edges and retain their true union.
struct ContactLine {
 std::array<Rat,3> equation;
 bool operator<(const ContactLine&other)const{return equation<other.equation;}
};
struct ContactEdges {std::map<Rat,int> events;std::vector<Interval> lines;};
void addContactEdge(std::map<ContactLine,ContactEdges>&edges,const P&a,const P&b,bool boundary){
 if(a.x==b.x&&a.y==b.y)return;
 Rat A=a.y-b.y,B=b.x-a.x,C=a.x*b.y-b.x*a.y;const Rat divisor=A!=0?A:B;A/=divisor;B/=divisor;C/=divisor;
 const Rat first=B!=0?a.x:a.y,last=B!=0?b.x:b.y;
 auto&entry=edges[ContactLine{{{A,B,C}}}];const Rat lo=std::min(first,last),hi=std::max(first,last);
 if(boundary){const int sign=first<last?1:-1;entry.events[lo]+=sign;entry.events[hi]-=sign;}
 else entry.lines.push_back({lo,hi});
}
bool finiteContact(const Catalog&catalog,std::size_t first,std::size_t second,DomainIndexCache&indices){
 const auto&a=catalog.components.at(first);const auto&b=catalog.components.at(second);if(!overlap(a.bounds,b.bounds))return false;
 const auto&ma=catalog.models.at(a.model_id);const auto&mb=catalog.models.at(b.model_id);
 Bounds contact{{std::max(a.bounds[0],b.bounds[0]),std::max(a.bounds[1],b.bounds[1]),std::min(a.bounds[2],b.bounds[2]),std::min(a.bounds[3],b.bounds[3])}};
 Rat total_area=0;std::map<ContactLine,ContactEdges>edges;
 for(auto f:indices.get(catalog,first).query(contact)){
  if(!std::binary_search(a.face_ids.begin(),a.face_ids.end(),f))continue;
  const auto aa=rational(triangle(ma,f));
  for(auto g:indices.get(catalog,second).query(ma.domain->face_bounds[f])){
   if(!std::binary_search(b.face_ids.begin(),b.face_ids.end(),g))continue;
   auto poly=intersect(Poly{aa[0],aa[1],aa[2]},rational(triangle(mb,g)));const Rat twice=area2(poly);
   total_area+=absolute(twice)/2;if(total_area>=exact(1e-6))return true;
   if(twice<0)std::reverse(poly.begin(),poly.end());
   for(std::size_t k=0;k<poly.size();++k)addContactEdge(edges,poly[k],poly[(k+1)%poly.size()],twice!=0);
  }
 }
 double length=0;
 for(auto&item:edges){auto&entry=item.second;int coverage=0;bool previous=false;Rat last;
  for(const auto&event:entry.events){if(previous&&coverage!=0&&last<event.first)entry.lines.push_back({last,event.first});coverage+=event.second;last=event.first;previous=true;}
  const auto intervals=merge(std::move(entry.lines));const auto&A=item.first.equation[0];const auto&B=item.first.equation[1];const Rat scale2=B!=0?Rat(1+A*A/(B*B)):Rat(1);
  for(const auto&interval:intervals){const Rat span=interval.hi-interval.lo;length+=std::sqrt((span*span*scale2).convert_to<double>());if(length>=.05)return true;}
 }
 return false;
}

Rat directArea(const Model&m,const Component&c,const CorePatch&patch,const BoundsIndex&index,std::size_t*height_rejections=nullptr){Rat total=0;const Rat band=exact(.10),minimum=exact(.01);std::array<Rat,3>delta;for(int k=0;k<3;++k)delta[k]=exact(m.plane[k])-exact(patch.effective_plane[k]);
 for(const auto&core:patch.triangles){const auto cb=bounds(core);
  const double x0=std::max(cb[0],c.bounds[0]),x1=std::min(cb[2],c.bounds[2]),y0=std::max(cb[1],c.bounds[1]),y1=std::min(cb[3],c.bounds[3]);
  if(x0>x1||y0>y1)continue;
  // The affine difference attains its extrema at rectangle corners. Exact
  // rational signs prove an empty ORIGINAL height-band clip before touching
  // individual measured triangles; no tolerance or candidate cap is added.
  bool above=true,below=true;for(double x:{x0,x1})for(double y:{y0,y1}){const Rat value=delta[0]*exact(x)+delta[1]*exact(y)+delta[2];above=above&&value>band;below=below&&value<-band;}
  if(above||below){if(height_rejections)++*height_rejections;continue;}
  const auto ct=rational(core);if(cross(ct[0],ct[1],ct[2])==0)continue;for(auto f:index.query(cb)){if(!std::binary_search(c.face_ids.begin(),c.face_ids.end(),f))continue;const auto ft=rational(triangle(m,f));Poly poly{ft[0],ft[1],ft[2]};poly=intersect(std::move(poly),ct);poly=clip(std::move(poly),[&](const P&p)->Rat{return band-(delta[0]*p.x+delta[1]*p.y+delta[2]);});poly=clip(std::move(poly),[&](const P&p)->Rat{return band+(delta[0]*p.x+delta[1]*p.y+delta[2]);});total+=absolute(area2(poly))/2;if(total>=minimum)return total;}}
 return total;
}
} // namespace

bool sameSheet(const Point&candidate,const Point&anchor,const Bounds&bounds){if(!finite(candidate)||!finite(anchor)||!std::all_of(bounds.begin(),bounds.end(),[](double v){return std::isfinite(v);})||bounds[0]>bounds[2]||bounds[1]>bounds[3])throw std::invalid_argument("Invalid complete observed-domain plane/bounds");for(double x:{bounds[0],bounds[2]})for(double y:{bounds[1],bounds[3]})if(std::abs(height(candidate,{{x,y,0}})-height(anchor,{{x,y,0}}))>.03)return false;return true;}
std::array<std::size_t,2>domainIndexStatistics(const Catalog&catalog){return catalog.domain_indexes?catalog.domain_indexes->statistics():std::array<std::size_t,2>{{0,0}};}
SeamResult measuredSeam(const Catalog&catalog,std::size_t a,std::size_t b){auto indices=catalog.domain_indexes?catalog.domain_indexes:std::make_shared<DomainIndexCache>();return seam(catalog,a,b,*indices);}
AuthorityEvaluator::AuthorityEvaluator(const Catalog&catalog):catalog_(&catalog),domain_indices_(catalog.domain_indexes?catalog.domain_indexes:std::make_shared<DomainIndexCache>()){}
AuthorityDecision AuthorityEvaluator::evaluate(std::size_t candidate,std::size_t parent,std::size_t anchor,double offset){
 if(!std::isfinite(offset))throw std::invalid_argument("Nonfinite explicit observed step");
 const auto&c=catalog_->components.at(candidate);const auto&a=catalog_->anchors.at(anchor);Point reference=a.original_plane;reference[2]+=offset;
 AuthorityDecision result;result.same_sheet=sameSheet(catalog_->models.at(c.model_id).plane,reference,c.bounds);
 const std::pair<std::size_t,std::size_t>key=std::minmax(candidate,parent);
 if(result.same_sheet){auto found=contact_cache_.find(key);if(found==contact_cache_.end())found=contact_cache_.emplace(key,finiteContact(*catalog_,candidate,parent,*domain_indices_)).first;result.accepted=found->second;return result;}
 auto found=seam_cache_.find(key);if(found==seam_cache_.end())found=seam_cache_.emplace(key,seam(*catalog_,candidate,parent,*domain_indices_)).first;else ++seam_cache_hits_;
 result.seam_length_m=found->second.length_m;result.continuous_seam=found->second.at_least_point_one_m;result.accepted=result.continuous_seam;return result;
}

Catalog buildObservedModels(const Cloud&raw,const Cloud&normals,const Cloud&prior,const std::vector<CorePatch>&cores,const BuildOptions&options){if(raw.empty()||raw.size()!=normals.size()||prior.empty())throw std::invalid_argument("Observed models require aligned nonempty observations and prior");Catalog catalog;auto&stats=catalog.statistics;auto mark=std::chrono::steady_clock::now();auto tick=[&](){auto now=std::chrono::steady_clock::now();double seconds=std::chrono::duration<double>(now-mark).count();mark=now;return seconds;};stats.input_rows=raw.size();Cloud empty;SharedMappingEvidence shared(raw,prior,empty);std::vector<unsigned char>verified(raw.size(),false);for(auto row:options.verified_ground_seed_rows){if(row>=raw.size())throw std::out_of_range("Verified seed row outside observations");verified[row]=true;}
 if(options.threads<1||options.threads>64)throw std::invalid_argument("Observed domain workers must be 1..64");
 std::map<std::array<long long,3>,std::size_t>bins;std::vector<std::size_t>eligible;
 for(std::size_t i=0;i<raw.size();++i){if(!finite(raw[i])||!finite(normals[i]))throw std::invalid_argument("Nonfinite observed model inputs");const auto p=raw[i];if(std::abs(normals[i][2])>=.8)eligible.push_back(i);bool usable=options.global_ground&&verified[i]&&std::abs(normals[i][2])>=.8;usable=usable||(std::abs(normals[i][2])>=.85&&shared.nearPrior(i,true));if(usable)bins.emplace(std::array<long long,3>{{seedCoordinate(p[0],.65),seedCoordinate(p[1],.65),seedCoordinate(p[2],options.global_ground?.06:.20)}},i);}
 stats.seed_bins=bins.size();stats.eligible_index_rows=eligible.size();AffineCandidateIndex plane_index(raw,std::move(eligible));stats.seed_input_seconds=tick();
 for(const auto&item:bins){const auto row=item.second;const auto seed=raw[row];bool matched=false;for(auto&m:catalog.models)if(std::abs(seed[2]-height(m.plane,seed))<=.045){m.seed_rows.push_back(row);matched=true;break;}if(matched)continue;
  const std::vector<double>radii=options.global_ground?std::vector<double>{.65,.95,.40}:std::vector<double>{.65};for(double radius:radii){auto ids=shared.xy.radius(seed,radius);std::sort(ids.begin(),ids.end());Cloud q;for(auto i:ids)if((radius>=.5||verified[i])&&std::abs(raw[i][2]-seed[2])<=(radius<.5?.045:.18)&&std::abs(normals[i][2])>=(options.global_ground?.8:.85))q.push_back(raw[i]);Point plane;++stats.seed_fit_attempts;if(fitModel(q,seed,radius<.5?12:24,radius<.5?.025:.06,radius<.5?.8:.7,radius<.5?.30:.55,options.global_ground?.08:.15,options.global_ground?.04:.06,plane)){Model m;m.plane=plane;m.seed_rows.push_back(row);catalog.models.push_back(std::move(m));++stats.seed_fits_accepted;break;}}
 }
 stats.seed_fit_seconds=tick();
 struct Group{std::size_t first_model;std::vector<std::size_t>rows;std::shared_ptr<const measured_domain::FiniteMeasuredDomain>domain;std::exception_ptr error;};
 std::vector<Group>groups;std::unordered_map<std::size_t,std::vector<std::size_t>>cache;std::vector<std::size_t>model_group(catalog.models.size(),no_id);
 for(std::size_t model=0;model<catalog.models.size();++model){auto&m=catalog.models[model];++stats.plane_index_queries;auto candidates=plane_index.candidates({m.plane,-.065,.065});stats.plane_candidate_rows+=candidates.size();std::vector<std::size_t>rows;const double length=std::sqrt(m.plane[0]*m.plane[0]+m.plane[1]*m.plane[1]+1);for(auto i:candidates){const auto n=normals[i];const double nl=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);if(std::abs(raw[i][2]-height(m.plane,raw[i]))<=.065&&std::abs(n[2])>=.8&&std::abs(-n[0]*m.plane[0]-n[1]*m.plane[1]+n[2])/std::max(nl*length,1e-12)>=.94)rows.push_back(i);}stats.complete_model_rows+=rows.size();if(rows.size()<24){m.domain=std::make_shared<measured_domain::FiniteMeasuredDomain>();continue;}
  auto&bucket=cache[rowHash(rows)];for(auto id:bucket)if(groups[id].rows==rows){model_group[model]=id;++stats.domain_cache_hits;break;}
  if(model_group[model]==no_id){model_group[model]=groups.size();bucket.push_back(groups.size());groups.push_back({model,std::move(rows),{}, {}});++stats.domain_builds;}
 }
 // Row selection and exact duplicate grouping retain original model order.
 // Each Qhull instance is reentrant and receives the same ordered rows and
 // first-model plane. No fitted model, seed choice or admission is parallelized.
#pragma omp parallel for num_threads(options.threads) schedule(dynamic,1)
 for(std::int64_t id=0;id<std::int64_t(groups.size());++id){auto&g=groups[id];try{g.domain=std::make_shared<measured_domain::FiniteMeasuredDomain>(measured_domain::buildFiniteMeasuredDomain(raw,normals,g.rows,catalog.models[g.first_model].plane,options.global_ground));}catch(...){g.error=std::current_exception();}}
 for(const auto&g:groups)if(g.error)std::rethrow_exception(g.error);
 for(std::size_t model=0;model<catalog.models.size();++model)if(model_group[model]!=no_id)catalog.models[model].domain=groups[model_group[model]].domain;
 stats.domain_seconds=tick();catalog.domain_indexes=std::make_shared<DomainIndexCache>();auto&indices=*catalog.domain_indexes;
 for(std::size_t model=0;model<catalog.models.size();++model){auto&m=catalog.models[model];for(auto c:components(m)){c.model_id=model;const auto id=catalog.components.size();m.component_ids.push_back(id);catalog.components.push_back(std::move(c));auto&stored=catalog.components.back();
  // Formerly argument evaluation built a whole-model index even when the
  // original area/seed-bounds gate would immediately return false. Preserve
  // those exact necessary gates before preparing a component-only index.
  bool nearby=false;if(stored.area_xy>=.08)for(auto row:m.seed_rows){const auto&p=raw[row];if(p[0]>=stored.bounds[0]-.15&&p[0]<=stored.bounds[2]+.15&&p[1]>=stored.bounds[1]-.15&&p[1]<=stored.bounds[3]+.15){nearby=true;break;}}
  if(nearby)stored.seed_supported=seedNearComponent(m,stored,raw,indices.get(catalog,id));
 }}
 stats.component_seconds=tick();BoundsIndex core_index;for(std::size_t i=0;i<cores.size();++i){const auto&p=cores[i];if(!p.valid_interval||p.triangles.empty())continue;if(p.interval==no_id||!finite(p.effective_plane))throw std::invalid_argument("Valid observed core needs an interval and finite effective plane");Bounds b=bounds(p.triangles[0]);for(const auto&t:p.triangles){for(const auto&q:t)if(!std::isfinite(q[0])||!std::isfinite(q[1]))throw std::invalid_argument("Nonfinite core XY");b=unite(b,bounds(t));}core_index.insert(i,b);}
 for(std::size_t id=0;id<catalog.components.size();++id){auto&c=catalog.components[id];if(!c.seed_supported)continue;const auto&m=catalog.models[c.model_id];for(auto patch_id:core_index.query(c.bounds)){++stats.direct_pairs;const Rat area=directArea(m,c,cores[patch_id],indices.get(catalog,id),&stats.direct_height_disjoint_core_triangles);if(area<exact(.01))continue;Anchor anchor;anchor.original_component=id;anchor.original_plane=m.plane;anchor.walk_interval=cores[patch_id].interval;anchor.core_patch_id=patch_id;anchor.direct_contact_area_xy=area.convert_to<double>();c.anchor_id=catalog.anchors.size();catalog.anchors.push_back(anchor);c.walk_interval=anchor.walk_interval;c.direct=c.admitted=true;++stats.direct_anchors;break;}}
 stats.direct_authority_seconds=tick();if(options.propagate)propagateAnchors(catalog);stats.propagation_seconds=tick();
 return catalog;
}
void propagateAnchors(Catalog&catalog){
 BoundsIndex index;for(std::size_t i=0;i<catalog.components.size();++i)if(catalog.components[i].seed_supported)index.insert(i,catalog.components[i].bounds);
 AuthorityEvaluator evaluator(catalog);std::deque<std::size_t>queue;
 for(std::size_t i=0;i<catalog.components.size();++i)if(catalog.components[i].admitted)queue.push_back(i);
 while(!queue.empty()){
  const auto parent=queue.front();queue.pop_front();const auto anchor=catalog.components[parent].anchor_id;
  for(auto id:index.query(catalog.components[parent].bounds)){
   auto&candidate=catalog.components[id];if(candidate.admitted)continue;++catalog.statistics.authority_pairs;
   const auto decision=evaluator.evaluate(id,parent,anchor);if(!decision.accepted)continue;
   candidate.admitted=true;candidate.anchor_id=anchor;candidate.walk_interval=catalog.anchors[anchor].walk_interval;candidate.parent_component=parent;candidate.continuous_seam=decision.continuous_seam;
   if(decision.same_sheet)++catalog.statistics.same_sheet_admissions;else ++catalog.statistics.seam_admissions;queue.push_back(id);
  }
 }
 catalog.statistics.seam_cache_hits+=evaluator.seamCacheHits();
}
}} // namespace tgs::observed_models
