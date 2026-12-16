#include "tgs/geometry.hpp"
#include "coverage_union.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <list>
#include <unordered_map>
#include <jsoncpp/json/json.h>
#include <fstream>
#include <cstdlib>
#include <geos/geom/Geometry.h>
#include <geos/geom/GeometryFactory.h>
#include <geos/geom/PrecisionModel.h>

namespace tgs {
struct Geometry::Context {
  GEOSContextHandle_t handle = GEOS_init_r();
  std::string error;
  Context() {
    if (!handle) throw std::runtime_error("GEOS context allocation failed");
    GEOSContext_setErrorMessageHandler_r(
        handle,
        [](const char* message, void* data) { static_cast<Context*>(data)->error = message; },
        this);
  }
  ~Context() { GEOS_finish_r(handle); }
};
// Keep the frozen Geometry ABI: existing core objects use this exact layout.
static_assert(sizeof(Geometry)==3*sizeof(std::shared_ptr<void>), "Frozen Geometry ABI changed");
// Cache complete results of ordered geometry pairs. Keep both immutable inputs
// alive for as long as their identities are used as keys.
struct GeometryOverlayCache::Impl {
  struct Record { Geometry left, right, result; };
  std::list<Record> entries;
  size_t limit, misses=0, hits=0;
  explicit Impl(size_t n) : limit(n) {}
};
GeometryOverlayCache::GeometryOverlayCache(size_t capacity): impl_(new Impl(capacity)) {}
GeometryOverlayCache::~GeometryOverlayCache()=default;
size_t GeometryOverlayCache::preparations() const {return impl_->misses;}
size_t GeometryOverlayCache::hits() const {return impl_->hits;}
bool GeometryOverlayCache::requiresCollection(const Geometry& a, const Geometry& b) {
  return a.type()==GEOS_GEOMETRYCOLLECTION || b.type()==GEOS_GEOMETRYCOLLECTION;
}
Geometry GeometryOverlayCache::intersection(const Geometry& a, const Geometry& b) {
  if (!impl_->limit || !requiresCollection(a,b)) return a.intersection(b);
  auto& records=impl_->entries;
  for (auto it=records.begin(); it!=records.end(); ++it) {
    if (it->left.value_ == a.value_ && it->right.value_ == b.value_) {
      records.splice(records.begin(),records,it);
      ++impl_->hits;
      return records.front().result;
    }
  }
  auto result=a.intersection(b);
  records.push_front({a,b,result});
  if (records.size()>impl_->limit) records.pop_back();
  ++impl_->misses;
  return result;
}
std::shared_ptr<Geometry::Context> Geometry::context() {
  thread_local std::weak_ptr<Context> current;
  auto c = current.lock();
  if (!c) {
    c = std::make_shared<Context>();
    current = c;
  }
  return c;
}
Geometry::Geometry(std::shared_ptr<Context> c, GEOSGeometry* v) : context_(std::move(c)) {
  if (!v) throw std::runtime_error("GEOS: " + context_->error);
  value_ = std::shared_ptr<GEOSGeometry>(
      v, [c = context_](GEOSGeometry* g) { GEOSGeom_destroy_r(c->handle, g); });
}
Geometry::Geometry() : context_(context()) {
  *this = Geometry(context_,
                   GEOSGeom_createEmptyCollection_r(context_->handle, GEOS_GEOMETRYCOLLECTION));
}
Geometry Geometry::wkt(const std::string& text) {
  auto c = context();
  auto reader = GEOSWKTReader_create_r(c->handle);
  auto value = GEOSWKTReader_read_r(c->handle, reader, text.c_str());
  GEOSWKTReader_destroy_r(c->handle, reader);
  return Geometry(c, value);
}
Geometry Geometry::point(const Point& p) {
  if (!finite(p)) throw std::invalid_argument("Nonfinite geometry point");
  auto c = context();
  return Geometry(c, GEOSGeom_createPointFromXY_r(c->handle, p[0], p[1]));
}
Geometry Geometry::wkb(const std::string& bytes) {
  auto c=context();auto reader=GEOSWKBReader_create_r(c->handle);
  if(!reader)throw std::bad_alloc();
  auto value=GEOSWKBReader_read_r(c->handle,reader,
      reinterpret_cast<const unsigned char*>(bytes.data()),bytes.size());
  GEOSWKBReader_destroy_r(c->handle,reader);
  return Geometry(c,value);
}
bool Geometry::floatingXY() const {
  return GEOSGeom_getCoordinateDimension_r(context_->handle,value_.get())==2 &&
         GEOSGeom_getPrecision_r(context_->handle,value_.get())==0;
}
double Geometry::precisionScale() const {
  const auto* geometry=reinterpret_cast<const geos::geom::Geometry*>(value_.get());
  const auto* model=geometry->getPrecisionModel();return model->isFloating()?0.:model->getScale();
}
Geometry Geometry::wkbWithPrecisionScale(const std::string& bytes,double scale) {
  if(!std::isfinite(scale) || scale<0)throw std::invalid_argument("Invalid checkpoint precision scale");
  auto source=wkb(bytes);if(scale==0)return source;
  const auto* original=reinterpret_cast<const geos::geom::Geometry*>(source.value_.get());
  const geos::geom::PrecisionModel model(scale);
  auto factory=geos::geom::GeometryFactory::create(&model,original->getSRID());
  auto clone=factory->createGeometry(original);
  Geometry result(source.context_,reinterpret_cast<GEOSGeometry*>(clone.release()));
  if(result.wkb()!=source.wkb() || result.precisionScale()!=scale)
    throw std::runtime_error("Checkpoint precision restoration changed geometry");
  return result;
}
std::string Geometry::wkb() const {
  auto writer=GEOSWKBWriter_create_r(context_->handle);
  if(!writer)throw std::bad_alloc();
  const int dimension=GEOSGeom_getCoordinateDimension_r(context_->handle,value_.get());
  GEOSWKBWriter_setOutputDimension_r(context_->handle,writer,std::max(2,dimension));
  GEOSWKBWriter_setIncludeSRID_r(context_->handle,writer,1);
  size_t size=0;auto bytes=GEOSWKBWriter_write_r(context_->handle,writer,value_.get(),&size);
  GEOSWKBWriter_destroy_r(context_->handle,writer);
  if(!bytes)throw std::runtime_error(context_->error);
  std::string result;
  try {result.assign(reinterpret_cast<const char*>(bytes),size);}
  catch(...) {GEOSFree_r(context_->handle,bytes);throw;}
  GEOSFree_r(context_->handle,bytes);
  return result;
}
Geometry Geometry::line(const Cloud& points) {
  if (points.size() < 2) throw std::invalid_argument("Line requires at least two coordinates");
  auto c = context();
  auto s = GEOSCoordSeq_create_r(c->handle, points.size(), 2);
  for (size_t i = 0; i < points.size(); ++i) {
    if (!finite(points[i])) {
      GEOSCoordSeq_destroy_r(c->handle, s);
      throw std::invalid_argument("Nonfinite geometry line");
    }
    GEOSCoordSeq_setXY_r(c->handle, s, i, points[i][0], points[i][1]);
  }
  return Geometry(c, GEOSGeom_createLineString_r(c->handle, s));
}
Geometry Geometry::polygon(const Cloud& ring) {
  if (ring.size() < 3) return Geometry();
  auto c = context();
  Cloud p = ring;
  if (p.front() != p.back()) p.push_back(p.front());
  auto s = GEOSCoordSeq_create_r(c->handle, p.size(), 2);
  for (size_t i = 0; i < p.size(); ++i) {
    if (!finite(p[i])) {
      GEOSCoordSeq_destroy_r(c->handle, s);
      throw std::invalid_argument("Nonfinite polygon");
    }
    GEOSCoordSeq_setXY_r(c->handle, s, i, p[i][0], p[i][1]);
  }
  auto shell = GEOSGeom_createLinearRing_r(c->handle, s);
  return Geometry(c, GEOSGeom_createPolygon_r(c->handle, shell, nullptr, 0));
}
Geometry Geometry::box(double x0, double y0, double x1, double y1) {
  return polygon({{x0, y0, 0}, {x1, y0, 0}, {x1, y1, 0}, {x0, y1, 0}});
}
Geometry Geometry::unite(const std::vector<Geometry>& parts, double grid) {
  if (!std::isfinite(grid) || grid < 0) throw std::invalid_argument("Invalid union precision");
  if (parts.empty()) return Geometry();
  auto c = parts.front().context_;
  std::vector<GEOSGeometry*> raw;
  for (auto& p : parts) raw.push_back(GEOSGeom_clone_r(c->handle, p.value_.get()));
  Geometry collection(
      c, GEOSGeom_createCollection_r(c->handle, GEOS_GEOMETRYCOLLECTION, raw.data(), raw.size()));
  auto* result=grid > 0 ? GEOSUnaryUnionPrec_r(c->handle, collection.value_.get(), grid)
                       : GEOSUnaryUnion_r(c->handle, collection.value_.get());
  if(!result)collection.captureFailure("union",Geometry(),grid);
  return Geometry(c,result);
}
Geometry Geometry::uniteDelaunay(const Cloud& points,const std::vector<std::array<size_t,3>>& faces) {
  const auto* mode=std::getenv("TGS_DELAUNAY_UNION");
  if(mode && std::string(mode)=="original") {
    std::vector<Geometry> triangles;triangles.reserve(faces.size());
    for(const auto& f:faces)triangles.push_back(Geometry::polygon({points[f[0]],points[f[1]],points[f[2]]}));
    return Geometry::unite(triangles);
  }
  auto c=context();
  return Geometry(c,tgs_coverage_candidate::uniteDelaunay(c->handle,points,faces));
}
Geometry Geometry::intersection(const Geometry& o, double grid) const {
  if (!std::isfinite(grid) || grid < 0) throw std::invalid_argument("Invalid intersection precision");
  auto* result=grid > 0
      ? GEOSIntersectionPrec_r(context_->handle, value_.get(), o.value_.get(), grid)
      : GEOSIntersection_r(context_->handle, value_.get(), o.value_.get());
  if(!result)captureFailure("intersection",o,grid);
  return Geometry(context_,result);
}
Geometry Geometry::fillBoundedInteriorVoids(double span) const {
  if(!std::isfinite(span) || span<=0)throw std::invalid_argument("Positive finite void span required");
  const auto h=context_->handle;
  std::vector<GEOSGeometry*> output;
  bool changed=false;
  for(const auto& part:parts(GEOS_POLYGON)) {
    auto shell=GEOSGeom_clone_r(h,GEOSGetExteriorRing_r(h,part.value_.get()));
    std::vector<GEOSGeometry*> keep;
    const int count=GEOSGetNumInteriorRings_r(h,part.value_.get());
    for(int i=0;i<count;++i) {
      const auto* ring=GEOSGetInteriorRingN_r(h,part.value_.get(),i);
      double x0,y0,x1,y1;
      if(!GEOSGeom_getExtent_r(h,ring,&x0,&y0,&x1,&y1))throw std::runtime_error("Cannot measure interior void");
      // The bounding diagonal proves that every pair of boundary points is
      // within span. Exterior rings and every larger void stay unchanged.
      if(std::nextafter(std::hypot(x1-x0,y1-y0),INFINITY)>span)keep.push_back(GEOSGeom_clone_r(h,ring));
      else changed=true;
    }
    auto p=GEOSGeom_createPolygon_r(h,shell,keep.data(),keep.size());
    if(!p)throw std::runtime_error("Cannot complete bounded void");
    output.push_back(p);
  }
  auto* value=GEOSGeom_createCollection_r(h,GEOS_MULTIPOLYGON,output.data(),output.size());
  if(!value)throw std::runtime_error("Cannot store completed surface");
  Geometry result(context_,value);
  if(!changed)return *this;
  // A former hole can contain a separate supported island. Filling that
  // hole absorbs the island; union whole polygonal components only here.
  if(!result.valid())result=Geometry(context_,GEOSUnaryUnion_r(h,result.value_.get()));
  if(!result.valid())throw std::runtime_error("Bounded void completion invalidated surface");
  return result;
}
Geometry Geometry::difference(const Geometry& o, double grid) const {
  if (!std::isfinite(grid) || grid < 0) throw std::invalid_argument("Invalid difference precision");
  auto* result=grid > 0
      ? GEOSDifferencePrec_r(context_->handle, value_.get(), o.value_.get(), grid)
      : GEOSDifference_r(context_->handle, value_.get(), o.value_.get());
  if(!result)captureFailure("difference",o,grid);
  return Geometry(context_,result);
}
void Geometry::captureFailure(const char* operation,const Geometry& right,double grid) const {
  const auto* path=std::getenv("TGS_GEOMETRY_FAILURE_CAPTURE");if(!path)return;
  const auto error=context_->error;
  auto hex=[](const std::string& data) {const char* digits="0123456789abcdef";std::string output;
    output.reserve(2*data.size());for(unsigned char c:data){output+=digits[c>>4];output+=digits[c&15];}return output;};
  try {
    Json::Value record;record["operation"]=operation;record["error"]=error;record["output_grid_m"]=grid;
    record["left_wkb_hex"]=hex(wkb());record["right_wkb_hex"]=hex(right.wkb());
    record["left_precision_m"]=GEOSGeom_getPrecision_r(context_->handle,value_.get());
    record["right_precision_m"]=GEOSGeom_getPrecision_r(right.context_->handle,right.value_.get());
    record["left_precision_scale"]=precisionScale();record["right_precision_scale"]=right.precisionScale();
    std::ofstream file(path);file<<record<<'\n';
  }catch(...){} // Diagnostics must never replace the original geometry failure.
  context_->error=error;
}
Geometry Geometry::buffer(double d, int n, int join_style) const {
  if (join_style < 1 || join_style > 3) throw std::invalid_argument("Invalid buffer join style");
  return Geometry(context_, join_style == 1
                                ? GEOSBuffer_r(context_->handle, value_.get(), d, n)
                                : GEOSBufferWithStyle_r(context_->handle, value_.get(), d, n,
                                                        GEOSBUF_CAP_ROUND, join_style, 5.));
}
Geometry Geometry::simplify(double tolerance) const {
  return Geometry(context_,
                  GEOSTopologyPreserveSimplify_r(context_->handle, value_.get(), tolerance));
}
Geometry Geometry::convexHull() const {
  return Geometry(context_, GEOSConvexHull_r(context_->handle, value_.get()));
}
Geometry Geometry::makeValid() const {
  return Geometry(context_, GEOSMakeValid_r(context_->handle, value_.get()));
}
Geometry Geometry::boundary() const {
  return Geometry(context_, GEOSBoundary_r(context_->handle, value_.get()));
}
Geometry Geometry::precision(double d) const {
  return Geometry(
      context_, GEOSGeom_setPrecision_r(context_->handle, value_.get(), d, GEOS_PREC_VALID_OUTPUT));
}
Geometry Geometry::triangulate() const {
  return Geometry(context_, GEOSConstrainedDelaunayTriangulation_r(context_->handle, value_.get()));
}
const GEOSPreparedGeometry* Geometry::prepared() const {
  if (!prepared_) {
    auto ptr = GEOSPrepare_r(context_->handle, value_.get());
    if (!ptr) throw std::runtime_error(context_->error);
    prepared_ = std::shared_ptr<const GEOSPreparedGeometry>(
        ptr, [c = context_, v = value_](const GEOSPreparedGeometry* p) {
          GEOSPreparedGeom_destroy_r(c->handle, p);
        });
  }
  return prepared_.get();
}
bool Geometry::covers(const Geometry& o) const {
  auto r = GEOSPreparedCovers_r(context_->handle, prepared(), o.value_.get());
  if (r == 2) throw std::runtime_error(context_->error);
  return r;
}
bool Geometry::coversXY(const Point& p) const {
  if(!finite(p))throw std::invalid_argument("Nonfinite geometry point");
  // A finite point is covered iff it intersects the closed input set. The
  // XY API uses the same coordinate and boundary predicates without a point
  // allocation; Geometry::point also deliberately discards the Z coordinate.
  const auto r=GEOSPreparedIntersectsXY_r(context_->handle,prepared(),p[0],p[1]);
  if(r==2)throw std::runtime_error(context_->error);
  return r;
}
bool Geometry::intersects(const Geometry& o) const {
  auto r = GEOSPreparedIntersects_r(context_->handle, prepared(), o.value_.get());
  if (r == 2) throw std::runtime_error(context_->error);
  return r;
}
bool Geometry::empty() const {
  auto r = GEOSisEmpty_r(context_->handle, value_.get());
  if (r == 2) throw std::runtime_error(context_->error);
  return r;
}
bool Geometry::valid() const {
  auto r = GEOSisValid_r(context_->handle, value_.get());
  if (r == 2) throw std::runtime_error(context_->error);
  return r;
}
size_t Geometry::interiorRings() const {
  if (type() == GEOS_POLYGON) {
    int count = GEOSGetNumInteriorRings_r(context_->handle, value_.get());
    if (count < 0) throw std::runtime_error(context_->error);
    return count;
  }
  size_t count = 0;
  for (auto p : parts(GEOS_POLYGON)) count += p.interiorRings();
  return count;
}
double Geometry::area() const {
  double v;
  if (!GEOSArea_r(context_->handle, value_.get(), &v)) throw std::runtime_error(context_->error);
  return v;
}
double Geometry::length() const {
  double v;
  if (!GEOSLength_r(context_->handle, value_.get(), &v)) throw std::runtime_error(context_->error);
  return v;
}
double Geometry::distance(const Geometry& o) const {
  double v;
  if (!GEOSDistance_r(context_->handle, value_.get(), o.value_.get(), &v))
    throw std::runtime_error(context_->error);
  return v;
}
bool Geometry::distanceWithin(const Geometry& o,double tolerance) const {
  // This replaces only the old distance(o)<=tolerance predicate, including its
  // empty/unsupported/nonfinite semantics. Geometry remains immutable and ABI
  // compatible; only GEOS's exact facet index is reused between point queries.
  if(!std::isfinite(tolerance) || tolerance<0 || o.type()!=GEOS_POINT || o.empty())
    return distance(o)<=tolerance;
  double x=0,y=0;
  if(!GEOSGeomGetX_r(o.context_->handle,o.value_.get(),&x) ||
     !GEOSGeomGetY_r(o.context_->handle,o.value_.get(),&y) ||
     !std::isfinite(x) || !std::isfinite(y))return distance(o)<=tolerance;
  struct Eligible {std::weak_ptr<GEOSGeometry> owner;bool allowed;double coordinate_scale;};
  static thread_local std::unordered_map<const GEOSGeometry*,Eligible> eligibility;
  const auto* key=value_.get();
  auto found=eligibility.find(key);
  // Compare shared ownership, not merely the raw address: an allocator may
  // reuse a destroyed geometry address. Cache eviction never limits input.
  if(found==eligibility.end() || found->second.owner.owner_before(value_) ||
     value_.owner_before(found->second.owner)) {
    const int kind=type();
    const bool allowed=(kind==GEOS_POLYGON || kind==GEOS_MULTIPOLYGON) && !empty() && valid();
    double scale=1;
    if(allowed)for(double coordinate:bounds())scale=std::max(scale,std::abs(coordinate));
    if(eligibility.size()>=256)eligibility.clear();
    eligibility.erase(key);
    found=eligibility.emplace(key,Eligible{value_,allowed,scale}).first;
  }
  if(!found->second.allowed)return distance(o)<=tolerance;
  double indexed_distance=0;
  if(!GEOSPreparedDistance_r(context_->handle,prepared(),o.value_.get(),&indexed_distance))
    return distance(o)<=tolerance;
  // Numeric distance avoids PreparedDistanceWithin's envelope threshold
  // short circuits. At a rounding-sensitive boundary, retain the original
  // DistanceOp result rather than changing the closed threshold in either
  // direction. This is not a geometric buffer or an acceptance tolerance.
  const double scale=std::max({found->second.coordinate_scale,std::abs(x),std::abs(y),
      std::abs(indexed_distance),tolerance});
  const double roundoff=64*std::numeric_limits<double>::epsilon()*scale;
  if(!std::isfinite(indexed_distance) || std::abs(indexed_distance-tolerance)<=roundoff)
    return distance(o)<=tolerance;
  return indexed_distance<=tolerance;
}

double Geometry::hausdorffDistance(const Geometry& o) const {
  double v;
  if (!GEOSHausdorffDistance_r(context_->handle, value_.get(), o.value_.get(), &v))
    throw std::runtime_error(context_->error);
  return v;
}
std::array<double, 4> Geometry::bounds() const {
  std::array<double, 4> b{};
  if (!empty() && !GEOSGeom_getExtent_r(context_->handle, value_.get(), &b[0], &b[1], &b[2], &b[3]))
    throw std::runtime_error(context_->error);
  return b;
}

// Read-only envelopes of leaf components. Avoid cloning/serializing complex
// polygons merely to identify which local neighborhoods can be affected.
std::vector<std::array<double,4>> Geometry::componentBounds() const {
  std::vector<std::array<double,4>> out;
  std::vector<const GEOSGeometry*> todo{value_.get()};
  while(!todo.empty()){
    const auto* g=todo.back();todo.pop_back();
    const auto is_empty=GEOSisEmpty_r(context_->handle,g);
    if(is_empty==2)throw std::runtime_error(context_->error);
    if(is_empty)continue;
    const int t=GEOSGeomTypeId_r(context_->handle,g);
    if(t<0)throw std::runtime_error(context_->error);
    if(t<GEOS_MULTIPOINT){std::array<double,4> b;
      if(!GEOSGeom_getExtent_r(context_->handle,g,&b[0],&b[1],&b[2],&b[3]))throw std::runtime_error(context_->error);
      out.push_back(b);
    }else{
      const int n=GEOSGetNumGeometries_r(context_->handle,g);
      if(n<0)throw std::runtime_error(context_->error);
      for(int i=n;i-->0;){const auto* child=GEOSGetGeometryN_r(context_->handle,g,i);
        if(!child)throw std::runtime_error(context_->error);todo.push_back(child);}
    }
  }
  return out;
}

Cloud Geometry::coordinates() const {
  const GEOSGeometry* g = value_.get();
  if (type() == GEOS_POLYGON) g = GEOSGetExteriorRing_r(context_->handle, g);
  auto s = GEOSGeom_getCoordSeq_r(context_->handle, g);
  if (!s) return {};
  unsigned n = 0;
  GEOSCoordSeq_getSize_r(context_->handle, s, &n);
  Cloud out(n, Point{0, 0, 0});
  for (unsigned i = 0; i < n; ++i)
    GEOSCoordSeq_getXY_r(context_->handle, s, i, &out[i][0], &out[i][1]);
  return out;
}
Point Geometry::representative() const {
  auto p = Geometry(context_, GEOSPointOnSurface_r(context_->handle, value_.get())).coordinates();
  if (p.empty()) throw std::runtime_error("Empty representative point");
  return p[0];
}
Point Geometry::nearest(const Point& p) const {
  auto point = Geometry::point(p);
  auto s = GEOSNearestPoints_r(context_->handle, point.value_.get(), value_.get());
  if (!s) throw std::runtime_error(context_->error);
  Point out{0, 0, 0};
  GEOSCoordSeq_getXY_r(context_->handle, s, 1, &out[0], &out[1]);
  GEOSCoordSeq_destroy_r(context_->handle, s);
  return out;
}
Point Geometry::interpolate(double fraction) const {
  return Geometry(context_, GEOSInterpolateNormalized_r(context_->handle, value_.get(), fraction))
      .coordinates()
      .at(0);
}
int Geometry::type() const { return GEOSGeomTypeId_r(context_->handle, value_.get()); }
std::vector<Geometry> Geometry::parts(int selected) const {
  if (empty()) return {};
  auto t = type();
  if (t < GEOS_MULTIPOINT)
    return selected < 0 || t == selected ? std::vector<Geometry>{*this} : std::vector<Geometry>{};
  std::vector<Geometry> out;
  int n = GEOSGetNumGeometries_r(context_->handle, value_.get());
  for (int i = 0; i < n; ++i) {
    Geometry part(
        context_,
        GEOSGeom_clone_r(context_->handle, GEOSGetGeometryN_r(context_->handle, value_.get(), i)));
    auto p = part.parts(selected);
    out.insert(out.end(), p.begin(), p.end());
  }
  return out;
}
std::string Geometry::wkt() const {
  auto writer = GEOSWKTWriter_create_r(context_->handle);
  GEOSWKTWriter_setRoundingPrecision_r(context_->handle, writer, 17);
  auto v = GEOSWKTWriter_write_r(context_->handle, writer, value_.get());
  GEOSWKTWriter_destroy_r(context_->handle, writer);
  if (!v) throw std::runtime_error(context_->error);
  std::string out = v;
  GEOSFree_r(context_->handle, v);
  return out;
}
Geometry Geometry::halfPlane(double a, double b, double c) const {
  if (empty()) return *this;
  if (a == 0 && b == 0) return c <= 0 ? *this : Geometry();
  auto box = bounds();
  double x0 = box[0], y0 = box[1], x1 = box[2], y1 = box[3];
  double low = a * (a >= 0 ? x0 : x1) + b * (b >= 0 ? y0 : y1) + c,
         high = a * (a >= 0 ? x1 : x0) + b * (b >= 0 ? y1 : y0) + c;
  double error = 16 * std::numeric_limits<double>::epsilon() *
                 (std::abs(a) * std::max(std::abs(x0), std::abs(x1)) +
                  std::abs(b) * std::max(std::abs(y0), std::abs(y1)) + std::abs(c) + 1);
  if (high < -error) return *this;
  if (low > error) return Geometry();
  double pad = std::max({x1 - x0, y1 - y0, 1.});
  Cloud vertices{{x0 - pad, y0 - pad, 0},
                 {x1 + pad, y0 - pad, 0},
                 {x1 + pad, y1 + pad, 0},
                 {x0 - pad, y1 + pad, 0}},
      clipped;
  auto previous = vertices.back();
  double pv = a * previous[0] + b * previous[1] + c;
  for (auto current : vertices) {
    double cv = a * current[0] + b * current[1] + c;
    if ((pv <= 0) != (cv <= 0)) clipped.push_back(interpolate3(previous, current, pv / (pv - cv)));
    if (cv <= 0) clipped.push_back(current);
    previous = current;
    pv = cv;
  }
  return clipped.size() < 3 ? Geometry() : intersection(polygon(clipped));
}
Geometry Geometry::heightCompatible(const Point& p, const Point& r, double tol) const {
  double a = p[0] - r[0], b = p[1] - r[1], c = p[2] - r[2];
  if (std::abs(a) <= 1e-15 && std::abs(b) <= 1e-15 && std::abs(c) <= 1e-15) return *this;
  return halfPlane(a, b, c - tol).halfPlane(-a, -b, -c - tol);
}
Geometry Geometry::intersectionLine(const Point& d) const {
  double norm = std::hypot(d[0], d[1]);
  if (norm < 1e-8 || empty()) return Geometry();
  Point p{-d[2] * d[0] / (norm * norm), -d[2] * d[1] / (norm * norm), 0},
      dir{-d[1] / norm, d[0] / norm, 0};
  auto b = bounds();
  double extent = 0;
  for (double x : {b[0], b[2]})
    for (double y : {b[1], b[3]}) extent = std::max(extent, std::hypot(x - p[0], y - p[1]) + 1);
  return intersection(line({{p[0] - extent * dir[0], p[1] - extent * dir[1], 0},
                            {p[0] + extent * dir[0], p[1] + extent * dir[1], 0}}));
}
double planeHeight(const Point& p, const Point& x) { return x[0] * p[0] + x[1] * p[1] + p[2]; }
double distance3(const Point& a, const Point& b) {
  return std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) +
                   (a[2] - b[2]) * (a[2] - b[2]));
}
Point interpolate3(const Point& a, const Point& b, double t) {
  return {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])};
}
}  // namespace tgs
