#pragma once
#include "tgs/core.hpp"
#include <geos_c.h>
#include <memory>
#include <string>

namespace tgs {
// Immutable finite geometry. The owning GEOS context travels with each object.
// A planner instance is used serially; separate planners own separate contexts.
class Geometry {
 public:
  Geometry();
  static Geometry wkt(const std::string& text);
  static Geometry point(const Point& p);
  static Geometry line(const Cloud& points);
  static Geometry polygon(const Cloud& ring);
  static Geometry box(double x0, double y0, double x1, double y1);
  static Geometry unite(const std::vector<Geometry>& parts, double grid = 0);
  Geometry intersection(const Geometry& other, double grid = 0) const;
  Geometry difference(const Geometry& other, double grid = 0) const;
  Geometry buffer(double distance, int segments = 16, int join_style = 1) const;
  Geometry boundary() const;
  Geometry simplify(double tolerance) const;
  Geometry convexHull() const;
  Geometry makeValid() const;
  Geometry precision(double grid) const;
  Geometry triangulate() const;
  Geometry halfPlane(double a, double b, double c) const;
  Geometry heightCompatible(const Point& a, const Point& b, double tolerance) const;
  Geometry intersectionLine(const Point& plane_delta) const;
  bool covers(const Geometry& other) const;
  bool intersects(const Geometry& other) const;
  bool empty() const;
  bool valid() const;
  double area() const;
  size_t interiorRings() const;
  double length() const;
  double distance(const Geometry& other) const;
  double hausdorffDistance(const Geometry& other) const;
  std::array<double, 4> bounds() const;
  Point representative() const;
  Point nearest(const Point& point) const;
  Point interpolate(double fraction) const;
  Cloud coordinates() const;
  std::vector<Geometry> parts(int type = -1) const;
  std::string wkt() const;
  int type() const;

 private:
  struct Context;
  std::shared_ptr<Context> context_;
  std::shared_ptr<GEOSGeometry> value_;
  mutable std::shared_ptr<const GEOSPreparedGeometry> prepared_;
  const GEOSPreparedGeometry* prepared() const;
  Geometry(std::shared_ptr<Context> context, GEOSGeometry* value);
  static std::shared_ptr<Context> context();
};
double planeHeight(const Point& plane, const Point& point);
double distance3(const Point& first, const Point& last);
Point interpolate3(const Point& first, const Point& last, double t);
}  // namespace tgs
