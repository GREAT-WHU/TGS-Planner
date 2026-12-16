#include "tgs/triangulation.hpp"
extern "C" {
#include <libqhull_r/qhull_ra.h>
}
#include <cstdio>
#include <limits>
#include <stdexcept>
namespace tgs {
std::vector<std::array<size_t, 3>> triangulateXY(const Cloud& points) {
  if (points.size() > size_t(std::numeric_limits<int>::max()))
    throw std::invalid_argument("Too many triangulation observations");
  std::vector<double> xy;
  xy.reserve(points.size() * 2);
  for (auto p : points) {
    if (!finite(p)) throw std::invalid_argument("Nonfinite triangulation observation");
    xy.push_back(p[0]);
    xy.push_back(p[1]);
  }
  if (points.size() < 3) return {};
  qhT instance;
  qhT* qh = &instance;
  FILE* errors = std::tmpfile();
  if (!errors) throw std::runtime_error("Cannot allocate Qhull diagnostic stream");
  qh_zero(qh, errors);
  char flags[] = "qhull d Qbb Qc Qz Q12 Qt";
  const int code = qh_new_qhull(qh, 2, static_cast<int>(points.size()), xy.data(), False, flags,
                                nullptr, errors);
  std::vector<std::array<size_t, 3>> faces;
  if (!code) {
    facetT* facet;
    vertexT* vertex;
    vertexT** vertexp;
    FORALLfacets {
      if (facet->upperdelaunay) continue;
      std::array<size_t, 3> face;
      int n = 0;
      bool valid = true;
      FOREACHvertex_(facet->vertices) {
        int id = qh_pointid(qh, vertex->point);
        if (id < 0 || size_t(id) >= points.size() || n >= 3) {
          valid = false;
          break;
        }
        face[n++] = id;
      }
      if (valid && n == 3) faces.push_back(face);
    }
  }
  qh_freeqhull(qh, !qh_ALL);
  int curlong, totlong;
  qh_memfreeshort(qh, &curlong, &totlong);
  std::fclose(errors);
  if (code == qh_ERRmem) throw std::bad_alloc();
  return faces;
}
}  // namespace tgs
