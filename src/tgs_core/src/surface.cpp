#include "tgs_core/surface.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <regex>
#include <sstream>
#include <stdexcept>

#include <zlib.h>

namespace tgs_core {
namespace {

constexpr char kMagic[8] = {'T', 'G', 'S', 'S', 'U', 'R', 'F', '\x01'};
constexpr std::size_t kPrefixSize = 8 + 8 + 8 + 16 + 32 + 4;  // 76 bytes
constexpr std::size_t kMaxPayloadBytes = 512ULL * 1024ULL * 1024ULL;

template <typename T>
void WriteLE(std::vector<std::uint8_t>& buf, T value) {
  std::uint8_t tmp[sizeof(T)];
  std::memcpy(tmp, &value, sizeof(T));
  buf.insert(buf.end(), tmp, tmp + sizeof(T));
}

template <typename T>
T ReadLE(const std::uint8_t* ptr) {
  T value;
  std::memcpy(&value, ptr, sizeof(T));
  return value;
}

void EncodeColumnBytes(const std::uint8_t* raw, std::size_t rows, std::size_t width,
                       std::size_t itemsize, std::vector<std::uint8_t>& out) {
  const std::size_t row_bytes = width * itemsize;
  std::vector<std::uint8_t> work(raw, raw + rows * row_bytes);
  if (itemsize == 4 && rows > 0) {
    auto* u32 = reinterpret_cast<std::uint32_t*>(work.data());
    for (std::size_t r = rows; r-- > 1;) {
      for (std::size_t c = 0; c < width; ++c) {
        u32[r * width + c] = u32[r * width + c] - u32[(r - 1) * width + c];
      }
    }
  }
  const std::size_t base = out.size();
  out.resize(base + rows * row_bytes);
  for (std::size_t r = 0; r < rows; ++r) {
    for (std::size_t b = 0; b < row_bytes; ++b) {
      out[base + b * rows + r] = work[r * row_bytes + b];
    }
  }
}

void DecodeColumnBytes(const std::uint8_t* src, std::size_t rows, std::size_t width,
                       std::size_t itemsize, std::vector<std::uint8_t>& out) {
  const std::size_t row_bytes = width * itemsize;
  out.resize(rows * row_bytes);
  for (std::size_t r = 0; r < rows; ++r) {
    for (std::size_t b = 0; b < row_bytes; ++b) {
      out[r * row_bytes + b] = src[b * rows + r];
    }
  }
  if (itemsize == 4 && rows > 1) {
    auto* u32 = reinterpret_cast<std::uint32_t*>(out.data());
    for (std::size_t r = 1; r < rows; ++r) {
      for (std::size_t c = 0; c < width; ++c) {
        u32[r * width + c] += u32[(r - 1) * width + c];
      }
    }
  }
}

struct NpyArray {
  std::string descr;
  std::vector<std::size_t> shape;
  std::vector<std::uint8_t> data;
};

NpyArray ReadNpyFile(const std::filesystem::path& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("Cannot open NPY file: " + path.string());
  char magic[8];
  if (!in.read(magic, 8) || std::memcmp(magic, "\x93NUMPY", 6) != 0) {
    throw std::runtime_error("Invalid NPY magic in: " + path.string());
  }
  const unsigned char major = static_cast<unsigned char>(magic[6]);
  std::uint32_t hlen = 0;
  if (major == 1) {
    std::uint8_t b[2];
    if (!in.read(reinterpret_cast<char*>(b), 2))
      throw std::runtime_error("Truncated NPY v1 header: " + path.string());
    hlen = static_cast<std::uint32_t>(b[0]) | (static_cast<std::uint32_t>(b[1]) << 8);
  } else if (major == 2) {
    std::uint8_t b[4];
    if (!in.read(reinterpret_cast<char*>(b), 4))
      throw std::runtime_error("Truncated NPY v2 header: " + path.string());
    hlen = ReadLE<std::uint32_t>(b);
  } else {
    throw std::runtime_error("Unsupported NPY version in: " + path.string());
  }
  std::string header(hlen, '\0');
  if (!in.read(header.data(), hlen))
    throw std::runtime_error("Truncated NPY header text: " + path.string());

  NpyArray arr;
  std::smatch m;
  if (!std::regex_search(header, m, std::regex("'descr'\\s*:\\s*'([^']+)'")))
    throw std::runtime_error("Missing descr in NPY header: " + path.string());
  arr.descr = m[1].str();
  if (header.find("'fortran_order': True") != std::string::npos)
    throw std::runtime_error("Fortran-order NPY not supported: " + path.string());
  if (!std::regex_search(header, m, std::regex("'shape'\\s*:\\s*\\(([^\\)]*)\\)")))
    throw std::runtime_error("Missing shape in NPY header: " + path.string());
  std::stringstream ss(m[1].str());
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    tok.erase(std::remove_if(tok.begin(), tok.end(), ::isspace), tok.end());
    if (!tok.empty()) arr.shape.push_back(std::stoull(tok));
  }

  std::size_t elem_size = 0;
  if (arr.descr == "<f8") elem_size = 8;
  else if (arr.descr == "<f4") elem_size = 4;
  else if (arr.descr == "<u8" || arr.descr == "<i8") elem_size = 8;
  else if (arr.descr == "<u4" || arr.descr == "<i4") elem_size = 4;
  else if (arr.descr == "|u1" || arr.descr == "u1") elem_size = 1;
  else throw std::runtime_error("Unsupported NPY dtype " + arr.descr + " in " + path.string());

  std::size_t count = 1;
  for (std::size_t d : arr.shape) count *= d;
  arr.data.resize(count * elem_size);
  if (count > 0 && !in.read(reinterpret_cast<char*>(arr.data.data()), arr.data.size()))
    throw std::runtime_error("Truncated NPY payload: " + path.string());
  return arr;
}

std::uint32_t ReadUintElem(const NpyArray& a, std::size_t idx) {
  if (a.descr == "<u8") {
    std::uint64_t v = ReadLE<std::uint64_t>(a.data.data() + idx * 8);
    if (v > std::numeric_limits<std::uint32_t>::max()) throw std::runtime_error("uint32 overflow");
    return static_cast<std::uint32_t>(v);
  }
  if (a.descr == "<u4") return ReadLE<std::uint32_t>(a.data.data() + idx * 4);
  if (a.descr == "<i8") {
    std::int64_t v = ReadLE<std::int64_t>(a.data.data() + idx * 8);
    if (v < 0 || v > std::numeric_limits<std::uint32_t>::max()) throw std::runtime_error("uint32 range");
    return static_cast<std::uint32_t>(v);
  }
  throw std::runtime_error("Unexpected unsigned NPY dtype: " + a.descr);
}

std::int32_t ReadIntElem(const NpyArray& a, std::size_t idx) {
  if (a.descr == "<i8") {
    std::int64_t v = ReadLE<std::int64_t>(a.data.data() + idx * 8);
    if (v < std::numeric_limits<std::int32_t>::min() || v > std::numeric_limits<std::int32_t>::max())
      throw std::runtime_error("int32 overflow");
    return static_cast<std::int32_t>(v);
  }
  if (a.descr == "<i4") return ReadLE<std::int32_t>(a.data.data() + idx * 4);
  throw std::runtime_error("Unexpected signed NPY dtype: " + a.descr);
}

}  // namespace

void Surface::Validate() const {
  if (!(resolution > 0.0 && resolution <= 10.0 && max_step > 0.0 && max_step <= 2.0))
    throw std::runtime_error("Surface: invalid metric metadata");
  if (frame.empty() || frame.size() > 31)
    throw std::runtime_error("Surface: invalid frame id");
  if (vertices.empty() || faces.empty() || cells.empty())
    throw std::runtime_error("Surface: incomplete surface map");

  const std::size_t nv = vertices.size();
  const std::size_t nc = cells.size();
  for (const auto& v : vertices) {
    if (!v.allFinite() || v.cwiseAbs().maxCoeff() > 1e7)
      throw std::runtime_error("Surface: non-finite or out-of-range vertex");
  }
  for (const auto& c : cells) {
    if (c.sheet < 0 || c.evidence < 0 || std::abs(c.gx) > 100000000 || std::abs(c.gy) > 100000000)
      throw std::runtime_error("Surface: invalid cell metadata");
  }
  for (const auto& f : faces) {
    if (f.owner >= nc) throw std::runtime_error("Surface: invalid face owner");
    const auto& cell = cells[f.owner];
    for (std::uint32_t vi : f.vertices) {
      if (vi >= nv) throw std::runtime_error("Surface: invalid vertex index");
      const double dx = vertices[vi].x() / resolution - static_cast<double>(cell.gx);
      const double dy = vertices[vi].y() / resolution - static_cast<double>(cell.gy);
      if (dx < -1e-5 || dx > 1.0 + 1e-5 || dy < -1e-5 || dy > 1.0 + 1e-5) {
        throw std::runtime_error("Surface: triangle vertex outside owning cell");
      }
    }
  }
  for (const auto& e : links) {
    if (e.a >= nc || e.b >= nc || e.is_step > 1)
      throw std::runtime_error("Surface: invalid link");
    const int manhattan = std::abs(cells[e.a].gx - cells[e.b].gx) +
                          std::abs(cells[e.a].gy - cells[e.b].gy);
    if (manhattan != 1)
      throw std::runtime_error("Surface: link connects non-adjacent cells");
  }
}

Surface Surface::Load(const std::string& path, const std::string& default_frame) {
  std::filesystem::path p(path);
  if (std::filesystem::is_directory(p)) {
    return LoadV4Directory(path, default_frame);
  }
  return LoadTgsFile(path);
}

Surface Surface::LoadV4Directory(const std::string& dir, const std::string& frame_id) {
  std::filesystem::path root(dir);
  std::filesystem::path map_dir = std::filesystem::exists(root / "map") ? (root / "map") : root;

  Surface s;
  s.frame = frame_id;
  s.resolution = 0.10;
  s.max_step = 0.22;

  const auto run_result = root / "RUN_RESULT.json";
  if (std::filesystem::exists(run_result)) {
    std::ifstream jf(run_result);
    std::stringstream buf;
    buf << jf.rdbuf();
    std::string text = buf.str();
    std::smatch m;
    if (std::regex_search(text, m, std::regex("\"resolution\"\\s*:\\s*([0-9\\.eE+-]+)"))) {
      s.resolution = std::stod(m[1].str());
    }
    if (std::regex_search(text, m, std::regex("\"max_step_m\"\\s*:\\s*([0-9\\.eE+-]+)"))) {
      s.max_step = std::stod(m[1].str());
    }
  }

  const auto v_arr = ReadNpyFile(map_dir / "vertices.npy");
  const auto t_arr = ReadNpyFile(map_dir / "triangles.npy");
  const auto o_arr = ReadNpyFile(map_dir / "owners.npy");
  const auto c_arr = ReadNpyFile(map_dir / "costs.npy");
  const auto cs_path = map_dir / "cost_status.npy";
  const bool has_cs = std::filesystem::exists(cs_path);
  const auto cs_arr = has_cs ? ReadNpyFile(cs_path) : NpyArray{};
  const auto cell_arr = ReadNpyFile(map_dir / "evidence_cells.npy");
  const auto link_arr = ReadNpyFile(map_dir / "evidence_links.npy");

  if (v_arr.shape.size() != 2 || v_arr.shape[1] != 3 || v_arr.descr != "<f8")
    throw std::runtime_error("Unexpected vertices.npy layout");
  const std::size_t nv = v_arr.shape[0];
  s.vertices.resize(nv);
  for (std::size_t i = 0; i < nv; ++i) {
    const std::uint8_t* ptr = v_arr.data.data() + i * 24;
    s.vertices[i] = Eigen::Vector3d(ReadLE<double>(ptr), ReadLE<double>(ptr + 8), ReadLE<double>(ptr + 16));
  }

  if (t_arr.shape.size() != 2 || t_arr.shape[1] != 3)
    throw std::runtime_error("Unexpected triangles.npy layout");
  const std::size_t nf = t_arr.shape[0];
  if (o_arr.shape.empty() || o_arr.shape[0] != nf || c_arr.shape.empty() || c_arr.shape[0] != nf)
    throw std::runtime_error("Face column count mismatch in v4 map");
  s.faces.resize(nf);
  for (std::size_t i = 0; i < nf; ++i) {
    s.faces[i].vertices[0] = ReadUintElem(t_arr, i * 3 + 0);
    s.faces[i].vertices[1] = ReadUintElem(t_arr, i * 3 + 1);
    s.faces[i].vertices[2] = ReadUintElem(t_arr, i * 3 + 2);
    s.faces[i].owner = ReadUintElem(o_arr, i);
    s.faces[i].cost = c_arr.data[i];
    s.faces[i].status = has_cs ? cs_arr.data[i] : 0;
  }

  if (cell_arr.shape.size() != 2 || cell_arr.shape[1] < 5)
    throw std::runtime_error("Unexpected evidence_cells.npy layout");
  const std::size_t nc = cell_arr.shape[0];
  const std::size_t cols = cell_arr.shape[1];
  s.cells.resize(nc);
  for (std::size_t i = 0; i < nc; ++i) {
    s.cells[i].gx = ReadIntElem(cell_arr, i * cols + 0);
    s.cells[i].gy = ReadIntElem(cell_arr, i * cols + 1);
    s.cells[i].sheet = ReadIntElem(cell_arr, i * cols + 2);
    s.cells[i].evidence = ReadIntElem(cell_arr, i * cols + 4);
  }

  if (link_arr.shape.size() == 2 && link_arr.shape[1] == 3) {
    const std::size_t ne = link_arr.shape[0];
    s.links.resize(ne);
    for (std::size_t i = 0; i < ne; ++i) {
      s.links[i].a = ReadUintElem(link_arr, i * 3 + 0);
      s.links[i].b = ReadUintElem(link_arr, i * 3 + 1);
      s.links[i].is_step = ReadUintElem(link_arr, i * 3 + 2);
    }
  }

  s.Validate();
  return s;
}

void Surface::SaveTgsFile(const std::string& path) const {
  Validate();

  const std::size_t nv = vertices.size();
  const std::size_t nf = faces.size();
  const std::size_t nc = cells.size();
  const std::size_t ne = links.size();

  std::vector<double> v_col(nv * 3);
  for (std::size_t i = 0; i < nv; ++i) {
    v_col[3 * i + 0] = vertices[i].x();
    v_col[3 * i + 1] = vertices[i].y();
    v_col[3 * i + 2] = vertices[i].z();
  }
  std::vector<std::uint32_t> f_col(nf * 4);
  std::vector<std::uint8_t> b_col(nf * 2);
  for (std::size_t i = 0; i < nf; ++i) {
    f_col[4 * i + 0] = faces[i].vertices[0];
    f_col[4 * i + 1] = faces[i].vertices[1];
    f_col[4 * i + 2] = faces[i].vertices[2];
    f_col[4 * i + 3] = faces[i].owner;
    b_col[2 * i + 0] = faces[i].cost;
    b_col[2 * i + 1] = faces[i].status;
  }
  std::vector<std::int32_t> c_col(nc * 4);
  for (std::size_t i = 0; i < nc; ++i) {
    c_col[4 * i + 0] = cells[i].gx;
    c_col[4 * i + 1] = cells[i].gy;
    c_col[4 * i + 2] = cells[i].sheet;
    c_col[4 * i + 3] = cells[i].evidence;
  }
  std::vector<std::uint32_t> e_col(ne * 3);
  for (std::size_t i = 0; i < ne; ++i) {
    e_col[3 * i + 0] = links[i].a;
    e_col[3 * i + 1] = links[i].b;
    e_col[3 * i + 2] = links[i].is_step;
  }

  std::vector<std::uint8_t> raw;
  raw.reserve(nv * 24 + nf * 18 + nc * 16 + ne * 12);
  EncodeColumnBytes(reinterpret_cast<const std::uint8_t*>(v_col.data()), nv, 3, 8, raw);
  EncodeColumnBytes(reinterpret_cast<const std::uint8_t*>(f_col.data()), nf, 4, 4, raw);
  EncodeColumnBytes(b_col.data(), nf, 2, 1, raw);
  EncodeColumnBytes(reinterpret_cast<const std::uint8_t*>(c_col.data()), nc, 4, 4, raw);
  EncodeColumnBytes(reinterpret_cast<const std::uint8_t*>(e_col.data()), ne, 3, 4, raw);

  uLongf comp_bound = compressBound(static_cast<uLong>(raw.size()));
  std::vector<std::uint8_t> packed(comp_bound);
  uLongf comp_len = comp_bound;
  if (compress2(packed.data(), &comp_len, raw.data(), static_cast<uLong>(raw.size()), 6) != Z_OK) {
    throw std::runtime_error("zlib compression failed while saving .tgs");
  }
  packed.resize(comp_len);
  if (packed.size() > kMaxPayloadBytes) throw std::runtime_error("Compressed .tgs exceeds budget");

  std::vector<std::uint8_t> prefix;
  prefix.reserve(kPrefixSize);
  prefix.insert(prefix.end(), kMagic, kMagic + 8);
  WriteLE<double>(prefix, resolution);
  WriteLE<double>(prefix, max_step);
  WriteLE<std::uint32_t>(prefix, static_cast<std::uint32_t>(nv));
  WriteLE<std::uint32_t>(prefix, static_cast<std::uint32_t>(nf));
  WriteLE<std::uint32_t>(prefix, static_cast<std::uint32_t>(nc));
  WriteLE<std::uint32_t>(prefix, static_cast<std::uint32_t>(ne));
  std::uint8_t frame_buf[32]{};
  std::memcpy(frame_buf, frame.data(), std::min<std::size_t>(frame.size(), 31));
  prefix.insert(prefix.end(), frame_buf, frame_buf + 32);
  WriteLE<std::uint32_t>(prefix, static_cast<std::uint32_t>(packed.size()));

  uLong crc = crc32(0L, Z_NULL, 0);
  crc = crc32(crc, prefix.data(), static_cast<uInt>(prefix.size()));
  crc = crc32(crc, packed.data(), static_cast<uInt>(packed.size()));
  const std::uint32_t crc_u32 = static_cast<std::uint32_t>(crc);

  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out) throw std::runtime_error("Cannot open .tgs for writing: " + path);
  out.write(reinterpret_cast<const char*>(prefix.data()), prefix.size());
  out.write(reinterpret_cast<const char*>(&crc_u32), 4);
  out.write(reinterpret_cast<const char*>(packed.data()), packed.size());
  out.close();
  if (!out) throw std::runtime_error("Failed writing .tgs: " + path);
}

Surface Surface::LoadTgsFile(const std::string& path) {
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  if (!in) throw std::runtime_error("Cannot open .tgs file: " + path);
  const std::size_t file_size = static_cast<std::size_t>(in.tellg());
  if (file_size < kPrefixSize + 4) throw std::runtime_error("Truncated .tgs header: " + path);
  in.seekg(0, std::ios::beg);

  std::vector<std::uint8_t> prefix(kPrefixSize);
  in.read(reinterpret_cast<char*>(prefix.data()), kPrefixSize);
  if (std::memcmp(prefix.data(), kMagic, 8) != 0)
    throw std::runtime_error("Unsupported .tgs magic: " + path);

  Surface s;
  s.resolution = ReadLE<double>(prefix.data() + 8);
  s.max_step = ReadLE<double>(prefix.data() + 16);
  const std::uint32_t nv = ReadLE<std::uint32_t>(prefix.data() + 24);
  const std::uint32_t nf = ReadLE<std::uint32_t>(prefix.data() + 28);
  const std::uint32_t nc = ReadLE<std::uint32_t>(prefix.data() + 32);
  const std::uint32_t ne = ReadLE<std::uint32_t>(prefix.data() + 36);
  const char* frame_raw = reinterpret_cast<const char*>(prefix.data() + 40);
  s.frame = std::string(frame_raw, strnlen(frame_raw, 32));
  const std::uint32_t packed_len = ReadLE<std::uint32_t>(prefix.data() + 72);

  const std::size_t expected_raw = std::size_t(nv) * 24 + std::size_t(nf) * 18 +
                                   std::size_t(nc) * 16 + std::size_t(ne) * 12;
  if (packed_len > kMaxPayloadBytes || expected_raw > kMaxPayloadBytes ||
      file_size != kPrefixSize + 4 + packed_len) {
    throw std::runtime_error("Malformed .tgs payload length: " + path);
  }

  std::uint32_t stored_crc = 0;
  in.read(reinterpret_cast<char*>(&stored_crc), 4);
  std::vector<std::uint8_t> packed(packed_len);
  in.read(reinterpret_cast<char*>(packed.data()), packed_len);

  uLong crc = crc32(0L, Z_NULL, 0);
  crc = crc32(crc, prefix.data(), static_cast<uInt>(prefix.size()));
  crc = crc32(crc, packed.data(), static_cast<uInt>(packed.size()));
  if (static_cast<std::uint32_t>(crc) != stored_crc)
    throw std::runtime_error("CRC mismatch in .tgs file: " + path);

  std::vector<std::uint8_t> raw(expected_raw);
  uLongf dest_len = static_cast<uLongf>(expected_raw);
  if (uncompress(raw.data(), &dest_len, packed.data(), packed_len) != Z_OK ||
      dest_len != expected_raw) {
    throw std::runtime_error("zlib decompression failed in .tgs: " + path);
  }

  const std::uint8_t* cursor = raw.data();
  std::vector<std::uint8_t> col;

  DecodeColumnBytes(cursor, nv, 3, 8, col);
  cursor += std::size_t(nv) * 24;
  s.vertices.resize(nv);
  for (std::size_t i = 0; i < nv; ++i) {
    const auto* p = col.data() + i * 24;
    s.vertices[i] = Eigen::Vector3d(ReadLE<double>(p), ReadLE<double>(p + 8), ReadLE<double>(p + 16));
  }

  DecodeColumnBytes(cursor, nf, 4, 4, col);
  cursor += std::size_t(nf) * 16;
  std::vector<std::uint8_t> bcol;
  DecodeColumnBytes(cursor, nf, 2, 1, bcol);
  cursor += std::size_t(nf) * 2;
  s.faces.resize(nf);
  for (std::size_t i = 0; i < nf; ++i) {
    const auto* p = col.data() + i * 16;
    s.faces[i].vertices[0] = ReadLE<std::uint32_t>(p + 0);
    s.faces[i].vertices[1] = ReadLE<std::uint32_t>(p + 4);
    s.faces[i].vertices[2] = ReadLE<std::uint32_t>(p + 8);
    s.faces[i].owner = ReadLE<std::uint32_t>(p + 12);
    s.faces[i].cost = bcol[2 * i + 0];
    s.faces[i].status = bcol[2 * i + 1];
  }

  DecodeColumnBytes(cursor, nc, 4, 4, col);
  cursor += std::size_t(nc) * 16;
  s.cells.resize(nc);
  for (std::size_t i = 0; i < nc; ++i) {
    const auto* p = col.data() + i * 16;
    s.cells[i].gx = ReadLE<std::int32_t>(p + 0);
    s.cells[i].gy = ReadLE<std::int32_t>(p + 4);
    s.cells[i].sheet = ReadLE<std::int32_t>(p + 8);
    s.cells[i].evidence = ReadLE<std::int32_t>(p + 12);
  }

  DecodeColumnBytes(cursor, ne, 3, 4, col);
  s.links.resize(ne);
  for (std::size_t i = 0; i < ne; ++i) {
    const auto* p = col.data() + i * 12;
    s.links[i].a = ReadLE<std::uint32_t>(p + 0);
    s.links[i].b = ReadLE<std::uint32_t>(p + 4);
    s.links[i].is_step = ReadLE<std::uint32_t>(p + 8);
  }

  s.Validate();
  return s;
}

}  // namespace tgs_core
