#include "tgs/global_planner.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace tgs {
namespace {
size_t integer(const std::string& s) {
  size_t pos = 0;
  auto v = std::stoull(s, &pos);
  if (s.empty() || s[0] == '-' || pos != s.size() ||
      v > std::numeric_limits<size_t>::max())
    throw std::invalid_argument("Invalid PCD size");
  return v;
}
size_t product(size_t a, size_t b) {
  if (a && b > std::numeric_limits<size_t>::max() / a)
    throw std::overflow_error("PCD dimensions exceed addressable storage");
  return a * b;
}
size_t remaining(std::istream& in) {
  const auto begin = in.tellg();
  in.seekg(0, std::ios::end);
  const auto end = in.tellg();
  if (begin < 0 || end < begin)
    throw std::runtime_error("Cannot determine PCD payload length");
  in.seekg(begin);
  return static_cast<size_t>(end - begin);
}
std::vector<unsigned char> bytes(std::istream& in, size_t count) {
  if (count > std::vector<unsigned char>().max_size() ||
      count > static_cast<size_t>(std::numeric_limits<std::streamsize>::max()))
    throw std::overflow_error("PCD payload exceeds addressable storage");
  if (count > remaining(in)) throw std::runtime_error("Truncated PCD payload");
  std::vector<unsigned char> out(count);
  if (!in.read(reinterpret_cast<char*>(out.data()), count))
    throw std::runtime_error("Truncated PCD payload");
  return out;
}
std::uint32_t little32(const unsigned char* p) {
  return std::uint32_t(p[0]) | (std::uint32_t(p[1]) << 8) | (std::uint32_t(p[2]) << 16) |
         (std::uint32_t(p[3]) << 24);
}
std::vector<unsigned char> lzf(const std::vector<unsigned char>& input, size_t expected) {
  // Validate the encoded length before reserving a header-declared output buffer.
  size_t cursor = 0, decoded = 0;
  while (cursor < input.size()) {
    const auto ctrl = input[cursor++];
    size_t length = (ctrl < 32) ? ctrl + 1 : ctrl >> 5;
    if (ctrl < 32) {
      if (length > input.size() - cursor) throw std::runtime_error("Invalid LZF literal");
      cursor += length;
    } else {
      if (length == 7) {
        if (cursor == input.size()) throw std::runtime_error("Truncated LZF length");
        length += input[cursor++];
      }
      if (cursor == input.size()) throw std::runtime_error("Truncated LZF offset");
      const size_t back = ((ctrl & 31) << 8) + input[cursor++] + 1;
      if (back > decoded) throw std::runtime_error("Invalid LZF reference");
      length += 2;
    }
    if (length > expected - decoded) throw std::runtime_error("Invalid LZF decoded length");
    decoded += length;
  }
  if (decoded != expected) throw std::runtime_error("LZF length mismatch");
  std::vector<unsigned char> out;
  out.reserve(expected);
  size_t i = 0;
  while (i < input.size()) {
    auto ctrl = input[i++];
    if (ctrl < 32) {
      size_t len = ctrl + 1;
      if (len > input.size() - i || len > expected - out.size())
        throw std::runtime_error("Invalid LZF literal");
      out.insert(out.end(), input.begin() + i, input.begin() + i + len);
      i += len;
    } else {
      size_t len = ctrl >> 5, back = (ctrl & 31) << 8;
      if (len == 7) {
        if (i >= input.size()) throw std::runtime_error("Truncated LZF length");
        len += input[i++];
      }
      if (i >= input.size()) throw std::runtime_error("Truncated LZF offset");
      back += input[i++] + 1;
      len += 2;
      if (back > out.size() || len > expected - out.size())
        throw std::runtime_error("Invalid LZF reference");
      size_t ref = out.size() - back;
      for (size_t k = 0; k < len; ++k) out.push_back(out[ref + k]);
    }
  }
  if (out.size() != expected) throw std::runtime_error("LZF length mismatch");
  return out;
}
double scalar(const unsigned char* b, size_t size, const std::string& type) {
  std::uint64_t value = 0;
  for (size_t i = 0; i < size; ++i) value |= std::uint64_t(b[i]) << (8 * i);
  if (type == "F" && size == 4) {
    std::uint32_t u = value;
    float v;
    std::memcpy(&v, &u, 4);
    return v;
  }
  if (type == "F" && size == 8) {
    double v;
    std::memcpy(&v, &value, 8);
    return v;
  }
  if (type == "U") return value;
  if (type == "I") {
    if (size < 8 && (value & (std::uint64_t(1) << (size * 8 - 1))))
      value |= (~std::uint64_t(0)) << (size * 8);
    std::int64_t v;
    std::memcpy(&v, &value, 8);
    return v;
  }
  throw std::invalid_argument("Unsupported PCD scalar type");
}
}  // namespace
Cloud readPcd(const std::string& path) { return readPcdColumns(path, {}, nullptr); }
Cloud readPcdColumns(const std::string& path, const std::vector<std::string>& requested,
                     std::vector<std::vector<double>>* extra) {
  if (!requested.empty() && !extra) throw std::invalid_argument("Missing PCD column output");
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("Cannot read PCD: " + path);
  std::map<std::string, std::vector<std::string>> h;
  std::string line;
  bool data = false;
  while (std::getline(in, line)) {
    std::istringstream stream(line);
    std::string key;
    stream >> key;
    if (key.empty() || key[0] == '#') continue;
    std::transform(key.begin(), key.end(), key.begin(),
                   [](unsigned char c) { return std::toupper(c); });
    if (h.count(key)) throw std::runtime_error("Duplicate PCD header field");
    std::string value;
    while (stream >> value) h[key].push_back(value);
    if (key == "DATA") {
      data = true;
      break;
    }
  }
  if (!data || h["DATA"].size() != 1) throw std::runtime_error("Missing PCD DATA");
  auto fields = h["FIELDS"], sizes = h["SIZE"], types = h["TYPE"], counts = h["COUNT"];
  if (requested.empty() && std::find(fields.begin(), fields.end(), "raw_id") != fields.end())
    throw std::runtime_error("Role-labelled PCD requires explicit source selection");
  if (counts.empty()) counts.assign(fields.size(), "1");
  if (fields.empty() || sizes.size() != fields.size() || types.size() != fields.size() ||
      counts.size() != fields.size())
    throw std::runtime_error("Invalid PCD field layout");
  size_t n = 0;
  if (h["POINTS"].size() == 1)
    n = integer(h["POINTS"][0]);
  else if (h["WIDTH"].size() == 1 && h["HEIGHT"].size() == 1)
    n = product(integer(h["WIDTH"][0]), integer(h["HEIGHT"][0]));
  else
    throw std::runtime_error("Missing PCD point count");
  if ((!h["WIDTH"].empty() && h["WIDTH"].size() != 1) ||
      (!h["HEIGHT"].empty() && h["HEIGHT"].size() != 1))
    throw std::runtime_error("Invalid PCD dimensions");
  if (h["WIDTH"].size() == 1 && h["HEIGHT"].size() == 1 &&
      product(integer(h["WIDTH"][0]), integer(h["HEIGHT"][0])) != n)
    throw std::runtime_error("PCD dimensions disagree with POINTS");
  if (n > Cloud().max_size() || n > std::vector<double>().max_size())
    throw std::overflow_error("PCD points exceed addressable storage");
  std::vector<size_t> offsets, columns, field_sizes;
  size_t stride = 0, ncolumns = 0;
  std::vector<size_t> axes(3 + requested.size());
  std::set<std::string> names;
  for (size_t i = 0; i < fields.size(); ++i) {
    if (!names.insert(fields[i]).second) throw std::runtime_error("Duplicate PCD field name");
    size_t size = integer(sizes[i]), count = integer(counts[i]);
    if ((size != 1 && size != 2 && size != 4 && size != 8) || count < 1 ||
        (types[i] != "F" && types[i] != "I" && types[i] != "U") ||
        (types[i] == "F" && size != 4 && size != 8))
      throw std::runtime_error("Unsupported PCD field");
    offsets.push_back(stride);
    columns.push_back(ncolumns);
    const size_t field_size = product(size, count);
    if (field_size > std::numeric_limits<size_t>::max() - stride ||
        count > std::numeric_limits<size_t>::max() - ncolumns)
      throw std::overflow_error("PCD field layout exceeds addressable storage");
    field_sizes.push_back(field_size);
    stride += field_size;
    ncolumns += count;
  }
  for (size_t axis = 0; axis < axes.size(); ++axis) {
    std::string name = axis < 3 ? std::string(1, "xyz"[axis]) : requested[axis - 3];
    auto it = std::find(fields.begin(), fields.end(), name);
    if (it == fields.end()) throw std::runtime_error("Missing PCD field: " + name);
    axes[axis] = it - fields.begin();
    if (integer(counts[axes[axis]]) != 1) throw std::runtime_error("PCD XYZ must be scalar");
  }
  const auto mode = h["DATA"][0];
  const size_t payload_size = product(n, stride);
  const size_t payload_bytes = remaining(in);
  std::vector<unsigned char> payload;
  if (mode == "ascii") {
    // Every scalar needs at least one character and adjacent tokens need whitespace.
    if (product(n, ncolumns) > payload_bytes / 2 + payload_bytes % 2)
      throw std::runtime_error("Truncated ASCII PCD");
  } else if (mode == "binary") {
    if (payload_bytes != payload_size)
      throw std::runtime_error("Binary PCD payload length disagrees with header");
    payload = bytes(in, payload_size);
  } else if (mode == "binary_compressed") {
    // The PCD compressed wire format stores both byte lengths as uint32.
    if (payload_size > std::numeric_limits<std::uint32_t>::max())
      throw std::runtime_error("Compressed PCD payload exceeds its uint32 length format");
    auto header = bytes(in, 8);
    const size_t compressed = little32(header.data()), uncompressed = little32(header.data() + 4);
    if (uncompressed != payload_size || remaining(in) != compressed)
      throw std::runtime_error("Invalid compressed PCD size");
    payload = lzf(bytes(in, compressed), uncompressed);
  } else {
    throw std::runtime_error("Unsupported PCD DATA representation");
  }
  Cloud out(n);
  if (extra) extra->assign(requested.size(), std::vector<double>(n));
  auto assign = [&](size_t row, size_t axis, double value) {
    if (axis < 3)
      out[row][axis] = value;
    else
      (*extra)[axis - 3][row] = value;
  };
  if (mode == "ascii") {
    for (size_t row = 0; row < n; ++row)
      for (size_t col = 0; col < ncolumns; ++col) {
        std::string token;
        if (!(in >> token)) throw std::runtime_error("Truncated ASCII PCD");
        size_t used = 0;
        double value = std::stod(token, &used);
        if (used != token.size()) throw std::runtime_error("Invalid ASCII PCD numeric value");
        for (size_t axis = 0; axis < axes.size(); ++axis)
          if (columns[axes[axis]] == col) assign(row, axis, value);
      }
    std::string extra;
    if (in >> extra) throw std::runtime_error("Extra ASCII PCD points");
  } else {
    for (size_t row = 0; row < n; ++row)
      for (size_t axis = 0; axis < axes.size(); ++axis) {
        auto i = axes[axis];
        size_t address =
            mode == "binary" ? row * stride + offsets[i] : n * offsets[i] + row * field_sizes[i];
        assign(row, axis, scalar(payload.data() + address, integer(sizes[i]), types[i]));
      }
  }
  for (auto q : out)
    if (!finite(q)) throw std::runtime_error("Nonfinite original PCD");
  return out;
}
}  // namespace tgs
