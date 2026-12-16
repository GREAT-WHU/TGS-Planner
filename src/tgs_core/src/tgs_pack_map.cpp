#include "tgs_core/surface.hpp"

#include <iostream>
#include <string>

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "Usage: tgs_pack_map <v4_build_dir> <output.tgs> [frame_id=map]\n";
    return 1;
  }
  try {
    const std::string src = argv[1];
    const std::string dst = argv[2];
    const std::string frame = (argc >= 4) ? argv[3] : "map";
    const auto surface = tgs_core::Surface::LoadV4Directory(src, frame);
    surface.SaveTgsFile(dst);
    // Roundtrip verify CRC and structure.
    const auto check = tgs_core::Surface::LoadTgsFile(dst);
    std::cout << "Packed " << dst << " (" << check.vertices.size() << " vertices, "
              << check.faces.size() << " faces, " << check.cells.size() << " cells, "
              << check.links.size() << " links, res=" << check.resolution << " m)\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 2;
  }
}
