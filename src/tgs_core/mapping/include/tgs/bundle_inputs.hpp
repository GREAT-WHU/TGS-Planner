// Input pairing and finalized-session validation for TGS mapping.
#pragma once

#include <algorithm>
#include <ctime>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace tgs {

// Shared by the CLI and both ROS entry points. Filename pairing is only a
// legacy convention; final trajectory metadata, when present, takes precedence.
struct BundleInputs {
  std::string stem, terrain, obstacles, ground, poses;
  std::vector<std::string> warnings;
};

inline bool BundleInputFile(const std::string& path, std::time_t since = 0) {
  struct stat info;
  return stat(path.c_str(), &info) == 0 && S_ISREG(info.st_mode) &&
      info.st_size > 0 && info.st_mtime >= since && access(path.c_str(), R_OK) == 0;
}

inline bool BundleEndsWith(const std::string& value, const std::string& suffix) {
  return value.size() >= suffix.size() &&
      value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

inline BundleInputs ResolveBundleInputs(const std::string& selected,
                                 const std::string& requested_mode = "bundle",
                                 std::time_t since = 0) {
  const std::string mode = requested_mode.empty() ? "bundle" : requested_mode;
  if (mode != "bundle" && mode != "single")
    throw std::runtime_error("输入模式必须为 bundle 或 single");
  if (!BundleEndsWith(selected, ".pcd") || !BundleInputFile(selected, since))
    throw std::runtime_error("PCD 不存在、为空、不可读或不属于本轮保存: " + selected);
  BundleInputs result;
  result.stem = selected.substr(0, selected.size() - 4);
  result.terrain = selected;
  if (mode == "single") return result;
  if (BundleEndsWith(result.stem, "_rejected"))
    throw std::runtime_error("rejected 是诊断点云；如需单独转换，请显式选择 single 模式");
  for (const std::string suffix : {"_raw", "_ground"}) {
    if (BundleEndsWith(result.stem, suffix)) {
      result.stem.resize(result.stem.size() - suffix.size());
      break;
    }
  }
  const std::string pcd = result.stem + ".pcd";
  const std::string raw = result.stem + "_raw.pcd";
  const std::string poses = result.stem + "_key_poses.txt";
  const std::string trajectory = poses + ".trajectory";
  const std::string receipt = pcd + ".alignment.txt";
  struct stat trajectory_info, receipt_info;
  const bool has_trajectory = stat(trajectory.c_str(), &trajectory_info) == 0;
  const bool has_receipt = stat(receipt.c_str(), &receipt_info) == 0;
  if (has_trajectory || has_receipt || since > 0) {
    std::ifstream input(trajectory);
    std::string magic, revision, session;
    int version = 0, final = 0;
    input >> magic >> version >> final >> revision >> session;
    std::ifstream alignment_file(receipt);
    std::map<std::string, std::string> alignment;
    std::string line;
    while (std::getline(alignment_file, line)) {
      const auto equal = line.find('=');
      if (equal != std::string::npos) alignment[line.substr(0, equal)] = line.substr(equal + 1);
    }
    if (!input || magic != "TGS_MAPPING_TRAJECTORY" || version != 1 || final != 1 ||
        alignment["final"] != "1" || alignment["revision"] != revision ||
        alignment["session"] != session || session.empty() ||
        !BundleInputFile(trajectory, since) || !BundleInputFile(receipt, since))
      throw std::runtime_error("地图组未完成最终轨迹对齐，或会话/版本不一致: " + result.stem);
    // A live export must be newer than this save operation and its finalization.
    // Historical imports can have preserved PCD mtimes and newly copied receipts;
    // filesystem copy times are not acquisition times. Keep final/session/revision
    // validation above; the converter also records all imported content hashes.
    if (since > 0) since = std::max(since, trajectory_info.st_mtime);
    else result.warnings.push_back("历史导入按最终会话/版本配对并记录内容摘要，不用文件复制时间判断采集顺序");
  } else {
    result.warnings.push_back("无会话对齐记录，按同目录同名配对；无法验证历史文件的会话归属");
  }
  if (BundleInputFile(pcd, since)) result.obstacles = pcd;
  else if (has_receipt)
    throw std::runtime_error("静态点云缺失或早于最终轨迹: " + pcd);
  if (BundleInputFile(raw, since)) {
    result.terrain = raw;
    const std::string ground = result.stem + "_ground.pcd";
    if (BundleInputFile(ground, since)) result.ground = ground;
    else result.warnings.push_back("地面先验缺失或过期，跳过: " + ground);
  } else {
    if (result.obstacles.empty())
      throw std::runtime_error("地图组缺少可用的 raw/静态点云；外部地面点云请使用 single 模式");
    result.terrain = pcd;
    result.warnings.push_back("raw 缺失或过期，地形退回静态点云，地面回波可能不足: " + pcd);
  }
  if (result.obstacles.empty())
    result.warnings.push_back("无静态障碍点云，障碍源退回地形输入");
  if (BundleInputFile(poses, since)) result.poses = poses;
  else result.warnings.push_back("轨迹缺失或过期，禁用轨迹恢复: " + poses);
  return result;
}

inline std::string DescribeBundleInputs(const BundleInputs& inputs) {
  std::string result = "地形=" + inputs.terrain + " 静态障碍=" +
      (inputs.obstacles.empty() ? "地形输入" : inputs.obstacles) +
      " 地面先验=" + (inputs.ground.empty() ? "无" : inputs.ground) +
      " 轨迹=" + (inputs.poses.empty() ? "无" : inputs.poses);
  for (const auto& warning : inputs.warnings) result += "\n提示: " + warning;
  return result;
}

}  // namespace tgs
