# TGS Viewer — 独立免依赖 `.tgs` 多层地表查看器

`tools/tgs_viewer/index.html` 是一个单文件、零依赖（无需 Node.js、无需构建、无需联网 CDN）的纯 WebGL2 三维 `.tgs` 地图查看与轻量禁行区编辑工具。

## 使用方式

### 方式一：双击直接离线打开（无需安装任何环境）
1. 用 Chrome / Edge / Firefox 直接打开 [index.html](index.html)（查看/规划）或 [map_editor.html](map_editor.html)（独立 3D 地图编辑器）。
2. 将任意 `.tgs` 地图拖入浏览器窗口即可三维浏览或画刷编辑；在 `index.html` 中也可以拖入 `.txt` / `.tum` 轨迹或 `route.json` 路径叠加对照。

### 方式二：命令行一键打开（附带在线 C++ 路径试算与自动备份保存）
```bash
export PYTHONPATH="$PWD/python:$PYTHONPATH"
export TGS_CORE_LIB="$PWD/build_core/libtgs_nav_core.so"  # 可选：开启浏览器内 C++ 规划试算
python3 -m tgs_py view /path/to/site.tgs --trajectory /path/to/trajectory.txt
```
在浏览器顶部点击「地图编辑器 ↗」或直接访问 `/map_editor.html`，支持画刷修改后一键覆盖保存原图（自动备份至 `.editor-backups/`）。

## 功能一览
- **光滑双色多层地表**：对显示网格做多层隔离的空间双边平滑与柔和光照，可通行面为天蓝光滑曲面、扫描阻挡面为珊瑚红、手动禁行面为深红（各图层可独立开关）；查点与导出仍严格保留原始精确坐标。
- **自动楼层识别与 GPU 高度切片**：一键按检测楼层切换或自由拖动 `Z min / Z max` 隔离重叠楼层。
- **交互查点**：左键拖拽旋转、右键 / Shift 拖拽平移、滚轮缩放、`T` 俯视、`S` 侧视、`R` 重置；单击地表可查看三维坐标、属性与坡角。
- **轻量手动禁行区编辑器**：支持圆形画刷（`1` 禁行、`2` 擦除手动禁行、`3` 恢复原图）、撤销/重做（`Ctrl+Z` / `Ctrl+Y`）、严格遵循当前高度切片防穿透上下层，并可直接导出带完整 CRC32 校验的标准 `.tgs` 文件。
- **C++ 在线规划试算**：通过 `python3 -m tgs_py view` 启动且检测到 `libtgs_nav_core.so` 时，可在浏览器中直接点选起终点调用原生 C++ 核心规划 3D 路径并导出 `route.json`。
