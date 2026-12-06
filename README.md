# CMIP6 Universal Downloader, Safe Regridder & Ocean Section Analyzer (`cmip6dl`, `cmip6regrid` & `cmip6section`)

一站式 CMIP6 多情景 / 多变量 / 多模式 **高速下载**、**防夹断安全插值** 与 **跨异构网格海洋断面输运分析** 工具包：

- **`cmip6_universal_downloader.py`（命令：`cmip6dl`）**：默认通过 Google Cloud Public CMIP6 Zarr（HTTPS 直连，免账号/免 ESGF 登录）按时间分批流式写入标准 CF-1.7 NetCDF4 文件（可选 ESGF ORNL Bridge 回退）。
- **`cmip6_universal_regrid.py`（命令：`cmip6regrid`）**：统一四模式安全插值工具，自动支持 **海洋 3D（深度层）、海洋/海冰 2D（无深度）、大气 3D（气压层）、大气 2D（无气压）**，内置 `cm → m` 与 `hPa → Pa` 单位守卫及垂向夹断自动检测，彻底规避部分模式在 CDO 插值时的垂向夹断 bug。
- **`cmip6_section_transport.py`（命令：`cmip6section`）**：CMIP6 海洋断面体积/热量/淡水输运分析工具（`VT` / `OHT` / `OFT`），内置 **原生网格引擎（`--grid native`，推荐）** 与 **Regrid 1° 网格引擎（`--grid regrid`）**，通过高斯散度守恒的 Dijkstra 网格边阶梯路径直接适应全系列 CMIP6 异构原生网格。

---

## 一、环境安装（统一共享环境 `climate_py`）

### 1. 创建或更新共享环境 `climate_py`（Python 3.11，`conda-forge`）

推荐在所有机器上创建**唯一共享环境 `climate_py`**。本仓库与 [`CESM_gx1v6_heatbudget`](https://github.com/Eumendies27/CESM_gx1v6_heatbudget) 及后续所有气候/海洋仓库共享完全一致的 `environment.yml` 与 `requirements.txt`：

**方式 A：用 `environment.yml` 一步创建或增量更新（推荐）**

```bash
# 首次在新机器创建统一环境 climate_py
conda env create -f environment.yml
conda activate climate_py

# 若本地已存在 climate_py（例如此前跑其他项目已创建），增量同步即可
conda env update -n climate_py -f environment.yml --prune
```

**方式 B：在已有 Python 3.9–3.12 环境中用 `pip` 安装**

```bash
pip install -r requirements.txt
```

### 2. 核心依赖与版本要求

| 包名 | 版本要求 | 用途 |
| :--- | :--- | :--- |
| `zarr` | `>=2.16,<3` | 读取 Google Cloud CMIP6 Zarr v2 consolidated metadata（**仅 `cmip6dl` 需要，务必使用 `<3` 版本**） |
| `fsspec`, `aiohttp`, `requests` | 见 `requirements.txt` | 云端 Zarr HTTPS 分块流式拉取与 ESGF 查询（`cmip6dl`） |
| `netCDF4`, `cftime` | 见 `requirements.txt` | 流式读写 CF-1.7 NetCDF4 文件及非标准日历（`360_day`、`noleap` 等）时间解析（三工具共用） |
| `numpy`, `pandas` | 见 `requirements.txt` | 数组分批计算与目录筛选（`cmip6section` 仅需 `numpy`、`scipy`、`netCDF4`、`cftime`） |
| `scipy` | `>=1.10` | 球面 `cKDTree` 近邻搜索与线性趋势统计（`cmip6regrid` 与 `cmip6section` 必需） |
| `xarray`, `matplotlib`, `psutil` | 见 `requirements.txt` | `climate_py` 跨仓库通用科学计算、绘图与跨平台内存监测基础包 |

### 3. 可选系统工具

- 如需在 `cmip6dl` 中使用 `--esgf-fallback` 从 ESGF 下载并自动合并多分片文件，请确保系统已安装 `curl` 和 `ncrcat`（NCO）。日常使用默认 Google Cloud Zarr 下载、`cmip6regrid` 插值及 `cmip6section` 断面输运计算**均不依赖 `cdo`、`nco`、`xesmf` 或任何云账号**。

---

## 二、安装为全局快捷命令（推荐）

将仓库脚本设为可执行后，在 `~/bin` 下创建软链（如果使用指定 Conda 环境，把脚本第一行 `#!/usr/bin/env python3` 改为你的 `which python` 绝对路径，即可免 `conda activate` 直接调用）：

```bash
chmod +x cmip6_universal_downloader.py cmip6_universal_regrid.py cmip6_section_transport.py
mkdir -p ~/bin
ln -sf "$(pwd)/cmip6_universal_downloader.py" ~/bin/cmip6dl
ln -sf "$(pwd)/cmip6_universal_regrid.py"    ~/bin/cmip6regrid
ln -sf "$(pwd)/cmip6_section_transport.py"   ~/bin/cmip6section
```

确认 `~/.bashrc` 中包含 `export PATH="$HOME/bin:$PATH"` 后，在任意目录都可直接运行 `cmip6dl`、`cmip6regrid` 和 `cmip6section`。

---

## 三、下载工具 `cmip6dl` 使用方法

提供**两种使用方式**：直接修改 `cmip6_universal_downloader.py` 顶部 `USER_CONFIG` 配置区后运行，或直接通过命令行参数随时覆盖。

### 1. 查询目录可用性（`--list`，不下载）

查看 `historical` 情景下哪些 CMIP6 模式同时拥有 `thetao` 和 `so`：

```bash
cmip6dl --exp historical --vars thetao so --models ALL --list
```

### 2. 预演下载计划（`--dry-run`，不写文件）

```bash
cmip6dl --exp ssp245 --vars tos siconc --models 44 --dry-run
```

### 3. 正式下载示例

```bash
# 示例 A：下载指定模式的多个情景与变量
cmip6dl --root-dir ./CMIP6 \
  --exp historical ssp126 ssp245 ssp585 \
  --vars thetao so tos siconc \
  --models CESM2 UKESM1-0-LL CanESM5

# 示例 B：显式指定 table_id（如大气月平均）
cmip6dl --root-dir ./CMIP6 \
  --exp historical ssp585 \
  --vars tas:Amon pr:Amon psl:Amon ta:Amon \
  --models ALL

# 示例 C：下载 piControl 全部可用模式指定年份，或单模式全部集合成员 (--member ALL)
cmip6dl --exp piControl --vars tos --models ALL --start-year 1 --end-year 200
cmip6dl --exp ssp585 --vars tos --models CanESM5 --member ALL

# 示例 D：从文本文件读取自定义模式清单（每行一个模式名，支持 # 注释）
cmip6dl --exp ssp370 --vars thetao so --models-file my_models.txt --esgf-fallback
```

### 4. `cmip6dl` 主要参数说明

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--root-dir` | `./CMIP6` | 下载输出根目录 |
| `--subdir` | `combine` | 变量目录下子目录名；传入 `""` 可取消该层目录 |
| `--exp` | `ssp585` | 一个或多个情景（如 `historical ssp245 ssp585 piControl abrupt-4xCO2`） |
| `--vars` | `thetao so` | 一个或多个变量，支持 `变量:表名`（如 `tas:Amon`） |
| `--table` | 自动识别 | 统一强制指定 `table_id`（如 `Omon`, `Amon`, `SImon`, `day`） |
| `--models` | `44` | `44`（内置 44 模式）、`ALL`（全部可用模式）或手写模式名列表 |
| `--models-file` | 无 | 从文本文件读取模式名列表 |
| `--member` | `auto` | `auto`（自动优选跨变量一致成员）、`ALL`（全部成员）或指定如 `r1i1p1f1` |
| `--grid-order` | `gn gr gr1 gr2` | 网格优先级顺序 |
| `--start-year` / `--end-year` | 按情景自动 | `historical` 默认 `1850–2014`，`ssp*` 默认 `2015–2100`，其余默认全时段 |
| `--batch-months` | `24` | 每批流式拉取并写入的月数（越大越快但内存略增） |
| `--complevel` | `1` | NetCDF4 zlib 无损压缩等级（`0` 不压缩，`1` 轻度压缩推荐，`4` 更小） |
| `--esgf-fallback` | 关闭 | Google Cloud 缺失时自动回退至 ESGF ORNL Bridge 下载 |
| `--no-enforce-member` | 关闭 | 若本地已有任意成员则跳过，不强制跨变量成员一致 |
| `--catalog-cache` | `~/.cache/cmip6_universal_downloader/cmip6_gcs_catalog.csv` | GCS 目录本地缓存路径 |
| `--refresh-catalog` | 关闭 | 强制重新下载最新 GCS CMIP6 目录索引 |
| `--list` | 关闭 | 仅列出可用模式与成员清单 |
| `--dry-run` | 关闭 | 仅预演计划，不写入文件 |

---

## 四、安全插值工具 `cmip6regrid` 使用方法

`cmip6regrid` 默认目标网格为 **1° × 1° 规则经纬网（`r360x180`，`lon = 0..359`，`lat = −89.5..89.5`）**，支持通过 `--res` 调整分辨率（如 `--res 2.0`）。

### 1. 四大自动模式（`--mode auto`）

| 模式 | 典型变量 | 水平插值 (`--method auto`) | 垂直插值与单位守卫 | 质量自检 |
| :--- | :--- | :--- | :--- | :--- |
| **`ocean3d`**（有深度） | `thetao, so, uo, vo, wo` | 球面 `cKDTree` 最近邻（`nn`，严守岸线；统一支持规则/曲线/AWI 非结构网） | `cm`/`centimeters` 自动 `× 0.01` 转 `m`；等价 `cdo -intlevelx` 插至 40 标准深度层（`5–5334.2 m`） | `max\|L0 − L250m\| > 10⁻⁴`（防夹断） |
| **`ocean2d`**（无深度） | `tos, sos, zos, mlotst, siconc, hfds, wfo` | 球面 `cKDTree` 最近邻（不向陆地渗漏） | 无 | 有效格点比例 + 非常数非退化检验 |
| **`atm3d`**（有气压） | `ta, ua, va, zg, hus, hur, wap` | 规则网自动 **0°/360° 周期边界双线性**（曲线/非结构自动退 `nn`） | `hPa`/`mb` 自动 `× 100` 转 `Pa`；默认在对数气压 `ln(p)` 上插至 19 标准层（`100000–100 Pa`），**不做超界外推** | 高低气压层（如 `850 vs 200 hPa`）防夹断自检 |
| **`atm2d`**（无气压） | `tas, ts, pr, psl, evspsbl, hfls, hfss, rlds` | 规则网 **0°/360° 周期边界双线性** | 无（若含 `height=1` 等单层维自动安全 squeeze） | 有效格点比例 + 非常数非退化检验 |

### 2. 常用命令示例

```bash
# 1) 海洋 3D 批量安全插值（自动识别并修复 CESM2 / CESM2-WACCM 等 cm 深度轴）
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var thetao --models ALL

# 2) 海洋 / 海冰 2D（无深度维度）
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var tos --models ALL
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var sos --models ALL
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var siconc --models ALL

# 3) 大气 2D（无气压维度，默认 0°/360° 周期双线性插值）
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp historical --var tas --models ALL
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var pr --models ALL

# 4) 大气 3D（默认插至 CMIP6 19 标准气压层；支持自定义气压层或保留源层）
cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp historical --var ta --models ALL
cmip6regrid --var ta --in-file raw_ta.nc --out-file ta_4lev.nc --plevs 1000,850,500,200
cmip6regrid --var ua --in-file raw_ua.nc --out-file ua_keepp.nc --keep-plev --vinterp linear

# 5) 单文件处理与自定义目标分辨率（例如 2°×2°）
cmip6regrid --var tos --in-file ./tos_raw.nc --out-file ./tos_2deg.nc --res 2.0

# 6) 已有插值目录全量质检（同时支持 2D / 海洋 3D / 大气 3D，坏文件加 --overwrite 重跑）
cmip6regrid --check-only --var thetao --out-dir ./CMIP6_regrid/ssp585/thetao/processed

# 7) 后台串行工作流：先下载后插值
nohup bash -c '
  cmip6dl --root-dir ./CMIP6 --exp ssp585 --vars thetao so tos --models 44 &&
  cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var thetao --models ALL &&
  cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var so     --models ALL &&
  cmip6regrid --cmip6-root ./CMIP6 --out-base ./CMIP6_regrid --exp ssp585 --var tos    --models ALL
' > pipeline.log 2>&1 < /dev/null &
```

> 注：批量模式下一次指定一个 `--var`（多变量用 `&&` 依次串联即可）。

### 3. `cmip6regrid` 主要参数说明

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--var` | 必填 | 待插值变量名（如 `thetao`, `so`, `tos`, `sos`, `ta`, `ua`, `pr`, `tas`） |
| `--exp` | `ssp585` | 模拟情景名（用于拼接默认输入/输出路径） |
| `--cmip6-root` | `./CMIP6` | 批量输入根目录（自动优先查找 `<exp>/<var>/combine`，不存在则回退 `<exp>/<var>`） |
| `--out-base` | `./CMIP6_regrid` | 批量输出根目录（写入 `<out_base>/<exp>/<var>/processed/<MODEL>_processed.nc`） |
| `--in-dir` / `--out-dir` | 按上自动 | 手动直接覆盖输入或输出文件夹路径 |
| `--in-file` / `--out-file` | 无 | 单文件模式输入/输出 `.nc` 路径（必须成对使用） |
| `--models` | `ALL` | `ALL`（自动发现目录下全部模式）或手写模式名列表 |
| `--member` | 自动 | 当单模式目录下有多个成员文件时，强制优先匹配指定 `member_id` |
| `--mode` | `auto` | `auto`, `ocean3d`, `ocean2d`, `atm3d`, `atm2d` |
| `--method` | `auto` | 水平插值：`auto`（海洋 `nn` / 规则大气 `bilinear`）、`nn`、`bilinear` |
| `--vinterp` | `logp` | 大气气压层垂向插值方式：`logp`（对数气压 `ln(p)`，推荐）或 `linear`（线性气压） |
| `--plevs` | 19 标准层 | 大气 3D 自定义目标气压层（传 `Pa` 或 `hPa` 均可，`≤ 2000` 自动视为 `hPa` 转 `Pa`） |
| `--keep-plev` | 关闭 | 大气 3D 保留源文件气压层（仅做水平插值） |
| `--res` | `1.0` | 目标规则经纬网分辨率（单位：`°`，默认 `1.0` 对应 `360 × 180`） |
| `--batch-months` | `24` (3D) / `120` (2D) | 每批处理月数（控制内存峰值） |
| `--complevel` | `1` | NetCDF4 zlib 无损压缩等级（`0–4`，默认 `1`） |
| `--overwrite` | 关闭 | 强制重算并覆盖已有合法输出（已有损坏/夹断文件即使不加也会自动重算） |
| `--check-only` | 关闭 | 仅质检 `--out-dir` 下已有 `*_processed.nc` 文件并输出汇总报告 |
| `--dry-run` | 关闭 | 仅检查输入维度、网格类型、垂直坐标单位与模式推断，不写文件 |

---

## 五、海洋断面输运分析工具 `cmip6section` 使用方法

`cmip6section`（`cmip6_section_transport.py`）用于批量计算 CMIP6 多模式跨越任意海峡或自定义断面的 **体积输运（VT，Sv）**、**海洋热输运（OHT，TW）**、**海洋淡水输运（OFT，mSv）** 以及断面平均温度/盐度，支持 **原生网格（`--grid native`，高纬推荐）**、**Regrid 1° 网格（`--grid regrid`）** 与 **并列对比（`--grid both`）**。

### 1. 原生网格自适应原理：如何兼容全部异构 CMIP6 海洋模式

经对 43 个四变量齐全（`thetao`, `so`, `uo`, `vo`）的 CMIP6 原生模式实测普查，不同模式在网格拓扑、深度单位与流速方向上存在巨大差异；`cmip6section --grid native` 通过以下 **6 层机制**自动适配全部模式：

1. **深度坐标与 `cm` / `m` 混合陷阱独立校验**：
   - 自动识别 `lev` / `olevel` / `depth` 并**分别独立**判断中心深度 `lev` 与上下边界 `lev_bnds` 的单位与量级（实测发现 `CESM2` 与 `CESM2-WACCM` 同一文件内 `lev` 是 `centimeters`，但 `lev_bnds` 却已是 `meters`）。
   - 将每层有效厚度严格截断至用户指定深度区间 `[zmin, zmax]`（跨层边界精确按部分厚度计算）。
2. **水平网格拓扑识别与 NEMO Halo 自动剔除**：
   - 统一支持 **2D 曲线三极网格**（33 个模式，含 `0.25°` 高分辨率 `GFDL-CM4`）、**1D 规则经纬网**（9 个模式）与 **1D 非结构化网格**（如 83 万节点 `AWI-CM-1-1-MR`，自动按 HDF5 分块连续读取显著提速）；
   - 自动识别并剔除 NEMO 系列模式（`CNRM`、`CMCC`、`EC-Earth3`、`IPSL`、`NESM3` 等）左右 1–2 列重复经度 Halo 并处理 `0°/360°` 周期跨越。
3. **A / B / C-grid 自动判别与异形/跨网格适配**：
   - 自动检测 `thetao` 与 `uo/vo` 的相对位置（同心 `A-grid`、角点 `B-grid`、面心 `C-grid`），并支持 T 与 U/V 矩阵形状不同（如 `MRI-ESM2-0` 的 `T: 363×360` vs `U/V: 362×360`）以及目录下同时存在 `_gn_`/`_gr_` 时优先选用 `_gn_`；
   - 若某模式某变量缺原生网格（如 `GFDL-CM4` 温流为 `0.25° _gn_` 而 `so` 仅发布 `1° _gr_`），自动通过球面 `cKDTree` 近邻海点将 `so` 映射至对应断面面元；
   - 海岸壁（邻格有一侧为陆地 `NaN`）通量严格置零，B-grid 近岸面元遵循无滑移边界（陆地角点 `u = 0` → `0.5 × u_wet`）。
4. **极区三极旋转与 `N → S` 纬度倒置自动处理**：
   - 实测 `CESM2` 在 Fram Strait 网格旋转达 `+92.9°`、`UKESM1-0-LL` 在 BSO 旋转 `−35.1°`；且 `MPI-ESM1-2-HR`、`MPI-ESM1-2-LR`、`FGOALS-f3-L`、`FGOALS-g3` 四个模式的数组 `j` 轴为 **由北向南（`N → S`）**，其 `vo > 0` 指向 **`−j` 方向**。程序通过相邻格心真实球面向量结合全局 `j` 轴方向符号（`j_pole_sign`）确定面法向符号。
5. **高斯散度守恒的格点边界阶梯路径（Staircase Path）**：
   - 对所有结构化/曲线网格，先从格心反演角点坐标，用 Dijkstra 最短路径沿着紧贴目标大圆的**网格单元边（cell face）**连通两端点 `P0 → P1`，并直接在原生网格面的法向上对 `(uo, vo)` 积分，**无需对三极曲线矢量做任何双线性插值旋转**，严格保持离散体积/热量/淡水通量守恒。
6. **四变量时间轴与物理单位防线**：
   - 自动去重并按 `(year, month)` 对齐四变量公共时段（兼容 `CanESM5 uo=4464 月 vs thetao=1032 月` 等情况）；仅对 `units ∈ ("1", "kg kg-1", "kg/kg")` 做盐度 `×1000` 转换，避免误伤 `"0.001"`（psu）。

### 2. 输运积分公式与物理常数

默认常数参考标准北极海道观测规范（均可通过参数修改）：`T_ref = 0.0 °C`、`S_ref = 34.8 psu`、`ρ₀ = 1026.0 kg m⁻³`、`c_p = 3996.0 J kg⁻¹ K⁻¹`。记离散断面第 `k` 个水层、第 `s` 个面元有效面积为 `dA = dz_eff · dl`（`m²`），法向流速为 `v_n`（`m s⁻¹`）：

- 体积输运：`VT = ∑ (v_n · dA) × 10⁻⁶`（单位：`Sv`）
- 海洋热输运：`OHT = ∑ ρ₀ · c_p · (T − T_ref) · (v_n · dA) × 10⁻¹²`（单位：`TW`）
- 海洋淡水输运：`OFT = ∑ ((S_ref − S) / S_ref) · (v_n · dA) × 10⁻³`（单位：`mSv`）
- 同时分别统计总净通量 `*_net`、正向入流 `*_inflow`（`v_n > 0`）与负向出流 `*_outflow`（`v_n < 0`）。

### 3. 内置预设海峡断面（`--section`）

| 预设名 | 范围与位置 | 默认正向定义（加 `--flip-normal` 可反转） |
| :--- | :--- | :--- |
| `BSO` | 巴伦支海海口：`20°E`，`70°N–80°N` | `+` 东向入流（进入巴伦支海） |
| `FS` | 弗拉姆海峡：`79°N`，`20°W–15°E` | `+` 北向入流（WSC 入流为正，EGC 出流为负） |
| `BERING` | 白令海峡：`66°N`，`171°W–167°W` | `+` 北向入流（进入北冰洋） |
| `DAVIS` | 戴维斯海峡：`67°N`，`65°W–52°W` | `+` 北向入流 |
| `DENMARK` | 丹麦海峡：`66°N`，`35°W–20°W` | `+` 北向入流 |

### 4. 常用命令示例

```bash
# 1) 快速自检全部 43 个模式的网格类型、交错格式、深度单位与路径贴合度（不读取 4D 流量，几分钟完成）
cmip6section --section BSO --grid native --models ALL --dry-run

# 2) 用原生网格批量计算全模式 BSO 全水深输运（推荐做法）
cmip6section --section BSO --grid native --models ALL --start-year 2015 --end-year 2099 --save-transect

# 3) 同时计算原生网格 vs Regrid 网格对比（直观检验高纬极区旋转偏差）
cmip6section --section FS --grid both --models CESM2 UKESM1-0-LL GISS-E2-1-G --start-year 2015 --end-year 2024

# 4) 自定义经向 / 纬向断面 + 自定义深度范围（例如上层 0-500 m）
cmip6section --name BSO_upper500 --lon 20 --lat-range 70 80 --zmin 0 --zmax 500 --grid native --models ALL
cmip6section --name FS_east --lat 79 --lon-range -5 15 --zmin 100 --zmax 800 --grid native --models ALL

# 5) 任意两点大圆斜交断面 + 导出多年平均 2D 断面剖面 (T_clim, S_clim, vn_clim)
cmip6section --name BSO_oblique --p0 20 70 --p1 18 74.5 --zmin 0 --zmax 200 --grid native --models ACCESS-CM2 --save-transect

# 6) 调整参考温盐（例如针对白令海峡以 S_ref = 34.8 或其他局部基准）
cmip6section --section BERING --grid native --models ALL --tref -1.9 --sref 34.8
```

### 5. `cmip6section` 主要参数说明

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--section` | 无 | 内置预设名：`BSO`, `FS`, `BERING`, `DAVIS`, `DENMARK` |
| `--name` | 自动生成 | 输出文件与汇总表中的断面标签 |
| `--lon` + `--lat-range LAT0 LAT1` | 无 | 自定义经向断面（与 `--section` 二选一） |
| `--lat` + `--lon-range LON0 LON1` | 无 | 自定义纬向断面 |
| `--p0 LON0 LAT0` + `--p1 LON1 LAT1` | 无 | 自定义任意两点大圆斜交断面 |
| `--flip-normal` | 关闭 | 反转正向输运法线方向 |
| `--zmin` / `--zmax` | `0.0` / `bottom` | 上下深度积分范围（单位：米），支持跨层部分厚度精确截断 |
| `--tref` / `--sref` | `0.0` / `34.8` | 热/淡水输运参考温度（`°C`）与参考盐度（`psu`） |
| `--rho0` / `--cp` | `1026.0` / `3996.0` | 参考海水密度（`kg m⁻³`）与比热容（`J kg⁻¹ K⁻¹`） |
| `--grid` | `native` | 引擎选择：`native`（推荐）、`regrid`、`both`（并列对比） |
| `--exp` | `ssp585` | CMIP6 实验情景名称 |
| `--models` | `ALL` | 模式名称列表或 `ALL`（自动发现四变量齐全模式） |
| `--member` | 自动优选 | 指定或优选集成成员（如 `r1i1p1f1`） |
| `--start-year` / `--end-year` | 全重叠时段 | 起始/终止年份过滤 |
| `--trend-years Y0 Y1` | `2050 2099` | 汇总 CSV 中线性趋势计算年份区间 |
| `--native-root` | `./CMIP6` | 原生 CMIP6 根目录 |
| `--regrid-root` | `./CMIP6_regrid` | 已插值 1° 文件根目录 |
| `--out-dir` | `./section_transports` | 结果 `.nc` 与 `summary_*.csv` 输出目录 |
| `--batch-months` | `48` | 每批流式读取的月数 |
| `--save-transect` | 关闭 | 额外在 `.nc` 中保存气候态 2D 断面 `(z, station)` 的 `T_clim`、`S_clim`、`vn_clim` |
| `--dry-run` | 关闭 | 仅自检目录、深度单位、网格交错与路径贴合度，不读写 4D 流场 |

### 6. 输出文件结构

- **单模式 NetCDF4**：`<out_dir>/<NAME>_<native|regrid>_<MODEL>.nc`
  - 月序列与年序列（`_annual`）：`VT_net`, `VT_inflow`, `VT_outflow`, `OHT_net`, `OHT_inflow`, `OHT_outflow`, `OFT_net`, `OFT_inflow`, `OFT_outflow`, `T_mean`, `S_mean`, `area_m2`；
  - 坐标与几何审计：`z`, `dz`, `dist_km`, `lon`, `lat`，全局属性完整记录 `grid_detail`, `grid_j_direction`, `max_velocity_snap_deg`, `depth_unit_audit`, `section_chord_length_km`, `section_stair_length_km`；
  - 可选 2D 剖面（`--save-transect`）：`T_clim(z, station)`, `S_clim(z, station)`, `vn_clim(z, station)`。
- **多模式汇总表**：`<out_dir>/summary_<NAME>_<native|regrid>.csv`（包含全时段均值与 `--trend-years` 每十年线性趋势）。

---

## 六、标准目录结构

```text
<root_dir>/                                  # cmip6dl 默认下载归档 & cmip6section --native-root
└── <experiment>/                            # 如 ssp585, historical, ssp245
    └── <variable>/                          # 如 thetao, so, uo, vo, tos, pr, ta
        └── combine/                         # 或直接位于 <variable>/<MODEL>/
            └── <MODEL>/
                └── <var>_<table>_<MODEL>_<exp>_<member>_<grid>_<YYYYMM>-<YYYYMM>.nc

<out_base>/                                  # cmip6regrid 默认输出 & cmip6section --regrid-root
└── <experiment>/
    └── <variable>/
        └── processed/
            └── <MODEL>_processed.nc

<out_dir>/                                   # cmip6section 默认输出
├── <NAME>_native_<MODEL>.nc
├── <NAME>_regrid_<MODEL>.nc
└── summary_<NAME>_<native|regrid>.csv
```

---

## 七、重要注意事项与常见问题

1. **为什么最好不要用 Regrid 后的数据计算北极/高纬海峡的 OHT 和 OFT？**
   - **① 极区矢量未旋转问题（核心误差）**：CMIP6 绝大多数海洋模式在北极采用双极/三极曲线网格，其原始 `uo/vo` 沿曲线网格 `(i, j)` 轴而非地理正东/正北方向，在 Fram Strait/BSO 等高纬海域旋转角可达 **30°–107°**。如果把未先旋转的 `uo/vo` 直接双线性插值到 1° 规则网格再去算断面通量，方向本身就是歪的——例如实测 `CESM2` Fram Strait 在原生网格下净导出淡水 `−61.7 mSv`，而未旋转 regrid 竟翻转为正向输入 `+43.6 mSv`。
   - **② 插值破坏通量守恒与狭窄通道分辨率**：即便先旋转再重网格，双线性插值仍会破坏离散散度守恒并平滑掉窄海峡的边界流核与地形截面积；相比之下 `cmip6section --grid native` 直接沿着原生单元边做散度守恒积分，完全无此问题。
   - **推荐分工**：**绘制空间平面分布/多模式平均场**（`thetao`, `so`, `tos`, 层结等标量）用 `cmip6regrid`；**计算海峡/断面输运（VT / OHT / OFT）** 一律优先使用 `cmip6section --grid native`（`--grid regrid` 与 `--grid both` 主要用于对比或对 1° 规则网模式快速核验）。
2. **为什么必须用本工具做 `CESM2` / `CESM2-WACCM` 等海洋三维插值？**
   部分 CMIP6 海洋模式（如 `CESM2`、`CESM2-WACCM`）的原始垂直坐标 `lev` 单位是 `centimeters`（`500..537500`）而不是米。直接运行 `cdo -intlevelx,5,15,...,5334` 时，CDO 会按数值直接比较，把 `5..5334 m` 误认为比表层 `500 cm` 更浅或错位，导致输出全水柱被夹断成表层数值。`cmip6regrid` 会显式校验单位与数值范围并自动 `× 0.01` 转为米，写出前后还会用 `max|L0 − L250m| > 10⁻⁴` 双重验证拦截夹断错误；同样地，`cmip6section` 还会额外检查 `lev_bnds` 与 `lev` 单位是否一致（专门防范 `CESM2` 中 `lev` 用 cm 但 `lev_bnds` 用 m 的隐藏坑）。
3. **大气三维插值有哪些物理假设与适用边界？**
   - 气压单位自动识别 `hPa / mb → Pa`（输出坐标统一为国际单位 `Pa`）；
   - 对数气压 `ln(p)` 垂向插值**严格不做超界外推**：超出源文件最高或最低气压层的目标层保持缺测（`NaN`），精确匹配的气压层直接原样复制（防止邻层地形缺测污染精确层）；
   - 近地面高地形区域（如青藏高原、南极冰盖）存在地下缺测时，水平双线性插值仅对有效角点加权并在有效权重和 `< 0.5` 时保留缺测，不向地形内部渗漏；
   - **适用范围**：当前适用于 CMIP6 标准等压面数据（`plev` 坐标，如 `Amon/ta, ua, va, zg, hus`）；若数据为模式原生混合坐标（hybrid sigma-pressure `lev` + `a, b, ps`），需先转至等压面再插值。
4. **`zlib = 1` 无损压缩会导致文件变小，会丢精度或把陆地缺测值变成 0 吗？**
   **完全不会！** `zlib`（NetCDF4/HDF5 DEFLATE）是 100% **比特级无损压缩**，且 `float32` 数值精度没有任何改变。文件变小约 50%–60% 是因为海洋三维网格中大量连续的陆地与海底缺测（`_FillValue = 1e20`）被高效压缩存储；用 `xarray`、`netCDF4`、`CDO` 或 `NCL` 读取时会自动瞬时解压还原为标准的 `1e20` / `NaN`，**绝不会变成 `0`**，对区域平均、趋势或收支分析零影响。若确实需要未压缩裸文件，传 `--complevel 0` 即可。
5. **为什么同一个目录里有多个成员时要留意选择？**
   如某模式目录同时下载了两个集合成员，默认会按内置偏好或排序取最后一个 `.nc`；可用 `--member r1i1p1f1` 精确指定要插值或计算的成员。
6. **目录索引 `cmip6_gcs_catalog.csv` 多大？断点如何续传？**
   `cmip6dl` 首次运行会下载约 80 MB 的 GCS CMIP6 总索引缓存到本地，之后直接秒读复用；加 `--refresh-catalog` 可随时更新官方最新索引。脚本均先写入 `.nc.part` 临时文件、校验完成后再原子改名为 `.nc`，意外中断重跑时可断点保护。

---

## License

MIT License
