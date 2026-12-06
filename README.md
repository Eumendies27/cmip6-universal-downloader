# CMIP6 Universal Downloader & Safe Regridder (`cmip6dl` & `cmip6regrid`)

一站式 CMIP6 多情景 / 多变量 / 多模式 **高速下载** 与 **防夹断三维安全插值** 工具包：

- **`cmip6_universal_downloader.py`（命令：`cmip6dl`）**：默认通过 Google Cloud Public CMIP6 Zarr（HTTPS 直连，免账号/免 ESGF 登录）按时间分批流式写入标准 CF-1.7 NetCDF4 文件（可选 ESGF ORNL Bridge 回退）。
- **`cmip6_universal_regrid.py`（命令：`cmip6regrid`）**：统一四模式安全插值工具，自动支持 **海洋 3D（深度层）、海洋/海冰 2D（无深度）、大气 3D（气压层）、大气 2D（无气压）**，内置 `cm → m` 与 `hPa → Pa` 单位守卫及垂向夹断自动检测，彻底规避部分模式在 CDO 插值时的垂向夹断 bug。

---

## 一、环境安装

### 1. Python 与依赖包（Python 3.9+，推荐 3.11）

**方式 A：Conda + pip（推荐）**

```bash
conda create -n cmip6_tools python=3.11 -y
conda activate cmip6_tools
pip install -r requirements.txt
```

**方式 B：直接用 `conda-forge` 一次性安装**

```bash
conda install -c conda-forge "zarr>=2.12,<3" fsspec aiohttp netCDF4 cftime numpy pandas scipy requests -y
```

### 2. 核心依赖与版本要求

| 包名 | 版本要求 | 用途 |
| :--- | :--- | :--- |
| `zarr` | `>=2.12,<3` | 读取 Google Cloud CMIP6 Zarr v2 consolidated metadata（**注意：务必使用 `<3` 版本**） |
| `fsspec`, `aiohttp`, `requests` | 见 `requirements.txt` | 云端 Zarr HTTPS 分块流式拉取与 ESGF 查询 |
| `netCDF4`, `cftime` | 见 `requirements.txt` | 流式读写 CF-1.7 NetCDF4 文件及非标准日历（`360_day`、`noleap` 等）时间解析 |
| `numpy`, `pandas` | 见 `requirements.txt` | 数组分批处理与 GCS 目录筛选 |
| `scipy` | `>=1.9` | 球面 `cKDTree` 最近邻插值（`cmip6regrid` 必需） |

### 3. 可选系统工具

- 如需在 `cmip6dl` 中使用 `--esgf-fallback` 从 ESGF 下载并自动合并多分片文件，请确保系统已安装 `curl` 和 `ncrcat`（NCO）。日常使用默认的 Google Cloud Zarr 下载与 `cmip6regrid` 插值均不依赖 `cdo`、`nco` 或 Google 账号。

---

## 二、安装为全局快捷命令（推荐）

将仓库脚本设为可执行后，在 `~/bin` 下创建软链（如果使用指定 Conda 环境，把脚本第一行 `#!/usr/bin/env python3` 改为你的 `which python` 绝对路径，即可免 `conda activate` 直接调用）：

```bash
chmod +x cmip6_universal_downloader.py cmip6_universal_regrid.py
mkdir -p ~/bin
ln -sf "$(pwd)/cmip6_universal_downloader.py" ~/bin/cmip6dl
ln -sf "$(pwd)/cmip6_universal_regrid.py" ~/bin/cmip6regrid
```

确认 `~/.bashrc` 中包含 `export PATH="$HOME/bin:$PATH"` 后，在任意目录都可直接运行 `cmip6dl` 和 `cmip6regrid`。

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

## 五、标准目录结构

```text
<root_dir>/                                  # cmip6dl 默认下载归档结构
└── <experiment>/                            # 如 ssp585, historical, ssp245
    └── <variable>/                          # 如 thetao, so, uo, vo, tos, pr, ta
        └── combine/                         # 或直接位于 <variable>/<MODEL>/
            └── <MODEL>/
                └── <var>_<table>_<MODEL>_<exp>_<member>_<grid>_<YYYYMM>-<YYYYMM>.nc

<out_base>/                                  # cmip6regrid 默认插值输出结构
└── <experiment>/
    └── <variable>/
        └── processed/
            └── <MODEL>_processed.nc
```

---

## 六、重要注意事项与常见问题

1. **为什么必须用本工具做 `CESM2` / `CESM2-WACCM` 等海洋三维插值？**
   部分 CMIP6 海洋模式（如 `CESM2`、`CESM2-WACCM`）的原始垂直坐标 `lev` 单位是 `centimeters`（`500..537500`）而不是米。直接运行 `cdo -intlevelx,5,15,...,5334` 时，CDO 会按数值直接比较，把 `5..5334 m` 误认为比表层 `500 cm` 更浅或错位，导致输出全水柱被夹断成表层数值。`cmip6regrid` 会显式校验单位与数值范围并自动 `× 0.01` 转为米，写出前后还会用 `max|L0 − L250m| > 10⁻⁴` 双重验证拦截夹断错误。
2. **大气三维插值有哪些物理假设与适用边界？**
   - 气压单位自动识别 `hPa / mb → Pa`（输出坐标统一为国际单位 `Pa`）；
   - 对数气压 `ln(p)` 垂向插值**严格不做超界外推**：超出源文件最高或最低气压层的目标层保持缺测（`NaN`），精确匹配的气压层直接原样复制（防止邻层地形缺测污染精确层）；
   - 近地面高地形区域（如青藏高原、南极冰盖）存在地下缺测时，水平双线性插值仅对有效角点加权并在有效权重和 `< 0.5` 时保留缺测，不向地形内部渗漏；
   - **适用范围**：当前适用于 CMIP6 标准等压面数据（`plev` 坐标，如 `Amon/ta, ua, va, zg, hus`）；若数据为模式原生混合坐标（hybrid sigma-pressure `lev` + `a, b, ps`），需先转至等压面再插值。
3. **`zlib = 1` 无损压缩会导致文件变小，会丢精度或把陆地缺测值变成 0 吗？**
   **完全不会！** `zlib`（NetCDF4/HDF5 DEFLATE）是 100% **比特级无损压缩**，且 `float32` 数值精度没有任何改变。文件变小约 50%–60% 是因为海洋三维网格中大量连续的陆地与海底缺测（`_FillValue = 1e20`）被高效压缩存储；用 `xarray`、`netCDF4`、`CDO` 或 `NCL` 读取时会自动瞬时解压还原为标准的 `1e20` / `NaN`，**绝不会变成 `0`**，对区域平均、趋势或收支分析零影响。若确实需要未压缩裸文件，传 `--complevel 0` 即可。
4. **为什么同一个目录里有多个成员时要留意选择？**
   如某模式目录同时下载了两个集合成员，默认会按内置偏好或排序取最后一个 `.nc`；可用 `--member r1i1p1f1` 精确指定要插值的成员。
5. **目录索引 `cmip6_gcs_catalog.csv` 多大？断点如何续传？**
   `cmip6dl` 首次运行会下载约 80 MB 的 GCS CMIP6 总索引缓存到本地，之后直接秒读复用；加 `--refresh-catalog` 可随时更新官方最新索引。两个脚本均先写入 `.nc.part` 临时文件、校验完成后再原子改名为 `.nc`，意外中断重跑时会自动跳过已完成的有效文件、自动清理并重算损坏文件。

---

## License

MIT License
