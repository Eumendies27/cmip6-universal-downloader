# CMIP6 Universal Downloader (`cmip6dl`)

通用 CMIP6 多情景 / 多变量 / 多模式自动下载工具：默认通过 **Google Cloud Public CMIP6 Zarr（HTTPS 直连，免账号/免 ESGF 登录）** 按时间分批流式写入标准 **CF-1.7 NetCDF4** 文件，并支持可选 **ESGF ORNL Bridge** 备选回退。

---

## 核心特性

- **高速直连、免切分合并**：直接流式读取 Google Cloud 公开 CMIP6 Zarr 仓库，落地即为时间连续的整段 NetCDF4 文件（无需先下载几十个碎片再用 `ncrcat` / `cdo mergetime` 合并）。
- **100% 兼容主流气候分析工具**：完整保留原始经纬度/深度/时间坐标、边界数组（`time_bnds`, `lev_bnds`, `vertices_latitude/longitude`）与 CF-1.7 属性，并将缺失值统一编码为 `1e20`，可直接输入 `CDO`、`xarray`、`NCO`、`NCL`。
- **任意组合情景、变量与模式**：支持 `historical`、`ssp126`、`ssp245`、`ssp370`、`ssp585`、`piControl`、`abrupt-4xCO2`、`1pctCO2` 等任意 CMIP6 情景，自动识别 `Omon` / `SImon` / `Amon` / `Ofx` 等 `table_id`（也可通过 `变量:表名` 如 `tas:Amon` 显式指定）。
- **智能避坑与跨变量成员对齐**：
  - 自动校验时间轴覆盖范围，避开云端仅包含延伸期（如 `2181–2300`）的数据集；
  - 多变量联合下载时自动优先挑选同一模式的共同 `member_id`（如 `thetao / so / uo / vo` 使用完全一致的集合成员）。
- **低内存、可断点续传、防损坏**：
  - 按 `24` 个月分批流式读写，大三维海洋场峰值内存低于 `1 GB`；
  - 默认 `zlib=1` 轻度压缩，约节省 50% 磁盘空间；
  - 先写入 `.nc.part`，写完校验通过后再原子改名为正式 `.nc`；中断后重跑自动跳过已完成的完整文件，网络抖动自动指数退避重试。
- **可选 ESGF 回退**：开启 `--esgf-fallback` 后，对 Google Cloud 缺失的个别数据集自动从 ESGF ORNL Bridge 检索 HTTP 镜像、断点续传、SHA256/MD5 校验并用 `ncrcat` 合并。

---

## 一、环境安装

推荐使用 Conda 环境（Python 3.9+）：

```bash
conda create -n cmip6dl python=3.11 -y
conda activate cmip6dl
pip install -r requirements.txt
```

或使用 `conda-forge` 一次性安装：

```bash
conda install -c conda-forge "zarr>=2.12,<3" fsspec aiohttp netCDF4 cftime numpy pandas requests -y
```

> 如需使用 `--esgf-fallback` 自动合并多时间分片，请确保系统已安装 `curl` 和 `ncrcat`（NCO）。

---

## 二、快速安装为全局命令 `cmip6dl`（推荐）

把脚本首行 `#!/usr/bin/env python3` 改为你的 Conda Python 绝对路径（或在激活环境后直接运行），并建立软链到 `~/bin`：

```bash
chmod +x cmip6_universal_downloader.py
mkdir -p ~/bin
ln -sf "$(pwd)/cmip6_universal_downloader.py" ~/bin/cmip6dl
```

确认 `~/bin` 在 `PATH` 中后，即可在任意目录直接执行 `cmip6dl`（无需每次输入 Python 路径和脚本路径）。

---

## 三、使用方法

提供**两种使用方式**：直接修改脚本顶部 `USER_CONFIG` 后运行，或直接通过命令行参数灵活覆盖。

### 1. 查询目录可用性（不下载，几秒出表）

查看 `historical` 情景下哪些 CMIP6 模式同时拥有 `thetao` 和 `so`：

```bash
cmip6dl --exp historical --vars thetao so --models ALL --list
```

### 2. 预演下载计划（`--dry-run`，不写文件）

预览即将下载的模式、成员、网格、数组维度与预计大小：

```bash
cmip6dl --exp ssp245 --vars tos siconc --models 44 --dry-run
```

### 3. 正式下载（常用场景示例）

**示例 A：下载指定模式的多种情景与变量**

```bash
cmip6dl --root-dir /data/CMIP6 \
  --exp historical ssp126 ssp245 ssp585 \
  --vars thetao so tos siconc \
  --models CESM2 UKESM1-0-LL CanESM5
```

**示例 B：显式指定 `table_id`（如大气月均或日均数据）**

```bash
cmip6dl --root-dir /data/CMIP6 \
  --exp historical ssp585 \
  --vars tas:Amon pr:Amon psl:Amon \
  --models ALL
```

**示例 C：下载某情景下全部可用模式，或指定单个模式的全部集合成员**

```bash
# 下载 piControl 全部可用模式的 1–200 年海表温度
cmip6dl --exp piControl --vars tos --models ALL --start-year 1 --end-year 200

# 下载 CanESM5 在 ssp585 下的全部集合成员 (r*i*p*f*)
cmip6dl --exp ssp585 --vars tos --models CanESM5 --member ALL
```

**示例 D：从文本文件读取自定义模式清单（每行一个模式名，支持 `#` 注释）**

```bash
cmip6dl --exp ssp370 --vars thetao so --models-file my_models.txt --esgf-fallback
```

**示例 E：集群后台按顺序队列下载（先下 `thetao / so`，再下 `uo / vo`）**

```bash
nohup bash -c '
  cmip6dl --root-dir /data/CMIP6 --exp ssp585 --vars thetao so --models 44 --esgf-fallback &&
  cmip6dl --root-dir /data/CMIP6 --exp ssp585 --vars uo vo --models 44
' > cmip6_queue.log 2>&1 < /dev/null &

# 实时查看日志
tail -f cmip6_queue.log
```

---

## 四、主要参数说明

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--root-dir` | `./CMIP6` | 输出根目录 |
| `--subdir` | `combine` | 变量目录下的子目录名；传入 `""` 可取消该层目录 |
| `--exp` | `ssp585` | 一个或多个情景（如 `historical ssp245 ssp585 piControl`） |
| `--vars` | `thetao so` | 一个或多个变量，支持 `变量:表名`（如 `tas:Amon`） |
| `--table` | 自动识别 | 强制覆盖全部变量的 `table_id`（如 `Omon`, `Amon`, `SImon`, `day`） |
| `--models` | `44` | `44`（内置 44 模式）、`ALL`（全部可用模式）或手写模式名列表 |
| `--models-file` | 无 | 从文本文件读取模式名列表 |
| `--member` | `auto` | `auto`（自动优选共同成员）、`ALL`（全部成员）或指定如 `r1i1p1f1` |
| `--grid-order` | `gn gr gr1 gr2` | 网格优先级顺序 |
| `--start-year` / `--end-year` | 按情景自动 | `historical` 默认 `1850–2014`，`ssp*` 默认 `2015–2100`，其余情景默认全时段 |
| `--batch-months` | `24` | 每次流式拉取并写入的月数（越大越快但内存略增） |
| `--complevel` | `1` | NetCDF4 zlib 压缩等级（`0` 不压缩最快，`1` 轻度压缩推荐，`4` 体积更小） |
| `--esgf-fallback` | 关闭 | Google Cloud 缺失时自动回退至 ESGF ORNL Bridge 下载 |
| `--no-enforce-member` | 关闭 | 若本地已有任意成员则跳过，不强制跨变量成员一致 |
| `--catalog-cache` | `~/.cache/cmip6_universal_downloader/cmip6_gcs_catalog.csv` | GCS 目录本地缓存路径 |
| `--refresh-catalog` | 关闭 | 强制重新下载最新 GCS CMIP6 目录 |
| `--list` | 关闭 | 仅打印可用模式与成员清单 |
| `--dry-run` | 关闭 | 仅预演下载计划，不写入文件 |

---

## 五、输出目录结构

默认按如下标准结构自动归档，便于后续批处理脚本或 CDO 批量插值直接读取：

```text
<root_dir>/
└── <experiment>/                 # 如 ssp585, historical, ssp245
    └── <variable>/               # 如 thetao, so, uo, vo, tos, siconc
        └── combine/              # 可通过 --subdir 修改或取消
            └── <MODEL>/          # 如 CESM2, UKESM1-0-LL
                └── <var>_<table>_<MODEL>_<exp>_<member>_<grid>_<YYYYMM>-<YYYYMM>.nc
```

---

## 六、常见问题

1. **目录文件 `cmip6_gcs_catalog.csv` 多大？会每次重下吗？**
   约 80 MB，首次运行自动下载并缓存到 `~/.cache/cmip6_universal_downloader/`，后续运行直接秒读本地缓存；如需更新官方最新索引，加 `--refresh-catalog` 即可。
2. **下载中途断网或被 kill 怎么办？**
   直接重新执行同一命令即可：未写完的 `.nc.part` 会被自动清理重下，已完成的完整 `.nc` 会自动跳过。
3. **为什么要安装 `zarr<3`？**
   Google Cloud CMIP6 Zarr 仓库采用 Zarr v2 consolidated metadata 格式，使用 `zarr>=2.12,<3` 兼容性最稳妥。

---

## License

MIT License
