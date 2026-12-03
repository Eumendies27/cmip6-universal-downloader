#!/usr/bin/env python3
"""
================================================================================
 Universal CMIP6 Multi-Scenario / Multi-Variable / Multi-Model Downloader
 (cmip6_universal_downloader.py)
================================================================================
Data sources:
  1. Primary: Google Cloud Public CMIP6 Zarr over HTTPS (no Google account or
     ESGF login required), streaming time-chunked directly into CF-1.7 NetCDF4
     files (100% compatible with CDO / xarray / NCO / NCL).
  2. Optional fallback (--esgf-fallback): ESGF ORNL Bridge HTTP download with
     curl resume, SHA256/MD5 verification, and ncrcat merging.

Quick start:
  python3 cmip6_universal_downloader.py --exp historical --vars thetao so --models ALL --list
  python3 cmip6_universal_downloader.py --exp ssp245 --vars tos siconc --models 44 --dry-run
  python3 cmip6_universal_downloader.py --exp ssp585 --vars thetao so --models CESM2 UKESM1-0-LL
================================================================================
"""

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import time
import warnings

import cftime
import fsspec
import netCDF4 as nc
import numpy as np
import pandas as pd
import requests
import zarr

warnings.filterwarnings("ignore")

# ==============================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>  USER CONFIG (Edit Here)  <<<<<<<<<<<<<<<<<<<<<<<<
# ==============================================================================
USER_CONFIG = {
    # 1) Output root directory: files are saved as
    #    <root_dir>/<exp>/<var>/<subdir>/<MODEL>/<var>_<table>_<MODEL>_<exp>_<member>_<grid>_<ym0>-<ym1>.nc
    "root_dir": "./CMIP6",
    "subdir": "combine",  # Set to "" to save directly under <root_dir>/<exp>/<var>/<MODEL>/

    # 2) Experiments / scenarios (list, supports multiple at once)
    #    Examples: "historical", "ssp126", "ssp245", "ssp370", "ssp585",
    #              "piControl", "abrupt-4xCO2", "1pctCO2", "hist-nat", "hist-GHG"
    "experiments": ["ssp585"],

    # 3) Variables (auto-maps table_id, or specify explicitly as "var:table", e.g. "tas:Amon")
    "variables": ["thetao", "so"],

    # 4) Models:
    #    - ["44"]                         -> Built-in 44 CMIP6 ocean/climate models
    #    - ["ALL"]                        -> All available CMIP6 models for the chosen exp + vars
    #    - ["CESM2", "UKESM1-0-LL", ...]  -> Specific list of models
    "models": ["44"],

    # 5) Ensemble member (variant_label) policy:
    #    - "auto"     -> Automatically choose a member shared across all requested variables
    #                    (preferring r1i1p1f1 etc.) and covering the full requested time range
    #    - "ALL"      -> Download all available ensemble members for each model
    #    - "r1i1p1f1" -> Force a specific member
    "member": "auto",

    # 6) Grid label preference order
    "grid_order": ["gn", "gr", "gr1", "gr2"],

    # 7) Time window (None = auto per experiment: historical->1850-2014, ssp*->2015-2100, others->full)
    "start_year": None,
    "end_year": None,

    # 8) Performance & reliability
    "batch_months": 24,       # Months streamed per batch (24-48 keeps RAM < ~1 GB)
    "complevel": 1,           # NetCDF4 zlib level (0=uncompressed fastest, 1=light ~50% smaller, 4=smallest)
    "max_retries": 5,         # Automatic retries with exponential backoff on network hiccups
    "esgf_fallback": False,   # Fallback to ESGF ORNL Bridge when absent from Google Cloud
    "enforce_consistent_member": True,  # Keep the same member_id across all requested variables
    "dry_run": False,         # True = inspect & print plan without writing files
}
# ==============================================================================


# ===================== Constants & Default Mappings =====================
DEFAULT_CATALOG_CACHE = os.path.expanduser("~/.cache/cmip6_universal_downloader/cmip6_gcs_catalog.csv")
CATALOG_URL = "https://storage.googleapis.com/cmip6/cmip6-zarr-consolidated-stores.csv"
ESGF_BRIDGE_URL = "https://esgf-node.ornl.gov/esgf-1-5-bridge"

# Built-in 44 CMIP6 model preset
MODELS_44 = [
    "ACCESS-CM2", "AWI-CM-1-1-MR", "BCC-CSM2-MR", "CAMS-CSM1-0", "CAS-ESM2-0",
    "CESM2", "CESM2-WACCM", "CIESM", "CMCC-CM2-SR5", "CMCC-ESM2",
    "CNRM-CM6-1", "CNRM-ESM2-1", "CanESM5", "CanESM5-1", "CanESM5-CanOE",
    "E3SM-1-0", "E3SM-1-1", "E3SM-1-1-ECA", "EC-Earth3", "EC-Earth3-CC",
    "EC-Earth3-Veg", "EC-Earth3-Veg-LR", "FGOALS-f3-L", "FGOALS-g3", "FIO-ESM-2-0",
    "GFDL-CM4", "GFDL-ESM4", "GISS-E2-1-G", "HadGEM3-GC31-LL", "INM-CM4-8",
    "INM-CM5-0", "IPSL-CM6A-LR", "KIOST-ESM", "MCM-UA-1-0", "MIROC-ES2L",
    "MIROC6", "MPI-ESM1-2-HR", "MPI-ESM1-2-LR", "MRI-ESM2-0", "NESM3",
    "NorESM2-LM", "NorESM2-MM", "TaiESM1", "UKESM1-0-LL",
]

# Common variable -> default CMIP6 table_id (override anytime with "var:table" or --table)
DEFAULT_TABLE_MAP = {
    # Ocean monthly (Omon)
    "thetao": "Omon", "so": "Omon", "uo": "Omon", "vo": "Omon", "wo": "Omon",
    "tos": "Omon", "sos": "Omon", "zos": "Omon", "mlotst": "Omon", "mlotstmax": "Omon",
    "hfds": "Omon", "wfo": "Omon", "friver": "Omon", "fsitherm": "Omon",
    "tauuo": "Omon", "tauvo": "Omon", "hfbasin": "Omon", "msftmz": "Omon",
    "msftbarot": "Omon", "o2": "Omon", "o2os": "Omon", "chlos": "Omon", "fgco2": "Omon",
    # Sea ice monthly (SImon)
    "siconc": "SImon", "sithick": "SImon", "sivol": "SImon", "siu": "SImon", "siv": "SImon",
    "simass": "SImon", "sisnthick": "SImon",
    # Atmosphere monthly (Amon)
    "tas": "Amon", "ts": "Amon", "pr": "Amon", "evspsbl": "Amon", "psl": "Amon",
    "hfls": "Amon", "hfss": "Amon", "rlds": "Amon", "rlus": "Amon", "rlut": "Amon",
    "rsds": "Amon", "rsus": "Amon", "rsdt": "Amon", "rsut": "Amon",
    "uas": "Amon", "vas": "Amon", "ua": "Amon", "va": "Amon", "zg": "Amon", "ta": "Amon",
    # Fixed fields (Ofx / fx)
    "areacello": "Ofx", "deptho": "Ofx", "sftof": "Ofx", "volcello": "Ofx",
    "areacella": "fx", "sftlf": "fx",
}

DEFAULT_EXP_YEARS = {
    "historical": (1850, 2014),
    "ssp119": (2015, 2100),
    "ssp126": (2015, 2100),
    "ssp245": (2015, 2100),
    "ssp370": (2015, 2100),
    "ssp434": (2015, 2100),
    "ssp460": (2015, 2100),
    "ssp585": (2015, 2100),
}


# ===================== Helper Functions =====================
def ensure_catalog(cache_path: str, refresh: bool = False) -> pd.DataFrame:
    os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
    if refresh or not os.path.exists(cache_path) or os.path.getsize(cache_path) < 10_000_000:
        print(f"[CATALOG] Downloading Google Cloud CMIP6 catalog -> {cache_path} ...", flush=True)
        tmp = cache_path + ".part"
        r = requests.get(CATALOG_URL, stream=True, timeout=60)
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
        os.replace(tmp, cache_path)
    return pd.read_csv(cache_path)


def parse_var_spec(spec: str, default_table: str = None):
    if ":" in spec:
        v, t = spec.split(":", 1)
        return v.strip(), t.strip()
    v = spec.strip()
    return v, default_table or DEFAULT_TABLE_MAP.get(v)


def parse_filename_meta(fn: str, exp: str):
    pat = rf"_{re.escape(exp)}_(r\d+i\d+p\d+f\d+)_([^_]+)(?:_(\d{{6}})-(\d{{6}}))?\.nc$"
    m = re.search(pat, fn)
    if m:
        return m.group(1), m.group(2), m.group(3), m.group(4)
    return None, None, None, None


def get_model_dir(root_dir: str, exp: str, var: str, subdir: str, model: str) -> str:
    if subdir:
        return os.path.join(root_dir, exp, var, subdir, model)
    return os.path.join(root_dir, exp, var, model)


def inspect_local_files(root_dir: str, exp: str, var: str, subdir: str, model: str,
                        symlink_from: str = None, symlink_to: str = None):
    found = []
    for suffix in ("", "_bak"):
        mdir = get_model_dir(root_dir, exp, var, subdir, model + suffix)
        if not os.path.isdir(mdir):
            continue
        for fn in sorted(os.listdir(mdir)):
            if not fn.endswith(".nc"):
                continue
            full = os.path.join(mdir, fn)
            mem, grid, ym0, ym1 = parse_filename_meta(fn, exp)
            if os.path.exists(full) and os.path.getsize(full) > 500_000:
                found.append({
                    "status": "OK" if suffix == "" else "OK_BAK",
                    "path": full, "member": mem, "grid": grid,
                    "size_gb": os.path.getsize(full) / 1e9,
                })
            elif os.path.islink(full) and symlink_from and symlink_to:
                raw_tgt = os.readlink(full)
                fixed_tgt = raw_tgt.replace(symlink_from, symlink_to)
                if os.path.exists(fixed_tgt) and os.path.getsize(fixed_tgt) > 500_000:
                    found.append({
                        "status": "BROKEN_LINK_FIXABLE",
                        "path": full, "old_target": raw_tgt, "fixed_target": fixed_tgt,
                        "member": mem, "grid": grid,
                        "size_gb": os.path.getsize(fixed_tgt) / 1e9,
                    })
    return found


def fix_symlink(info: dict, dry_run: bool = False):
    p, tgt = info["path"], info["fixed_target"]
    if dry_run:
        print(f"  [DRY-RUN FIX LINK] {p} -> {tgt} ({info['size_gb']:.2f} GB)", flush=True)
        return
    tmp = p + ".newlink"
    if os.path.lexists(tmp):
        os.unlink(tmp)
    os.symlink(tgt, tmp)
    os.replace(tmp, p)
    print(f"  [FIXED LINK] {p} -> {tgt} ({info['size_gb']:.2f} GB)", flush=True)


def open_gcs_zarr(zstore: str):
    url = zstore.replace("gs://", "https://storage.googleapis.com/")
    mapper = fsspec.get_mapper(url)
    try:
        return zarr.open_consolidated(mapper, mode="r")
    except Exception:
        return zarr.open_group(mapper, mode="r")


def decode_time_ym(tarr):
    n = len(tarr)
    tvals = np.asarray(tarr[:])
    units = str(tarr.attrs.get("units", ""))
    cal = str(tarr.attrs.get("calendar", "standard"))
    for fn in (nc.num2date, cftime.num2date):
        try:
            dates = fn(tvals, units=units, calendar=cal)
            yrs = np.array([int(d.year) for d in dates], dtype=int)
            mons = np.array([int(d.month) for d in dates], dtype=int)
            if len(yrs) == n and 0 <= yrs.min() and yrs.max() <= 9999:
                return yrs, mons, tvals
        except Exception:
            pass
    return None, None, tvals


def member_sort_key(mem: str):
    m = re.match(r"r(\d+)i(\d+)p(\d+)f(\d+)", str(mem))
    return tuple(int(x) for x in m.groups()) if m else (9999, 9999, 9999, 9999)


def sanitize_attr(val):
    if isinstance(val, (str, int, float, np.integer, np.floating)):
        return val
    if isinstance(val, (list, tuple, np.ndarray)):
        arr = np.asarray(val)
        if arr.dtype.kind in ("i", "u", "f"):
            return arr
        return " ".join(str(x) for x in val)
    return str(val)


def select_gcs_candidates(
    cat_exp: pd.DataFrame,
    model: str,
    var: str,
    table: str,
    member_mode: str,
    preferred_mems: list,
    grid_order: list,
    start_year,
    end_year,
):
    sub = cat_exp[(cat_exp["source_id"] == model) & (cat_exp["variable_id"] == var)]
    if table:
        sub_t = sub[sub["table_id"] == table]
        if len(sub_t) > 0:
            sub = sub_t
    if len(sub) == 0:
        return []

    mems_all = sorted(sub["member_id"].unique(), key=member_sort_key)

    if member_mode.upper() == "ALL":
        target_mems = mems_all
        pick_all = True
    elif member_mode.lower() != "auto":
        target_mems = [member_mode] if member_mode in mems_all else []
        pick_all = False
    else:
        ordered = []
        for pm in preferred_mems:
            if pm and pm in mems_all and pm not in ordered:
                ordered.append(pm)
        for m in mems_all:
            if m not in ordered:
                ordered.append(m)
        target_mems = ordered
        pick_all = False

    results = []
    for mem in target_mems:
        sub_m = sub[sub["member_id"] == mem]
        grids = list(sub_m["grid_label"].unique())
        ordered_grids = [g for g in grid_order if g in grids] + [g for g in grids if g not in grid_order]

        picked_for_mem = None
        for grid in ordered_grids:
            sub_mg = sub_m[sub_m["grid_label"] == grid]
            if "version" in sub_mg.columns:
                sub_mg = sub_mg.sort_values("version", ascending=False)
            for _, row in sub_mg.iterrows():
                zstore = str(row["zstore"])
                t_id = str(row["table_id"])
                try:
                    g = open_gcs_zarr(zstore)
                    if var not in g:
                        continue
                    vdims = list(g[var].attrs.get("_ARRAY_DIMENSIONS", []))
                    if "time" in vdims and "time" in g and (start_year is not None or end_year is not None):
                        yrs, _, _ = decode_time_ym(g["time"])
                        if yrs is not None:
                            if start_year is not None and yrs.min() > start_year + 2:
                                continue
                            if end_year is not None and yrs.max() < end_year - 1:
                                continue
                    picked_for_mem = {
                        "zstore": zstore,
                        "table_id": t_id,
                        "member_id": str(row["member_id"]),
                        "grid_label": str(row["grid_label"]),
                        "version": str(row.get("version", "")),
                    }
                    break
                except Exception:
                    continue
            if picked_for_mem is not None:
                break

        if picked_for_mem is not None:
            results.append(picked_for_mem)
            if not pick_all:
                break

    return results


def stream_zarr_to_netcdf(
    zstore: str,
    exp: str,
    var: str,
    out_dir: str,
    model: str,
    table_id: str,
    member_id: str,
    grid_label: str,
    start_year=None,
    end_year=None,
    batch_months: int = 24,
    complevel: int = 1,
    max_retries: int = 5,
    dry_run: bool = False,
):
    g = open_gcs_zarr(zstore)
    if var not in g:
        raise KeyError(f"Variable {var!r} not in {zstore}")

    vobj = g[var]
    vdims = list(vobj.attrs.get("_ARRAY_DIMENSIONS", []))
    has_time = ("time" in vdims) and ("time" in g)

    if has_time:
        yrs, mons, _ = decode_time_ym(g["time"])
        if yrs is not None and (start_year is not None or end_year is not None):
            y0 = start_year if start_year is not None else int(yrs.min())
            y1 = end_year if end_year is not None else int(yrs.max())
            t_idx = np.flatnonzero((yrs >= y0) & (yrs <= y1))
            if len(t_idx) == 0:
                raise ValueError(f"No time steps in [{y0}, {y1}] for {zstore}")
            t0, t1 = int(t_idx[0]), int(t_idx[-1]) + 1
            ym_str = f"_{yrs[t0]:04d}{mons[t0]:02d}-{yrs[t1 - 1]:04d}{mons[t1 - 1]:02d}"
        else:
            t0, t1 = 0, len(g["time"])
            ym_str = f"_{yrs[0]:04d}{mons[0]:02d}-{yrs[-1]:04d}{mons[-1]:02d}" if yrs is not None else ""
        n_time = t1 - t0
        spatial_shape = vobj.shape[1:]
    else:
        t0, t1, n_time = 0, 1, 1
        ym_str = ""
        spatial_shape = vobj.shape

    out_name = f"{var}_{table_id}_{model}_{exp}_{member_id}_{grid_label}{ym_str}.nc"
    out_path = os.path.join(out_dir, out_name)
    part_path = out_path + ".part"

    est_raw_gb = (int(np.prod(spatial_shape)) * (n_time if has_time else 1) * 4) / 1e9

    if os.path.exists(out_path) and os.path.getsize(out_path) > 500_000:
        print(f"  [SKIP] Already exists: {out_path} ({os.path.getsize(out_path)/1e9:.2f} GB)", flush=True)
        return out_path

    if dry_run:
        shp_txt = f"({n_time}, {spatial_shape})" if has_time else str(spatial_shape)
        print(
            f"  [DRY-RUN GCS] {exp:10s} {model:18s} {var:8s} ({table_id}) {member_id}/{grid_label} "
            f"shape={shp_txt} ~{est_raw_gb:.2f} GB raw -> {out_name}",
            flush=True,
        )
        return out_path

    os.makedirs(out_dir, exist_ok=True)
    if os.path.exists(part_path):
        os.remove(part_path)

    print(
        f"  [DOWNLOAD GCS] {exp} | {model} | {var} ({table_id}, {member_id}/{grid_label}, ~{est_raw_gb:.2f} GB raw)",
        flush=True,
    )
    t_wall0 = time.time()

    dim_sizes = {}
    all_keys = list(g.array_keys())
    for k in all_keys:
        arr = g[k]
        adims = list(arr.attrs.get("_ARRAY_DIMENSIONS", []))
        for dname, dsize in zip(adims, arr.shape):
            dim_sizes[dname] = n_time if (dname == "time" and has_time) else int(dsize)

    with nc.Dataset(part_path, "w", format="NETCDF4") as ds:
        for ak, av in g.attrs.items():
            if not ak.startswith("_"):
                try:
                    ds.setncattr(ak, sanitize_attr(av))
                except Exception:
                    pass
        ds.setncattr("downloaded_from_gcs_zstore", zstore)
        ds.setncattr("download_script", "cmip6_universal_downloader.py")

        for dname, dsize in dim_sizes.items():
            ds.createDimension(dname, None if dname == "time" else dsize)

        for k in all_keys:
            if k == var:
                continue
            arr = g[k]
            adims = tuple(arr.attrs.get("_ARRAY_DIMENSIONS", []))
            if not adims or arr.dtype.kind in ("U", "O", "S"):
                continue
            fv_c = arr.fill_value if (arr.fill_value is not None and np.isscalar(arr.fill_value)) else None
            ncv = ds.createVariable(k, arr.dtype, adims, zlib=True, complevel=1, fill_value=fv_c)
            for ak, av in arr.attrs.items():
                if ak not in ("_ARRAY_DIMENSIONS", "_FillValue", "missing_value"):
                    try:
                        ncv.setncattr(ak, sanitize_attr(av))
                    except Exception:
                        pass
            if has_time and "time" in adims:
                slc = tuple(slice(t0, t1) if d == "time" else slice(None) for d in adims)
                ncv[:] = arr[slc]
            else:
                ncv[:] = arr[:]

        out_dtype = np.float32 if vobj.dtype.kind == "f" else vobj.dtype
        fv = np.float32(1e20)
        raw_fv = vobj.attrs.get("_FillValue", vobj.fill_value)
        if raw_fv is not None and np.isscalar(raw_fv):
            try:
                if np.isfinite(float(raw_fv)):
                    fv = np.float32(raw_fv)
            except Exception:
                pass

        chunks = tuple(
            min(12, n_time) if (d == "time" and has_time) else min(dim_sizes[d], vobj.chunks[i])
            for i, d in enumerate(vdims)
        )
        ncv = ds.createVariable(
            var, out_dtype, tuple(vdims),
            zlib=(complevel > 0), complevel=complevel, chunksizes=chunks, fill_value=fv,
        )
        for ak, av in vobj.attrs.items():
            if ak not in ("_ARRAY_DIMENSIONS", "_FillValue", "missing_value"):
                try:
                    ncv.setncattr(ak, sanitize_attr(av))
                except Exception:
                    pass
        ncv.setncattr("missing_value", fv)

        if not has_time:
            block = np.asarray(vobj[:], dtype=out_dtype)
            if out_dtype == np.float32:
                block = np.where(np.isfinite(block), block, fv)
            ncv[:] = block
        else:
            z_tchunk = max(1, int(vobj.chunks[0]))
            step = max(z_tchunk, (batch_months // z_tchunk) * z_tchunk)
            finite_ok = False
            sp_elems = int(np.prod(spatial_shape))

            for i0 in range(0, n_time, step):
                i1 = min(n_time, i0 + step)
                block = None
                for attempt in range(1, max_retries + 1):
                    try:
                        block = np.asarray(vobj[t0 + i0 : t0 + i1], dtype=out_dtype)
                        break
                    except Exception as exc:
                        if attempt == max_retries:
                            raise
                        wait_s = min(30, 2 ** attempt)
                        print(f"    [RETRY {attempt}/{max_retries}] t=[{i0}:{i1}] {exc} (sleep {wait_s}s)", flush=True)
                        time.sleep(wait_s)

                if out_dtype == np.float32:
                    nan_mask = ~np.isfinite(block)
                    if not finite_ok and np.any(~nan_mask):
                        finite_ok = True
                    if np.any(nan_mask):
                        block = block.copy()
                        block[nan_mask] = fv
                ncv[i0:i1] = block

                elapsed = max(0.1, time.time() - t_wall0)
                speed = ((i1 * sp_elems * 4) / (1024.0 * 1024.0)) / elapsed
                if (i0 == 0) or (i1 == n_time) or ((i0 // step) % 4 == 0):
                    print(
                        f"    progress {i1:4d}/{n_time} ({100.0*i1/n_time:5.1f}%) | "
                        f"raw_rate={speed:5.1f} MB/s | elapsed={elapsed:5.1f}s",
                        flush=True,
                    )
            if not finite_ok:
                raise ValueError(f"All values are NaN/Inf in {out_name}!")

    with nc.Dataset(part_path, "r") as chk:
        assert var in chk.variables
        if has_time:
            assert chk.variables[var].shape[0] == n_time

    os.replace(part_path, out_path)
    dt = max(0.1, time.time() - t_wall0)
    print(f"  [DONE GCS] {out_path} ({os.path.getsize(out_path)/1e9:.2f} GB on disk, {dt:.1f}s)", flush=True)
    return out_path


def download_via_esgf_fallback(
    root_dir: str, exp: str, var: str, table_id: str, subdir: str, model: str,
    preferred_mem: str = None, start_year=None, end_year=None, dry_run: bool = False,
):
    params = {
        "project": "CMIP6", "experiment_id": exp, "variable_id": var,
        "source_id": model, "type": "File", "latest": "true",
        "limit": 200, "format": "application/solr+json",
    }
    if table_id:
        params["table_id"] = table_id
    if preferred_mem and preferred_mem.lower() not in ("auto", "all"):
        params["variant_label"] = preferred_mem

    try:
        r = requests.get(ESGF_BRIDGE_URL, params=params, timeout=25)
        r.raise_for_status()
        docs = r.json().get("response", {}).get("docs", [])
    except Exception as exc:
        print(f"  [ESGF ERR] {exp} {model} {var}: {exc}", flush=True)
        return None

    by_file = {}
    for d in docs:
        fn = d.get("title", "")
        if not fn.endswith(".nc"):
            continue
        m_yr = re.search(r"_(\d{4})\d{2}-(\d{4})\d{2}\.nc$", fn)
        if m_yr:
            f_y0, f_y1 = int(m_yr.group(1)), int(m_yr.group(2))
            if end_year is not None and f_y0 > end_year:
                continue
            if start_year is not None and f_y1 < start_year:
                continue
        urls = [u.split("|")[0] for u in d.get("url", []) if "|HTTPServer" in u]
        if not urls:
            continue
        entry = by_file.setdefault(fn, {
            "urls": [], "checksum": (d.get("checksum") or [None])[0],
            "checksum_type": (d.get("checksum_type") or ["SHA256"])[0],
            "size": d.get("size", 0), "table": (d.get("table_id") or [table_id or "Omon"])[0],
        })
        for u in urls:
            if u not in entry["urls"]:
                entry["urls"].append(u)

    if not by_file:
        print(f"  [ESGF NONE] {exp} {model} {var}", flush=True)
        return None

    groups = {}
    for fn, meta in by_file.items():
        mem, grid, _, _ = parse_filename_meta(fn, exp)
        groups.setdefault((mem, grid), []).append((fn, meta))
    chosen_key = sorted(groups.keys(), key=lambda x: member_sort_key(x[0]))[0]
    files_sorted = sorted(groups[chosen_key], key=lambda x: x[0])
    mem, grid = chosen_key
    t_id = files_sorted[0][1]["table"]
    tot_gb = sum(m["size"] for _, m in files_sorted) / 1e9

    if dry_run:
        host = files_sorted[0][1]["urls"][0].split("/")[2]
        print(
            f"  [DRY-RUN ESGF] {exp:10s} {model:18s} {var:8s} ({t_id}) {mem}/{grid} "
            f"files={len(files_sorted)} ~{tot_gb:.2f} GB (host: {host})",
            flush=True,
        )
        return "DRY_RUN"

    dl_dir = os.path.join(root_dir, exp, var, "download", f"_esgf_{model}_{mem}_{grid}")
    out_dir = get_model_dir(root_dir, exp, var, subdir, model)
    os.makedirs(dl_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)

    chunks = []
    for fn, meta in files_sorted:
        dst = os.path.join(dl_dir, fn)
        urls = sorted(meta["urls"], key=lambda u: ("globus.org" in u, "diasjp.net" in u))
        ok = os.path.exists(dst) and meta["size"] and os.path.getsize(dst) == meta["size"]
        if not ok:
            for u in urls:
                print(f"    [ESGF GET] {fn} <- {u.split('/')[2]}", flush=True)
                rc = subprocess.run(["curl", "-fSL", "-C", "-", "--connect-timeout", "15", "-o", dst, u]).returncode
                if rc == 0 and os.path.exists(dst) and os.path.getsize(dst) > 0:
                    ok = True
                    break
        if not ok:
            print(f"  [ESGF FAIL] {fn}", flush=True)
            return None
        if meta["checksum"]:
            h = hashlib.sha256() if str(meta["checksum_type"]).lower() == "sha256" else hashlib.md5()
            with open(dst, "rb") as fh:
                for blk in iter(lambda: fh.read(1024 * 1024), b""):
                    h.update(blk)
            if h.hexdigest().lower() != str(meta["checksum"]).lower():
                print(f"  [ESGF CHECKSUM FAIL] {fn}", flush=True)
                os.remove(dst)
                return None
        chunks.append(dst)

    _, _, ym0, _ = parse_filename_meta(files_sorted[0][0], exp)
    _, _, _, ym1 = parse_filename_meta(files_sorted[-1][0], exp)
    ym_str = f"_{ym0}-{ym1}" if (ym0 and ym1) else ""
    out_path = os.path.join(out_dir, f"{var}_{t_id}_{model}_{exp}_{mem}_{grid}{ym_str}.nc")
    part_path = out_path + ".part"
    if len(chunks) == 1:
        shutil.copy2(chunks[0], part_path)
    else:
        subprocess.run(["ncrcat", "-O", *chunks, part_path], check=True)
    os.replace(part_path, out_path)
    print(f"  [DONE ESGF] {out_path} ({os.path.getsize(out_path)/1e9:.2f} GB)", flush=True)
    return out_path


def resolve_models(model_args: list, models_file: str, cat_exp: pd.DataFrame, var_specs: list):
    if models_file:
        with open(models_file, "r", encoding="utf-8") as f:
            return [line.strip() for line in f if line.strip() and not line.strip().startswith("#")]
    if len(model_args) == 1 and model_args[0].upper() == "44":
        return list(MODELS_44)
    if len(model_args) == 1 and model_args[0].upper() == "ALL":
        vnames = [v for v, _ in var_specs]
        sub = cat_exp[cat_exp["variable_id"].isin(vnames)]
        return sorted(sub["source_id"].unique())
    return list(model_args)


def find_common_members(cat_exp: pd.DataFrame, model: str, var_specs: list):
    sets = []
    sub_m = cat_exp[cat_exp["source_id"] == model]
    for v, t in var_specs:
        sv = sub_m[sub_m["variable_id"] == v]
        if t:
            sv_t = sv[sv["table_id"] == t]
            if len(sv_t) > 0:
                sv = sv_t
        if len(sv) > 0:
            sets.append(set(sv["member_id"].unique()))
    if not sets:
        return []
    return sorted(set.intersection(*sets), key=member_sort_key)


def list_catalog_availability(cat: pd.DataFrame, exps: list, var_specs: list, model_args: list, models_file: str):
    for exp in exps:
        cat_exp = cat[cat["experiment_id"] == exp]
        models = resolve_models(model_args, models_file, cat_exp, var_specs)
        vnames = [v for v, _ in var_specs]
        print(f"\n================ Availability: {exp} | vars={vnames} ({len(models)} models) ================")
        full_count = 0
        for m in models:
            sub_m = cat_exp[cat_exp["source_id"] == m]
            per_v = []
            have_all = True
            for v, t in var_specs:
                sv = sub_m[sub_m["variable_id"] == v]
                if t and len(sv[sv["table_id"] == t]) > 0:
                    sv = sv[sv["table_id"] == t]
                n_mem = sv["member_id"].nunique()
                if n_mem == 0:
                    have_all = False
                per_v.append(f"{v}:{n_mem}")
            common = find_common_members(cat_exp, m, var_specs)
            if have_all and common:
                full_count += 1
            flag = "OK" if (have_all and common) else "PARTIAL"
            print(f"  [{flag:7s}] {m:20s} | {' '.join(per_v):32s} | common_members={common[:3]}")
        print(f"==> Models with all requested variables & common member in {exp}: {full_count} / {len(models)}\n")


# ===================== Main Entry =====================
def main():
    ap = argparse.ArgumentParser(
        description="Universal CMIP6 multi-scenario / multi-variable / multi-model downloader (GCS Zarr + ESGF fallback)",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    ap.add_argument("--root-dir", default=USER_CONFIG["root_dir"], help="Root output directory (default: ./CMIP6)")
    ap.add_argument("--subdir", default=USER_CONFIG["subdir"], help="Subdirectory under <var> (default: combine; pass '' to disable)")
    ap.add_argument("--catalog-cache", default=DEFAULT_CATALOG_CACHE, help="Local cache path for GCS CMIP6 catalog CSV")
    ap.add_argument("--exp", "--experiments", dest="experiments", nargs="+", default=USER_CONFIG["experiments"],
                    help="Experiment(s), e.g., historical ssp126 ssp245 ssp370 ssp585 piControl abrupt-4xCO2")
    ap.add_argument("--vars", "--variables", dest="variables", nargs="+", default=USER_CONFIG["variables"],
                    help="Variable(s), e.g., thetao so uo vo or explicit var:table like tas:Amon siconc:SImon")
    ap.add_argument("--table", default=None, help="Override CMIP6 table_id for all variables (e.g., Omon / Amon / SImon / day)")
    ap.add_argument("--models", nargs="+", default=USER_CONFIG["models"],
                    help="Model selection: 44 (built-in 44 models), ALL (all available), or explicit names")
    ap.add_argument("--models-file", default=None, help="Path to a text file with one model name per line")
    ap.add_argument("--member", default=USER_CONFIG["member"], help="Ensemble member: auto / ALL / explicit (e.g., r1i1p1f1)")
    ap.add_argument("--grid-order", nargs="+", default=USER_CONFIG["grid_order"], help="Grid priority (default: gn gr gr1 gr2)")
    ap.add_argument("--start-year", type=int, default=USER_CONFIG["start_year"], help="Start year (default: auto per experiment)")
    ap.add_argument("--end-year", type=int, default=USER_CONFIG["end_year"], help="End year (default: auto per experiment)")
    ap.add_argument("--batch-months", type=int, default=USER_CONFIG["batch_months"], help="Months streamed per batch (default: 24)")
    ap.add_argument("--complevel", type=int, default=USER_CONFIG["complevel"], help="NetCDF4 zlib level 0-4 (default: 1)")
    ap.add_argument("--esgf-fallback", action="store_true", default=USER_CONFIG["esgf_fallback"], help="Fallback to ESGF ORNL bridge if absent from GCS")
    ap.add_argument("--no-enforce-member", action="store_true", help="Skip if any local member exists instead of enforcing cross-variable consistency")
    ap.add_argument("--fix-symlinks-from", default=None, help="Old path prefix in broken symlinks to repair")
    ap.add_argument("--fix-symlinks-to", default=None, help="New path prefix to replace --fix-symlinks-from")
    ap.add_argument("--refresh-catalog", action="store_true", help="Force re-download of the GCS CMIP6 catalog CSV")
    ap.add_argument("--list", action="store_true", help="List available models & members in GCS catalog and exit")
    ap.add_argument("--dry-run", action="store_true", default=USER_CONFIG["dry_run"], help="Preview download plan without writing files")
    args = ap.parse_args()

    enforce_member = USER_CONFIG["enforce_consistent_member"] and (not args.no_enforce_member)
    var_specs = [parse_var_spec(v, args.table) for v in args.variables]
    cat = ensure_catalog(args.catalog_cache, refresh=args.refresh_catalog)

    if args.list:
        list_catalog_availability(cat, args.experiments, var_specs, args.models, args.models_file)
        return

    for exp in args.experiments:
        cat_exp = cat[cat["experiment_id"] == exp]
        models = resolve_models(args.models, args.models_file, cat_exp, var_specs)

        def_y0, def_y1 = DEFAULT_EXP_YEARS.get(exp, (None, None))
        y0 = args.start_year if args.start_year is not None else def_y0
        y1 = args.end_year if args.end_year is not None else def_y1

        print("========================================================================")
        print(f" Experiment: {exp} | Years: {y0}-{y1} | Vars: {var_specs} | Models: {len(models)}")
        print(f" Output: {args.root_dir}/{exp}/<var>/{args.subdir or '<MODEL>'}")
        print(f" Member: {args.member} | Grid: {args.grid_order} | Mode: {'DRY-RUN' if args.dry_run else 'LIVE'}")
        print("========================================================================\n", flush=True)

        stats = {"ok": 0, "fixed_links": 0, "gcs": 0, "esgf": 0, "missing": [], "failed": []}

        for m in models:
            local_by_v = {
                v: inspect_local_files(
                    args.root_dir, exp, v, args.subdir, m,
                    symlink_from=args.fix_symlinks_from, symlink_to=args.fix_symlinks_to,
                )
                for v, _ in var_specs
            }
            local_mems = [x["member"] for lst in local_by_v.values() for x in lst if x.get("member")]
            common_gcs_mems = find_common_members(cat_exp, m, var_specs)

            pref_mems = []
            for cand in (
                [x for x in local_mems if x in common_gcs_mems]
                + common_gcs_mems
                + local_mems
                + ["r1i1p1f1", "r1i1p1f2", "r1i1p1f3", "r2i1p1f1"]
            ):
                if cand and cand not in pref_mems:
                    pref_mems.append(cand)

            for v, table in var_specs:
                items = local_by_v[v]

                fixable = [x for x in items if x["status"] == "BROKEN_LINK_FIXABLE"]
                if fixable:
                    for fx in fixable:
                        fix_symlink(fx, dry_run=args.dry_run)
                        stats["fixed_links"] += 1
                    if args.member.upper() != "ALL":
                        continue

                existing_ok = [x for x in items if x["status"] in ("OK", "OK_BAK")]
                existing_mems = {x["member"] for x in existing_ok if x.get("member")}

                if existing_ok and args.member.upper() != "ALL":
                    target_mem = args.member if args.member.lower() != "auto" else (pref_mems[0] if pref_mems else None)
                    if (not enforce_member) or (target_mem is None) or (target_mem in existing_mems):
                        stats["ok"] += 1
                        continue
                    cands_check = select_gcs_candidates(
                        cat_exp, m, v, table, target_mem, [target_mem], args.grid_order, y0, y1
                    )
                    if not cands_check:
                        stats["ok"] += 1
                        continue
                    print(f"  [MEMBER SYNC] {exp} {m} {v}: local={sorted(existing_mems)}, fetching {target_mem}", flush=True)

                cands = select_gcs_candidates(
                    cat_exp, m, v, table, args.member, pref_mems, args.grid_order, y0, y1
                )
                if cands:
                    out_dir = get_model_dir(args.root_dir, exp, v, args.subdir, m)
                    for st in cands:
                        if st["member_id"] in existing_mems and args.member.upper() == "ALL":
                            stats["ok"] += 1
                            continue
                        try:
                            stream_zarr_to_netcdf(
                                zstore=st["zstore"], exp=exp, var=v, out_dir=out_dir,
                                model=m, table_id=st["table_id"], member_id=st["member_id"],
                                grid_label=st["grid_label"], start_year=y0, end_year=y1,
                                batch_months=args.batch_months, complevel=args.complevel,
                                max_retries=USER_CONFIG["max_retries"], dry_run=args.dry_run,
                            )
                            stats["gcs"] += 1
                        except Exception as exc:
                            print(f"  [FAIL GCS] {exp} {m} {v} {st['member_id']}: {exc}", flush=True)
                            stats["failed"].append((exp, m, v, str(exc)))
                elif args.esgf_fallback:
                    res = download_via_esgf_fallback(
                        args.root_dir, exp, v, table, args.subdir, m,
                        preferred_mem=(args.member if args.member.lower() not in ("auto", "all") else (pref_mems[0] if pref_mems else None)),
                        start_year=y0, end_year=y1, dry_run=args.dry_run,
                    )
                    if res:
                        stats["esgf"] += 1
                    else:
                        stats["missing"].append((exp, m, v))
                else:
                    print(f"  [NOT IN GCS] {exp:10s} {m:18s} {v:6s} (pass --esgf-fallback to try ESGF)", flush=True)
                    stats["missing"].append((exp, m, v))

        print("\n------------------------------------------------------------------------")
        print(f" [{exp}] Summary: ok={stats['ok']} | fixed_links={stats['fixed_links']} | "
              f"gcs={stats['gcs']} | esgf={stats['esgf']} | missing={len(stats['missing'])} | failed={len(stats['failed'])}")
        if stats["missing"]:
            print("   Missing:", stats["missing"])
        if stats["failed"]:
            print("   Failed :", stats["failed"])
        print("------------------------------------------------------------------------\n", flush=True)


if __name__ == "__main__":
    main()
