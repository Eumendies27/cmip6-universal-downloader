#!/usr/bin/env python3
"""
================================================================================
 CMIP6 Universal Safe Regridder (cmip6_universal_regrid.py / cmip6regrid)
================================================================================
Unified 4-mode safe CMIP6 regridder onto regular lat/lon (default 1-deg r360x180,
lon=0..359, lat=-89.5..89.5):
  - ocean3d : 3D ocean with depth (thetao, so, uo, vo, ...)
              cm->m unit guard + spherical NN + 40-level intlevelx + clamping guard
  - ocean2d : 2D ocean/sea-ice without depth (tos, sos, zos, mlotst, siconc, ...)
              spherical NN (preserves coastline without land leakage) + 2D check
  - atm3d   : 3D atmosphere with pressure levels (ta, ua, va, zg, hus, ...)
              hPa/Pa unit guard + periodic-lon bilinear + ln(p) interp (no extrap) + clamping guard
  - atm2d   : 2D atmosphere without pressure levels (tas, ts, pr, psl, hfls, ...)
              periodic-lon bilinear (or NN fallback) + 2D check

Usage examples:
  # 1) Audit existing processed files (auto-detects 2D / ocean3D / atm3D):
  cmip6regrid --check-only --var thetao --out-dir ./CMIP6_regrid/ssp585/thetao/processed

  # 2) Regrid 2D ocean SST/SSS across all models in ssp585:
  cmip6regrid --cmip6-root ./CMIP6 --var tos --models ALL

  # 3) Regrid 2D atmosphere variables (bilinear onto 1-deg grid):
  cmip6regrid --cmip6-root ./CMIP6 --var pr --models ALL

  # 4) Regrid 3D atmospheric pressure-level variables (custom plevs in hPa or Pa):
  cmip6regrid --var ta --exp historical --in-file raw_ta.nc --out-file ta_processed.nc
  cmip6regrid --var ta --in-file raw_ta.nc --out-file ta_4lev.nc --plevs 1000,850,500,200

  # 5) Regrid 3D ocean variables (with automatic cm->m depth unit fix):
  cmip6regrid --cmip6-root ./CMIP6 --var thetao --models CESM2 CESM2-WACCM --overwrite
================================================================================
"""

import argparse
import glob
import os
import time
import warnings

import netCDF4 as nc
import numpy as np
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")

# ===================== Default Paths & Grids =====================
CMIP6_ROOT = "./CMIP6"
DEFAULT_OUT_BASE = "./CMIP6_regrid"
AUX_SUBDIRS = {
    "download", "raw", "combine", "bak", "annual_mean",
    "tmp", "processed", "ensemble_mean", "readme",
}

# Standard 40 ocean depth levels (5..5334.2 m)
STD_LEV_M = np.array([
    5.0, 15.0, 25.0, 35.0, 45.0, 55.0, 65.0, 75.0, 85.0, 95.0,
    105.0, 115.0, 125.0, 135.0, 145.0, 155.0, 165.0, 175.0, 185.0, 195.0, 205.0,
    216.602981567383, 239.367645263672, 276.185638427734, 335.994750976562,
    420.774536132812, 538.281799316406, 689.075256347656, 879.286376953125,
    1107.68371582031, 1378.48767089844, 1688.482421875, 2039.87927246094,
    2427.47778320312, 2851.57861328125, 3305.19067382812, 3786.98950195312,
    4288.5634765625, 4807.40673828125, 5334.19580078125,
], dtype=np.float64)

# Standard CMIP6 plev19 pressure levels (descending, in Pa)
STD_PLEV_PA = np.array([
    100000.0, 92500.0, 85000.0, 70000.0, 60000.0, 50000.0, 40000.0,
    30000.0, 25000.0, 20000.0, 15000.0, 10000.0, 7000.0, 5000.0,
    3000.0, 2000.0, 1000.0, 500.0, 100.0,
], dtype=np.float64)

ATM_2D_VARS = {
    "tas", "tasmin", "tasmax", "ts", "pr", "prc", "prsn", "psl", "ps",
    "evspsbl", "hfls", "hfss", "rlds", "rlus", "rlut", "rsds", "rsus",
    "rsdt", "rsut", "uas", "vas", "sfcWind", "clt", "hurs", "huss", "mrro",
}
OCEAN_2D_VARS = {
    "tos", "sos", "zos", "mlotst", "mlotstmax", "siconc", "sithick", "sivol",
    "siu", "siv", "hfds", "wfo", "friver", "fsitherm", "tauuo", "tauvo",
    "mld010", "mld030", "o2os", "chlos", "fgco2",
}

PREFERRED_MEMBER = {
    "ACCESS-CM2": "r2i1p1f1",
    "GISS-E2-1-G": "r1i1p3f1",
    "CESM2": "r4i1p1f1",
    "CESM2-WACCM": "r1i1p1f1",
    "CNRM-CM6-1": "r1i1p1f2",
    "EC-Earth3": "r1i1p1f1",
    "HadGEM3-GC31-LL": "r1i1p1f3",
    "MCM-UA-1-0": "r1i1p1f2",
    "UKESM1-0-LL": "r1i1p1f2",
}


# ===================== Grid & Geometry Helpers =====================
def make_target_grid(res=1.0):
    """Build regular global grid; res=1.0 reproduces r360x180 (lon=0..359, lat=-89.5..89.5)."""
    lon_1d = np.arange(0.0, 360.0 - 1e-9, res, dtype=np.float64)
    lat_1d = np.arange(-90.0 + res / 2.0, 90.0, res, dtype=np.float64)
    glon_2d, glat_2d = np.meshgrid(lon_1d, lat_1d)
    target_xyz = unit_sphere_xyz(glat_2d, glon_2d)
    return lon_1d, lat_1d, glon_2d, glat_2d, target_xyz


def unit_sphere_xyz(lat_deg, lon_deg):
    y = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    x = np.deg2rad(np.asarray(lon_deg, dtype=np.float64) % 360.0)
    return np.column_stack((
        np.ravel(np.cos(y) * np.cos(x)),
        np.ravel(np.cos(y) * np.sin(x)),
        np.ravel(np.sin(y)),
    ))


def _find_lat_lon_keys(ds, vobj):
    coord_hint = str(getattr(vobj, "coordinates", "")).split()
    lat_cands = [c for c in coord_hint if "lat" in c.lower()] + [
        "latitude", "lat", "nav_lat", "TLAT", "ULAT", "geolat", "yt_ocean", "y_T", "y"
    ]
    lon_cands = [c for c in coord_hint if "lon" in c.lower()] + [
        "longitude", "lon", "nav_lon", "TLONG", "ULONG", "geolon", "xt_ocean", "x_T", "x"
    ]
    lat_k = next((k for k in lat_cands if k in ds.variables), None)
    lon_k = next((k for k in lon_cands if k in ds.variables), None)
    if lat_k is None or lon_k is None:
        raise KeyError(f"Could not find lat/lon coords in {list(ds.variables.keys())}")
    return lat_k, lon_k


def inspect_var_layout(ds, var_name):
    """
    Parse variable dimensions into (has_time, vert_dim, squeeze_dims, spatial_dims, spatial_shape)
    and determine grid geometry (regular_1d / regular_1d_T / curvilinear_2d / unstructured).
    """
    vobj = ds.variables[var_name]
    dims = list(vobj.dimensions)
    shape = list(vobj.shape)
    lat_k, lon_k = _find_lat_lon_keys(ds, vobj)
    lat_var = ds.variables[lat_k]
    lon_var = ds.variables[lon_k]

    has_time = len(dims) >= 1 and ("time" in dims[0].lower() or dims[0] == "t")
    rem_dims = dims[1:] if has_time else dims[:]
    rem_shape = shape[1:] if has_time else shape[:]

    # Decide how many trailing dimensions belong to horizontal space
    n_spatial = None
    geom = None
    if lat_var.ndim == 2 and lon_var.ndim == 2 and len(rem_shape) >= 2:
        s2 = tuple(rem_shape[-2:])
        if tuple(lat_var.shape) == s2 or tuple(lat_var.shape[::-1]) == s2:
            n_spatial, geom = 2, "curvilinear_2d"
    elif lat_var.ndim == 1 and lon_var.ndim == 1:
        nlat, nlon = len(lat_var), len(lon_var)
        if len(rem_shape) >= 2 and tuple(rem_shape[-2:]) == (nlat, nlon):
            n_spatial, geom = 2, "regular_1d"
        elif len(rem_shape) >= 2 and tuple(rem_shape[-2:]) == (nlon, nlat):
            n_spatial, geom = 2, "regular_1d_T"
        elif len(rem_shape) >= 1 and nlat == nlon and rem_shape[-1] == nlat:
            n_spatial, geom = 1, "unstructured"

    if n_spatial is None:
        raise ValueError(
            f"Cannot match spatial grid for {var_name}: dims={dims} shape={shape}, "
            f"{lat_k}={lat_var.shape}, {lon_k}={lon_var.shape}"
        )

    spatial_dims = rem_dims[-n_spatial:]
    spatial_shape = tuple(rem_shape[-n_spatial:])
    mid_dims = rem_dims[:-n_spatial]
    mid_shape = rem_shape[:-n_spatial]

    squeeze_dims = [d for d, s in zip(mid_dims, mid_shape) if s == 1]
    vert_candidates = [(d, s) for d, s in zip(mid_dims, mid_shape) if s > 1]
    if len(vert_candidates) > 1:
        raise ValueError(f"Expected at most 1 non-trivial vertical dim, got {vert_candidates}")
    vert_dim = vert_candidates[0][0] if vert_candidates else None

    return {
        "has_time": has_time,
        "nt": shape[0] if has_time else 1,
        "vert_dim": vert_dim,
        "squeeze_dims": squeeze_dims,
        "spatial_dims": spatial_dims,
        "spatial_shape": spatial_shape,
        "lat_k": lat_k,
        "lon_k": lon_k,
        "geom": geom,
    }


def detect_mode(ds, var_name, layout, requested_mode="auto"):
    """Detect or validate one of: ocean3d, ocean2d, atm3d, atm2d."""
    if requested_mode != "auto":
        if requested_mode.endswith("2d") and layout["vert_dim"] is not None:
            raise ValueError(f"Mode {requested_mode} incompatible with vertical dim {layout['vert_dim']!r}")
        if requested_mode.endswith("3d") and layout["vert_dim"] is None:
            raise ValueError(f"Mode {requested_mode} requires a vertical dim, none found in {var_name!r}")
        return requested_mode

    vlow = var_name.lower()
    table_id = str(getattr(ds, "table_id", "")).strip()
    realm = str(getattr(ds, "realm", "")).lower()

    if layout["vert_dim"] is not None:
        zdim = layout["vert_dim"]
        zvar = ds.variables[zdim] if zdim in ds.variables else None
        if zvar is None:
            for k in ("plev", "plev19", "plev8", "pressure", "p", "lev", "olevel", "depth", "z", "deptht", "z_t", "st_ocean"):
                if k in ds.variables and ds.variables[k].ndim == 1 and len(ds.variables[k]) == ds.dimensions[zdim].size:
                    zvar = ds.variables[k]
                    break
        zname = (zvar.name if zvar is not None else zdim).lower()
        units = str(getattr(zvar, "units", "")).strip().lower() if zvar is not None else ""
        std_name = str(getattr(zvar, "standard_name", "")).strip().lower() if zvar is not None else ""

        if (
            "plev" in zname or "press" in zname or "air_pressure" in std_name
            or units in ("pa", "hpa", "mb", "mbar", "pascal", "hectopascal")
            or ("atmos" in realm and "ocean" not in realm)
            or table_id.startswith("A")
        ):
            return "atm3d"
        return "ocean3d"

    if (
        vlow in ATM_2D_VARS
        or table_id.startswith("A")
        or ("atmos" in realm and "ocean" not in realm and "seaice" not in realm)
    ):
        return "atm2d"
    return "ocean2d"


# ===================== Vertical Coordinate Extractors =====================
def _find_vert_var(ds, vert_dim, extra_cands):
    cands = []
    if vert_dim and vert_dim in ds.variables:
        cands.append(vert_dim)
    for k in extra_cands:
        if k in ds.variables and k not in cands:
            cands.append(k)
    target_len = len(ds.dimensions[vert_dim]) if vert_dim else None
    for k in cands:
        v = ds.variables[k]
        if v.ndim == 1 and (target_len is None or len(v) == target_len) and len(v) > 1:
            return k, v
    return None, None


def extract_depth_meters(ds, layout):
    """Explicit cm vs m depth-unit check; returns ascending z_m, order, units, conv_note."""
    k, zvar = _find_vert_var(
        ds, layout["vert_dim"],
        ("lev", "olevel", "depth", "z", "deptht", "z_t", "st_ocean", "lev_2"),
    )
    if zvar is None:
        raise KeyError(f"No valid 1D ocean depth coordinate found (vert_dim={layout['vert_dim']!r})")

    z_raw = np.abs(np.asarray(zvar[:], dtype=np.float64))
    units = str(getattr(zvar, "units", "")).strip()
    ulow = units.lower()

    if ("cm" in ulow) or ("centim" in ulow):
        z_m, conv = z_raw * 0.01, "cm->m(units)"
    elif ulow in ("m", "meter", "meters", "metre", "metres"):
        z_m, conv = z_raw.copy(), "m(units)"
    elif np.nanmax(z_raw) > 12000.0:
        z_m, conv = z_raw * 0.01, "cm->m(range)"
    else:
        z_m, conv = z_raw.copy(), "m(assumed)"

    order = np.argsort(z_m)
    z_sorted = z_m[order]
    if not (len(z_sorted) >= 5 and z_sorted[0] < 100.0 and z_sorted[-1] > 1000.0 and np.all(np.diff(z_sorted) > 0)):
        raise ValueError(
            f"Suspicious ocean depth axis {k!r}: units={units!r}, conv={conv}, "
            f"range=[{z_sorted.min():.2f}, {z_sorted.max():.2f}] m"
        )
    return z_sorted, order, (units or "none"), conv


def extract_pressure_pa(ds, layout):
    """
    Explicit Pa vs hPa/mb pressure-unit check; returns ASCENDING p_pa, order_asc, units, conv_note.
    """
    k, pvar = _find_vert_var(
        ds, layout["vert_dim"],
        ("plev", "plev19", "plev8", "pressure", "p", "lev"),
    )
    if pvar is None:
        raise KeyError(f"No valid 1D pressure coordinate found (vert_dim={layout['vert_dim']!r})")

    p_raw = np.asarray(pvar[:], dtype=np.float64)
    units = str(getattr(pvar, "units", "")).strip()
    ulow = units.lower()

    if ulow in ("hpa", "mb", "mbar", "hectopascal", "millibar") or "hpa" in ulow:
        p_pa, conv = p_raw * 100.0, "hPa->Pa(units)"
    elif ulow in ("pa", "pascal", "pascals"):
        p_pa, conv = p_raw.copy(), "Pa(units)"
    elif np.nanmax(p_raw) <= 2000.0:
        p_pa, conv = p_raw * 100.0, "hPa->Pa(range)"
    else:
        p_pa, conv = p_raw.copy(), "Pa(assumed)"

    order_asc = np.argsort(p_pa)
    p_asc = p_pa[order_asc]
    if not (p_asc.min() >= 0.1 and 40000.0 <= p_asc.max() <= 120000.0 and np.all(np.diff(p_asc) > 0)):
        raise ValueError(
            f"Suspicious pressure axis {k!r}: units={units!r}, conv={conv}, "
            f"range=[{p_asc.min():.2f}, {p_asc.max():.2f}] Pa"
        )
    return p_asc, order_asc, (units or "none"), conv


def parse_target_plevs(plevs_arg, src_p_asc, keep_plev=False):
    """Determine target pressure array (in Pa, descending by default)."""
    if keep_plev:
        return src_p_asc[::-1].copy()  # descending standard atmospheric convention (100000 -> top)
    if not plevs_arg:
        return STD_PLEV_PA.copy()
    vals = []
    for tok in plevs_arg:
        for piece in tok.split(","):
            piece = piece.strip()
            if piece:
                vals.append(float(piece))
    arr = np.asarray(vals, dtype=np.float64)
    if np.nanmax(arr) <= 2000.0:
        arr = arr * 100.0  # hPa -> Pa convenience conversion
    return arr


# ===================== Horizontal Regridders =====================
def build_nn_index(ds, layout, target_xyz, max_deg=4.0):
    """Build spherical cKDTree nearest-neighbor map onto target grid."""
    lat = np.asarray(ds.variables[layout["lat_k"]][:], dtype=np.float64)
    lon = np.asarray(ds.variables[layout["lon_k"]][:], dtype=np.float64)
    geom = layout["geom"]

    if geom == "unstructured":
        lat_f, lon_f = lat.ravel(), (lon % 360.0).ravel()
    elif geom == "regular_1d":
        LON, LAT = np.meshgrid(lon % 360.0, lat)
        lat_f, lon_f = LAT.ravel(), LON.ravel()
    elif geom == "regular_1d_T":
        LAT, LON = np.meshgrid(lat, lon % 360.0)
        lat_f, lon_f = LAT.ravel(), LON.ravel()
    elif geom == "curvilinear_2d":
        ldims = list(ds.variables[layout["lat_k"]].dimensions)
        sdims = layout["spatial_dims"]
        if ldims == [sdims[1], sdims[0]]:
            lat, lon = lat.T, lon.T
        lat_f, lon_f = lat.ravel(), (lon % 360.0).ravel()
    else:
        raise ValueError(f"Unsupported geom {geom}")

    ok = np.isfinite(lat_f) & np.isfinite(lon_f) & (np.abs(lat_f) <= 90.001) & (np.abs(lon_f) < 1e6)
    ok_idx = np.flatnonzero(ok)
    src_xyz = unit_sphere_xyz(lat_f[ok_idx], lon_f[ok_idx])
    tree = cKDTree(src_xyz)
    dists, nn_pos = tree.query(target_xyz, k=1, workers=-1)
    max_chord = 2.0 * np.sin(np.deg2rad(max_deg) / 2.0)
    return {
        "type": "nn",
        "n_spatial": 1 if geom == "unstructured" else 2,
        "src_idx": ok_idx[nn_pos],
        "valid_xy": dists <= max_chord,
    }


def build_bilinear_weights(ds, layout, dst_lat_1d, dst_lon_1d, max_deg=4.0):
    """
    Build periodic-longitude bilinear weights for 1D regular grids.
    Handles descending latitudes, [-180, 180] longitudes, and 0/360 seam cleanly.
    """
    lat = np.asarray(ds.variables[layout["lat_k"]][:], dtype=np.float64)
    lon = np.asarray(ds.variables[layout["lon_k"]][:], dtype=np.float64)
    need_transpose = (layout["geom"] == "regular_1d_T")

    lat_order = np.argsort(lat)
    lat_s = lat[lat_order]
    # Keep strictly ascending unique latitudes
    lat_keep = np.r_[True, np.diff(lat_s) > 1e-6]
    lat_s = lat_s[lat_keep]
    lat_order = lat_order[lat_keep]

    lon_mod = np.mod(lon, 360.0)
    lon_order = np.argsort(lon_mod)
    lon_s = lon_mod[lon_order]
    lon_keep = np.r_[True, np.diff(lon_s) > 1e-6]
    lon_s = lon_s[lon_keep]
    lon_order = lon_order[lon_keep]

    # Periodic longitude wrap on both ends
    lon_ext = np.r_[lon_s[-1] - 360.0, lon_s, lon_s[0] + 360.0]
    lon_ext_map = np.r_[lon_order[-1], lon_order, lon_order[0]]

    ix1 = np.searchsorted(lon_ext, dst_lon_1d, side="right")
    ix1 = np.clip(ix1, 1, len(lon_ext) - 1)
    ix0 = ix1 - 1
    tx = (dst_lon_1d - lon_ext[ix0]) / (lon_ext[ix1] - lon_ext[ix0])
    rx0 = lon_ext_map[ix0]
    rx1 = lon_ext_map[ix1]

    # Clamp polar caps gently within max_deg of outermost latitude band
    dst_lat_c = np.clip(dst_lat_1d, lat_s[0], lat_s[-1])
    lat_valid = (dst_lat_1d >= lat_s[0] - max_deg) & (dst_lat_1d <= lat_s[-1] + max_deg)
    iy1 = np.searchsorted(lat_s, dst_lat_c, side="right")
    iy1 = np.clip(iy1, 1, len(lat_s) - 1)
    iy0 = iy1 - 1
    ty = (dst_lat_c - lat_s[iy0]) / (lat_s[iy1] - lat_s[iy0])
    ry0 = lat_order[iy0]
    ry1 = lat_order[iy1]

    return {
        "type": "bilinear",
        "need_transpose": need_transpose,
        "ry0": ry0[:, None], "ry1": ry1[:, None],
        "rx0": rx0[None, :], "rx1": rx1[None, :],
        "w00": ((1.0 - ty)[:, None] * (1.0 - tx)[None, :]).astype(np.float32),
        "w01": ((1.0 - ty)[:, None] * tx[None, :]).astype(np.float32),
        "w10": (ty[:, None] * (1.0 - tx)[None, :]).astype(np.float32),
        "w11": (ty[:, None] * tx[None, :]).astype(np.float32),
        "lat_valid": lat_valid,
    }


def apply_horizontal_regrid(arr, hmap, nlat, nlon):
    """Apply horizontal NN or bilinear regridding on trailing spatial dims -> (..., nlat, nlon)."""
    if hmap["type"] == "nn":
        ns = hmap["n_spatial"]
        lead_shape = arr.shape[:-ns]
        flat = arr.reshape(*lead_shape, -1)
        out = flat[..., hmap["src_idx"]]
        if not np.all(hmap["valid_xy"]):
            out[..., ~hmap["valid_xy"]] = np.nan
        return out.reshape(*lead_shape, nlat, nlon)

    # Bilinear on regular 1D lat/lon
    if hmap["need_transpose"]:
        arr = np.swapaxes(arr, -1, -2)
    ry0, ry1, rx0, rx1 = hmap["ry0"], hmap["ry1"], hmap["rx0"], hmap["rx1"]
    pairs = (
        (arr[..., ry0, rx0], hmap["w00"]),
        (arr[..., ry0, rx1], hmap["w01"]),
        (arr[..., ry1, rx0], hmap["w10"]),
        (arr[..., ry1, rx1], hmap["w11"]),
    )
    num = np.zeros(arr.shape[:-2] + (nlat, nlon), dtype=np.float32)
    den = np.zeros(arr.shape[:-2] + (nlat, nlon), dtype=np.float32)
    for corner, w in pairs:
        fin = np.isfinite(corner)
        num += np.where(fin, corner * w, np.float32(0.0))
        den += np.where(fin, w, np.float32(0.0))

    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(den >= 0.5, num / den, np.nan).astype(np.float32)
    if not np.all(hmap["lat_valid"]):
        out[..., ~hmap["lat_valid"], :] = np.nan
    return out


# ===================== Vertical Interpolators =====================
def intlevelx_depth_batch(vals, z_src_asc, z_dst):
    """Exact vectorized CDO -intlevelx along axis 1: (nt, nz_src, nlat, nlon) -> (nt, nz_dst, nlat, nlon)."""
    nt, nz_src, nlat, nlon = vals.shape
    out = np.full((nt, len(z_dst), nlat, nlon), np.nan, dtype=np.float32)
    idx_hi = np.searchsorted(z_src_asc, z_dst, side="left")

    for k, zd in enumerate(z_dst):
        ih = int(idx_hi[k])
        if ih == 0:
            out[:, k] = vals[:, 0]
        elif ih >= nz_src:
            out[:, k] = vals[:, -1]
        else:
            il = ih - 1
            w = np.float32((zd - z_src_asc[il]) / (z_src_asc[ih] - z_src_asc[il]))
            vl, vh = vals[:, il], vals[:, ih]
            both = np.isfinite(vl) & np.isfinite(vh)
            out[:, k] = np.where(both, (np.float32(1.0) - w) * vl + w * vh, np.nan)
    return out


def interp_plev_batch(vals, p_src_asc, p_dst, logp=True):
    """
    Interpolate (nt, np_src, nlat, nlon) from ascending pressure p_src_asc to p_dst (Pa).
    Exact level matches copy directly (protecting masked surface layers);
    out-of-range targets remain NaN (no extrapolation); interior levels use ln(p) or linear.
    """
    nt, np_src, nlat, nlon = vals.shape
    out = np.full((nt, len(p_dst), nlat, nlon), np.nan, dtype=np.float32)
    p_min, p_max = float(p_src_asc[0]), float(p_src_asc[-1])
    idx_hi = np.searchsorted(p_src_asc, p_dst, side="left")

    for k, pd in enumerate(p_dst):
        if (pd < p_min - 1e-3 * p_min) or (pd > p_max + 1e-3 * p_max):
            continue  # strict no extrapolation outside model pressure bounds

        k_ex = int(np.argmin(np.abs(p_src_asc - pd)))
        if abs(p_src_asc[k_ex] - pd) <= 1e-3 * pd:
            out[:, k] = vals[:, k_ex]
            continue

        ih = int(np.clip(idx_hi[k], 1, np_src - 1))
        il = ih - 1
        pl, ph = float(p_src_asc[il]), float(p_src_asc[ih])
        if logp:
            w = np.float32((np.log(pd) - np.log(pl)) / (np.log(ph) - np.log(pl)))
        else:
            w = np.float32((pd - pl) / (ph - pl))
        vl, vh = vals[:, il], vals[:, ih]
        both = np.isfinite(vl) & np.isfinite(vh)
        out[:, k] = np.where(both, (np.float32(1.0) - w) * vl + w * vh, np.nan)
    return out


# ===================== Integrity & Clamping Guards =====================
def check_ocean3d_clamping(arr3d, z_m, label):
    a = np.asarray(arr3d, dtype=np.float64)
    a[np.abs(a) > 1e10] = np.nan
    k250 = int(np.argmin(np.abs(z_m - 250.0)))
    if k250 <= 1:
        k250 = min(len(z_m) - 1, 10)
    ok0 = np.isfinite(a[0])
    ok_both = ok0 & np.isfinite(a[k250])
    if not np.any(ok_both):
        raise ValueError(f"[{label}] No overlapping finite cells between L0 and L{z_m[k250]:.0f}m!")
    max_diff = float(np.nanmax(np.abs(a[0][ok_both] - a[k250][ok_both])))
    if max_diff < 1e-4:
        raise ValueError(
            f"[{label}] VERTICAL CLAMPING DETECTED! max|L0 - L{z_m[k250]:.0f}m|={max_diff:.2e} "
            f"(likely cm-vs-m depth unit bug)"
        )
    return {
        "kind": "ocean3d",
        "valid_pct": float(ok0.mean() * 100.0),
        "val_lo": float(np.nanmean(a[0][ok0])),
        "val_hi": float(np.nanmean(a[k250][ok_both])),
        "max_vdiff": max_diff,
    }


def check_atm3d_clamping(arr3d, p_pa, label):
    a = np.asarray(arr3d, dtype=np.float64)
    a[np.abs(a) > 1e10] = np.nan
    valid_fracs = np.mean(np.isfinite(a), axis=(1, 2))
    good_k = np.flatnonzero(valid_fracs > 0.05)
    if len(good_k) < 2:
        raise ValueError(f"[{label}] Fewer than 2 pressure levels have >=5% valid cells!")

    k_low = int(good_k[np.argmin(np.abs(p_pa[good_k] - 85000.0))])
    k_high = int(good_k[np.argmin(np.abs(p_pa[good_k] - 20000.0))])
    if k_low == k_high:
        k_low = int(good_k[np.argmax(p_pa[good_k])])
        k_high = int(good_k[np.argmin(p_pa[good_k])])

    ok_low = np.isfinite(a[k_low])
    ok_both = ok_low & np.isfinite(a[k_high])
    if not np.any(ok_both):
        raise ValueError(f"[{label}] No overlapping cells between p={p_pa[k_low]:.0f} and {p_pa[k_high]:.0f} Pa!")
    max_diff = float(np.nanmax(np.abs(a[k_low][ok_both] - a[k_high][ok_both])))
    if max_diff < 1e-4:
        raise ValueError(
            f"[{label}] ATMOSPHERIC VERTICAL CLAMPING! max|P{p_pa[k_low]:.0f}-P{p_pa[k_high]:.0f}|={max_diff:.2e}"
        )
    return {
        "kind": "atm3d",
        "valid_pct": float(np.max(valid_fracs) * 100.0),
        "p_low_hpa": float(p_pa[k_low] / 100.0),
        "p_high_hpa": float(p_pa[k_high] / 100.0),
        "val_lo": float(np.nanmean(a[k_low][ok_both])),
        "val_hi": float(np.nanmean(a[k_high][ok_both])),
        "max_vdiff": max_diff,
    }


def check_2d_integrity(arr2d, label):
    a = np.asarray(arr2d, dtype=np.float64)
    a[np.abs(a) > 1e10] = np.nan
    ok = np.isfinite(a)
    vpct = float(ok.mean() * 100.0)
    if vpct < 0.5:
        raise ValueError(f"[{label}] 2D valid grid fraction too low: {vpct:.2f}%")
    vals = a[ok]
    vmin, vmax = float(np.min(vals)), float(np.max(vals))
    if vmax - vmin <= 0.0:
        raise ValueError(f"[{label}] 2D field is completely constant ({vmin})")
    return {
        "kind": "2d",
        "valid_pct": vpct,
        "mean": float(np.mean(vals)),
        "min": vmin,
        "max": vmax,
    }


def verify_existing_output(out_path, var_name):
    """Verify existing *_processed.nc using auto-detected ocean3d / atm3d / 2d checks."""
    tag = os.path.basename(out_path).replace("_processed.nc", "")
    with nc.Dataset(out_path, "r") as ds:
        if var_name not in ds.variables:
            raise KeyError(f"missing var {var_name!r}")
        v = ds.variables[var_name]
        shp = v.shape
        if v.ndim == 2:
            d0 = check_2d_integrity(v[:], tag)
            return shp, d0
        if v.ndim == 3:
            d0 = check_2d_integrity(v[0], tag)
            _ = check_2d_integrity(v[-1], tag + ":end")
            return shp, d0
        if v.ndim == 4:
            if "plev" in ds.variables or any(
                "pa" in str(getattr(ds.variables[k], "units", "")).lower()
                for k in ds.variables if ds.variables[k].ndim == 1
            ):
                pk = next(
                    (k for k in ("plev", "plev19", "pressure", "lev") if k in ds.variables and ds.variables[k].ndim == 1),
                    None,
                )
                p_pa = np.asarray(ds.variables[pk][:], dtype=np.float64)
                if np.nanmax(p_pa) <= 2000.0:
                    p_pa = p_pa * 100.0
                d0 = check_atm3d_clamping(v[0], p_pa, tag)
                _ = check_atm3d_clamping(v[-1], p_pa, tag + ":end")
                return shp, d0
            zk = next(k for k in ("lev", "depth", "olevel") if k in ds.variables)
            z_m = np.asarray(ds.variables[zk][:], dtype=np.float64)
            d0 = check_ocean3d_clamping(v[0], z_m, tag)
            _ = check_ocean3d_clamping(v[-1], z_m, tag + ":end")
            return shp, d0
        raise ValueError(f"Unsupported output ndim={v.ndim}")


# ===================== Core Regrid Execution =====================
def regrid_one_file(
    in_path, out_path, var_name, mode="auto", method="auto", vinterp="logp",
    res=1.0, target_plevs=None, keep_plev=False, batch_months=None,
    complevel=1, overwrite=False, dry_run=False,
):
    model_tag = os.path.basename(out_path).replace("_processed.nc", "")
    if (not overwrite) and os.path.exists(out_path) and os.path.getsize(out_path) > 100_000:
        try:
            _, diag = verify_existing_output(out_path, var_name)
            extra = f"mean={diag['mean']:.3g}" if diag["kind"] == "2d" else f"max_vdiff={diag['max_vdiff']:.2f}"
            print(f"  [SKIP OK] {model_tag:18s} | {diag['kind']:7s} | valid={diag['valid_pct']:5.1f}% | {extra}", flush=True)
            return "SKIP"
        except Exception as exc:
            print(f"  [RE-RUN BAD] {model_tag}: {exc}", flush=True)

    dst_lon, dst_lat, _, _, target_xyz = make_target_grid(res=res)
    nlat, nlon = len(dst_lat), len(dst_lon)

    with nc.Dataset(in_path, "r") as src:
        if var_name not in src.variables:
            raise KeyError(f"{var_name!r} not in {in_path} (vars={list(src.variables.keys())})")

        vobj = src.variables[var_name]
        layout = inspect_var_layout(src, var_name)
        eff_mode = detect_mode(src, var_name, layout, requested_mode=mode)

        # Horizontal method choice
        if method == "auto":
            if eff_mode in ("atm2d", "atm3d") and layout["geom"] in ("regular_1d", "regular_1d_T"):
                eff_method = "bilinear"
            else:
                eff_method = "nn"
        else:
            if method == "bilinear" and layout["geom"] not in ("regular_1d", "regular_1d_T"):
                print(f"    [WARN] {model_tag}: bilinear requires 1D regular grid, falling back to nn for {layout['geom']}", flush=True)
                eff_method = "nn"
            else:
                eff_method = method

        # Vertical coordinate setup for 3D modes
        z_order, z_asc, z_dst, z_note = None, None, None, "none(2D)"
        if eff_mode == "ocean3d":
            z_asc, z_order, zu, zc = extract_depth_meters(src, layout)
            z_dst = STD_LEV_M
            z_note = f"nz={len(z_asc)}->{len(z_dst)} ({zu}->{zc}, {z_asc[0]:.1f}..{z_asc[-1]:.0f}m)"
        elif eff_mode == "atm3d":
            z_asc, z_order, pu, pc = extract_pressure_pa(src, layout)
            z_dst = parse_target_plevs(target_plevs, z_asc, keep_plev=keep_plev)
            z_note = f"np={len(z_asc)}->{len(z_dst)} ({pu}->{pc}, {z_dst[0]/100:.0f}..{z_dst[-1]/100:.0f}hPa, {vinterp})"

        nt = layout["nt"]
        bsize = batch_months if batch_months is not None else (120 if eff_mode.endswith("2d") else 24)

        if dry_run:
            print(
                f"  [DRY-RUN] {model_tag:18s} | mode={eff_mode:7s} | method={eff_method:8s} | "
                f"geom={layout['geom']:14s} | {z_note} | nt={nt} | res={res:g}deg",
                flush=True,
            )
            return "DRY_RUN"

        print(
            f"  [REGRID] {model_tag:18s} | mode={eff_mode} | method={eff_method} | "
            f"geom={layout['geom']} | {z_note} | nt={nt}",
            flush=True,
        )
        t0 = time.time()

        if eff_method == "bilinear":
            hmap = build_bilinear_weights(src, layout, dst_lat, dst_lon, max_deg=4.0)
        else:
            hmap = build_nn_index(src, layout, target_xyz, max_deg=4.0)

        os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
        part_path = out_path + ".part"
        if os.path.exists(part_path):
            os.remove(part_path)

        fv = np.float32(1e20)
        with nc.Dataset(part_path, "w", format="NETCDF4") as dst:
            for ak in src.ncattrs():
                try:
                    dst.setncattr(ak, getattr(src, ak))
                except Exception:
                    pass
            dst.setncattr("regrid_script", "cmip6_universal_regrid.py")
            dst.setncattr("regrid_mode", eff_mode)
            dst.setncattr("regrid_method", eff_method)
            dst.setncattr("regrid_source_file", os.path.basename(in_path))
            dst.setncattr("vertical_coord_audit", z_note)

            if layout["has_time"]:
                dst.createDimension("time", None)
                if "time" in src.variables:
                    t_src = src.variables["time"]
                    t_dst = dst.createVariable("time", t_src.dtype, ("time",))
                    for ak in t_src.ncattrs():
                        if ak not in ("_FillValue", "missing_value"):
                            try:
                                t_dst.setncattr(ak, getattr(t_src, ak))
                            except Exception:
                                pass
                    t_dst[:] = t_src[:]
                if "time_bnds" in src.variables:
                    tb_src = src.variables["time_bnds"]
                    bname = tb_src.dimensions[-1]
                    dst.createDimension(bname, tb_src.shape[-1])
                    tb_dst = dst.createVariable("time_bnds", tb_src.dtype, ("time", bname))
                    tb_dst[:] = tb_src[:]

            out_dims = ["time"] if layout["has_time"] else []
            if eff_mode == "ocean3d":
                dst.createDimension("lev", len(z_dst))
                v_z = dst.createVariable("lev", "f8", ("lev",))
                v_z.setncattr("units", "m")
                v_z.setncattr("positive", "down")
                v_z.setncattr("axis", "Z")
                v_z.setncattr("standard_name", "depth")
                v_z.setncattr("long_name", "ocean depth coordinate")
                v_z[:] = z_dst
                out_dims.append("lev")
            elif eff_mode == "atm3d":
                dst.createDimension("plev", len(z_dst))
                v_z = dst.createVariable("plev", "f8", ("plev",))
                v_z.setncattr("units", "Pa")
                v_z.setncattr("positive", "down")
                v_z.setncattr("axis", "Z")
                v_z.setncattr("standard_name", "air_pressure")
                v_z.setncattr("long_name", "pressure")
                v_z[:] = z_dst
                out_dims.append("plev")

            dst.createDimension("lat", nlat)
            v_lat = dst.createVariable("lat", "f8", ("lat",))
            v_lat.setncattr("units", "degrees_north")
            v_lat.setncattr("axis", "Y")
            v_lat.setncattr("standard_name", "latitude")
            v_lat[:] = dst_lat

            dst.createDimension("lon", nlon)
            v_lon = dst.createVariable("lon", "f8", ("lon",))
            v_lon.setncattr("units", "degrees_east")
            v_lon.setncattr("axis", "X")
            v_lon.setncattr("standard_name", "longitude")
            v_lon[:] = dst_lon
            out_dims.extend(["lat", "lon"])

            # Dynamic chunks respecting actual dimension sizes
            chunks = []
            for d in out_dims:
                if d == "time":
                    chunks.append(min(24 if eff_mode.endswith("2d") else 12, nt))
                elif d in ("lev", "plev"):
                    chunks.append(len(z_dst))
                elif d == "lat":
                    chunks.append(min(90, nlat))
                else:
                    chunks.append(min(180, nlon))

            v_out = dst.createVariable(
                var_name, "f4", tuple(out_dims),
                zlib=(complevel > 0), complevel=complevel,
                chunksizes=tuple(chunks), fill_value=fv,
            )
            for ak in vobj.ncattrs():
                if ak not in ("_FillValue", "missing_value", "coordinates", "cell_measures", "grid_mapping"):
                    try:
                        v_out.setncattr(ak, getattr(vobj, ak))
                    except Exception:
                        pass
            v_out.setncattr("missing_value", fv)

            squeeze_idx = [
                i for i, d in enumerate(vobj.dimensions) if d in layout["squeeze_dims"]
            ]
            z_is_sorted = (z_order is not None) and np.array_equal(z_order, np.arange(len(z_order)))

            for i0 in range(0, nt, bsize):
                i1 = min(nt, i0 + bsize)
                raw = vobj[i0:i1] if layout["has_time"] else vobj[:]
                if np.ma.isMaskedArray(raw):
                    arr = np.asarray(raw.filled(np.nan), dtype=np.float32)
                else:
                    arr = np.asarray(raw, dtype=np.float32)
                arr[np.abs(arr) > 1e10] = np.nan

                # Squeeze singleton dimensions like height=1 if present
                for ax in sorted(squeeze_idx, reverse=True):
                    ax_eff = ax if layout["has_time"] else ax
                    arr = np.squeeze(arr, axis=ax_eff)

                if not layout["has_time"]:
                    arr = arr[None, ...]

                if eff_mode.endswith("3d") and not z_is_sorted:
                    arr = arr[:, z_order, ...]

                # Horizontal regrid
                horiz = apply_horizontal_regrid(arr, hmap, nlat, nlon)

                # Vertical regrid if 3D
                if eff_mode == "ocean3d":
                    out_blk = intlevelx_depth_batch(horiz, z_asc, z_dst)
                elif eff_mode == "atm3d":
                    out_blk = interp_plev_batch(horiz, z_asc, z_dst, logp=(vinterp == "logp"))
                else:
                    out_blk = horiz

                if i0 == 0:
                    if eff_mode == "ocean3d":
                        diag0 = check_ocean3d_clamping(out_blk[0], z_dst, model_tag)
                    elif eff_mode == "atm3d":
                        diag0 = check_atm3d_clamping(out_blk[0], z_dst, model_tag)
                    else:
                        diag0 = check_2d_integrity(out_blk[0], model_tag)

                nan_m = ~np.isfinite(out_blk)
                if np.any(nan_m):
                    out_blk = np.where(nan_m, fv, out_blk)

                if layout["has_time"]:
                    v_out[i0:i1] = out_blk
                else:
                    v_out[:] = out_blk[0]

                if layout["has_time"] and ((i0 == 0) or (i1 == nt) or ((i0 // bsize) % 8 == 0)):
                    el = max(0.1, time.time() - t0)
                    print(f"    progress {i1:4d}/{nt} ({100.0*i1/nt:5.1f}%) | elapsed={el:5.1f}s", flush=True)

        # Final post-write verification before atomic rename
        shp_out, diag_chk = verify_existing_output(part_path, var_name)
        os.replace(part_path, out_path)
        dt = max(0.1, time.time() - t0)
        sz_gb = os.path.getsize(out_path) / 1e9
        if diag_chk["kind"] == "2d":
            stat_s = f"valid={diag_chk['valid_pct']:.1f}%, mean={diag_chk['mean']:.3g} [{diag_chk['min']:.3g}, {diag_chk['max']:.3g}]"
        else:
            stat_s = f"valid={diag_chk['valid_pct']:.1f}%, lo={diag_chk['val_lo']:.2f}, hi={diag_chk['val_hi']:.2f}, max_vdiff={diag_chk['max_vdiff']:.2f}"
        print(f"  [DONE] {model_tag:18s} -> {out_path} {shp_out} ({sz_gb:.2f} GB, {dt:.1f}s) | {stat_s}", flush=True)
        return "DONE"


# ===================== Discovery & Audit =====================
def select_input_file(in_dir, model, preferred_member=None):
    for suffix in ("", "_bak"):
        d = os.path.join(in_dir, model + suffix)
        if not os.path.isdir(d):
            continue
        files = sorted(
            os.path.join(d, f) for f in os.listdir(d)
            if f.endswith(".nc") and os.path.exists(os.path.join(d, f)) and os.path.getsize(os.path.join(d, f)) > 100_000
        )
        if not files:
            continue
        pref = preferred_member or PREFERRED_MEMBER.get(model)
        if pref:
            matched = [p for p in files if f"_{pref}_" in os.path.basename(p)]
            if matched:
                return matched[-1]
        return files[-1]
    return None


def resolve_default_dirs(exp, var, cmip6_root=CMIP6_ROOT, out_base=DEFAULT_OUT_BASE):
    comb = os.path.join(cmip6_root, exp, var, "combine")
    top = os.path.join(cmip6_root, exp, var)
    in_dir = comb if os.path.isdir(comb) else top
    out_dir = os.path.join(out_base, exp, var, "processed")
    return in_dir, out_dir


def discover_models(in_dir):
    raw_dirs = sorted(
        d for d in os.listdir(in_dir)
        if os.path.isdir(os.path.join(in_dir, d))
        and not d.startswith(".")
        and d not in AUX_SUBDIRS
    )
    models = sorted({d[:-4] if d.endswith("_bak") else d for d in raw_dirs})
    # Keep only folders that contain at least one .nc file
    return [m for m in models if select_input_file(in_dir, m) is not None]


def audit_existing_dir(out_dir, var_name):
    files = sorted(glob.glob(os.path.join(out_dir, "*_processed.nc")))
    print(f"================ Auditing {len(files)} files in {out_dir} ({var_name}) ================")
    n_ok, bad = 0, []
    for p in files:
        tag = os.path.basename(p).replace("_processed.nc", "")
        try:
            shp, d0 = verify_existing_output(p, var_name)
            if d0["kind"] == "2d":
                print(f"  [OK ] {tag:20s} shape={str(shp):22s} valid={d0['valid_pct']:5.1f}% mean={d0['mean']:8.3g} range=[{d0['min']:.3g},{d0['max']:.3g}]")
            elif d0["kind"] == "atm3d":
                print(
                    f"  [OK ] {tag:20s} shape={str(shp):22s} valid={d0['valid_pct']:5.1f}% "
                    f"p({d0['p_low_hpa']:.0f}/{d0['p_high_hpa']:.0f}hPa)={d0['val_lo']:6.2f}/{d0['val_hi']:6.2f} "
                    f"max_vdiff={d0['max_vdiff']:6.2f}"
                )
            else:
                print(
                    f"  [OK ] {tag:20s} shape={str(shp):22s} wet={d0['valid_pct']:5.1f}% "
                    f"surf={d0['val_lo']:6.2f} L250={d0['val_hi']:6.2f} max|0-250|={d0['max_vdiff']:6.2f}"
                )
            n_ok += 1
        except Exception as exc:
            print(f"  [BAD] {tag:20s} -> {exc}")
            bad.append((tag, str(exc)))
    print(f"================ Audit Summary: OK={n_ok} / {len(files)} | BAD={len(bad)} ================")
    for b in bad:
        print("  BAD:", b)


def main():
    ap = argparse.ArgumentParser(
        description="Universal Safe CMIP6 Regridder (ocean3d / ocean2d / atm3d / atm2d)",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    ap.add_argument("--var", required=True, help="Variable name (e.g., thetao, so, tos, sos, ta, ua, pr, tas)")
    ap.add_argument("--exp", default="ssp585", help="Experiment name for default directory lookup (default: ssp585)")
    ap.add_argument("--cmip6-root", default=CMIP6_ROOT, help=f"CMIP6 download root (default: {CMIP6_ROOT})")
    ap.add_argument("--out-base", default=DEFAULT_OUT_BASE, help=f"Regridded output root (default: {DEFAULT_OUT_BASE})")
    ap.add_argument("--in-dir", default=None, help="Input directory containing <MODEL>/*.nc folders")
    ap.add_argument("--out-dir", default=None, help="Output processed directory")
    ap.add_argument("--in-file", default=None, help="Single input .nc file path (use with --out-file)")
    ap.add_argument("--out-file", default=None, help="Single output .nc file path (use with --in-file)")
    ap.add_argument("--models", nargs="+", default=["ALL"], help="Model names or ALL (default: ALL)")
    ap.add_argument("--member", default=None, help="Preferred member_id when multiple files exist")
    ap.add_argument("--mode", choices=["auto", "ocean3d", "ocean2d", "atm3d", "atm2d"], default="auto",
                    help="Regrid mode (default: auto)")
    ap.add_argument("--method", choices=["auto", "nn", "bilinear"], default="auto",
                    help="Horizontal regridding method (default: auto -> nn for ocean, bilinear for regular atm)")
    ap.add_argument("--vinterp", choices=["logp", "linear"], default="logp",
                    help="Vertical interpolation in pressure space for atm3d (default: logp)")
    ap.add_argument("--plevs", nargs="+", default=None,
                    help="Custom target pressure levels (Pa or hPa, auto-detected if <=2000), e.g. 1000,850,500,200")
    ap.add_argument("--keep-plev", action="store_true", help="Keep source pressure levels in atm3d mode")
    ap.add_argument("--res", type=float, default=1.0, help="Target grid resolution in degrees (default: 1.0 -> r360x180)")
    ap.add_argument("--batch-months", type=int, default=None, help="Months per RAM batch (default: 24 for 3D, 120 for 2D)")
    ap.add_argument("--complevel", type=int, default=1, help="NetCDF4 zlib compression level 0-4 (default: 1)")
    ap.add_argument("--overwrite", action="store_true", help="Overwrite existing output even if valid")
    ap.add_argument("--check-only", action="store_true", help="Audit existing *_processed.nc files in --out-dir and exit")
    ap.add_argument("--dry-run", action="store_true", help="Inspect coordinates, units, and mode without writing files")
    args = ap.parse_args()

    def_in, def_out = resolve_default_dirs(args.exp, args.var, cmip6_root=args.cmip6_root, out_base=args.out_base)
    in_dir = args.in_dir or def_in
    out_dir = args.out_dir or def_out

    if args.check_only:
        audit_existing_dir(out_dir, args.var)
        return

    # Single-file mode
    if args.in_file or args.out_file:
        if not (args.in_file and args.out_file):
            ap.error("--in-file and --out-file must be provided together")
        regrid_one_file(
            args.in_file, args.out_file, args.var,
            mode=args.mode, method=args.method, vinterp=args.vinterp,
            res=args.res, target_plevs=args.plevs, keep_plev=args.keep_plev,
            batch_months=args.batch_months, complevel=args.complevel,
            overwrite=args.overwrite, dry_run=args.dry_run,
        )
        return

    if len(args.models) == 1 and args.models[0].upper() == "ALL":
        models = discover_models(in_dir)
    else:
        models = args.models

    print("========================================================================")
    print(f" Universal CMIP6 Regrid | exp={args.exp} | var={args.var} | mode={args.mode} | method={args.method} | models={len(models)}")
    print(f" Input : {in_dir}")
    print(f" Output: {out_dir}")
    print(f" Grid  : {args.res:g} deg | complevel={args.complevel} | Mode={'DRY-RUN' if args.dry_run else 'LIVE'} | overwrite={args.overwrite}")
    print("========================================================================\n", flush=True)

    counts = {"DONE": 0, "SKIP": 0, "DRY_RUN": 0, "MISSING": 0, "FAIL": 0}
    fails = []
    for m in models:
        in_path = select_input_file(in_dir, m, preferred_member=args.member)
        if not in_path:
            print(f"  [NO INPUT] {m}", flush=True)
            counts["MISSING"] += 1
            continue
        out_path = os.path.join(out_dir, f"{m}_processed.nc")
        try:
            st = regrid_one_file(
                in_path, out_path, args.var,
                mode=args.mode, method=args.method, vinterp=args.vinterp,
                res=args.res, target_plevs=args.plevs, keep_plev=args.keep_plev,
                batch_months=args.batch_months, complevel=args.complevel,
                overwrite=args.overwrite, dry_run=args.dry_run,
            )
            counts[st] += 1
        except Exception as exc:
            print(f"  [FAIL] {m}: {exc}", flush=True)
            counts["FAIL"] += 1
            fails.append((m, str(exc)))

    print("\n========================================================================")
    print(f" SUMMARY: {counts}")
    if fails:
        print(" FAILS:", fails)
    print("========================================================================", flush=True)


if __name__ == "__main__":
    main()
