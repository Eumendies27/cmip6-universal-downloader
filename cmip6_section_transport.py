#!/usr/bin/env python3
"""
================================================================================
 CMIP6 Universal Ocean Section Transport Analyzer (cmip6section)
================================================================================
Compute Volume Transport (VT, Sv), Ocean Heat Transport (OHT, TW), Ocean
Freshwater Transport (OFT, mSv), and section-mean T/S across arbitrary ocean
straits/sections on BOTH:
  - Native CMIP6 grids (--grid native): exact Gauss-divergence-conserving
    mesh-face staircase (Dijkstra shortest path on cell corners) with automatic
    detection of tripolar velocity orientation (sea_water_x/y vs eastward/northward),
    C-grid / B-grid / A-grid staggering, NEMO 2-col halo stripping, cyclic-x
    wrapping, and 1D unstructured meshes (e.g. AWI-CM-1-1-MR).
  - Regridded 1-deg grids (--grid regrid): regular lat/lon cross-sections &
    oblique great-circle sampling (with warning if source uo/vo came from an
    unrotated curvilinear grid).
  - Side-by-side comparison (--grid both).

Built-in presets (--section): BSO, FS, BERING, DAVIS, DENMARK.
Custom sections:
  - Meridional: --lon 20 --lat-range 70 80
  - Zonal     : --lat 79 --lon-range -20 15
  - Oblique   : --p0 20 70 --p1 18 74.5
Custom depth range: --zmin 0 --zmax 200 (default: full depth)

Usage examples:
  cmip6section --section BSO --grid native --models ALL --dry-run
  cmip6section --section BSO --grid both --models CESM2 UKESM1-0-LL GISS-E2-1-G
  cmip6section --section FS  --grid native --models ALL --start-year 2015 --end-year 2099
  cmip6section --name BSO_upper200 --lon 20 --lat-range 70 76 --zmin 0 --zmax 200 --grid native --models CESM2 --save-transect
================================================================================
"""

import argparse
import csv
import heapq
import os
import re
import time
import warnings

import cftime
import netCDF4 as nc
import numpy as np
from scipy import stats
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")

# ===================== Default Paths & Constants =====================
NATIVE_ROOT = "./CMIP6"
REGRID_ROOT = "./CMIP6_regrid"
DEFAULT_OUT_DIR = "./section_transports"

R_EARTH = 6371000.0
VARS_4 = ("thetao", "so", "uo", "vo")

PRESET_SECTIONS = {
    "BSO": {
        "kind": "meridional",
        "p0": (20.0, 70.0),
        "p1": (20.0, 80.0),
        "lon": 20.0,
        "lat_range": (70.0, 80.0),
        "desc": "Barents Sea Opening (20E, 70N-80N, +Eastward inflow)",
    },
    "FS": {
        "kind": "zonal",
        "p0": (-20.0, 79.0),
        "p1": (15.0, 79.0),
        "lat": 79.0,
        "lon_range": (-20.0, 15.0),
        "desc": "Fram Strait (79N, 20W-15E, +Northward inflow)",
    },
    "BERING": {
        "kind": "zonal",
        "p0": (-171.0, 66.0),
        "p1": (-167.0, 66.0),
        "lat": 66.0,
        "lon_range": (-171.0, -167.0),
        "desc": "Bering Strait (66N, 171W-167W, +Northward inflow)",
    },
    "DAVIS": {
        "kind": "zonal",
        "p0": (-65.0, 67.0),
        "p1": (-52.0, 67.0),
        "lat": 67.0,
        "lon_range": (-65.0, -52.0),
        "desc": "Davis Strait (67N, 65W-52W, +Northward inflow)",
    },
    "DENMARK": {
        "kind": "zonal",
        "p0": (-35.0, 66.0),
        "p1": (-20.0, 66.0),
        "lat": 66.0,
        "lon_range": (-35.0, -20.0),
        "desc": "Denmark Strait (66N, 35W-20W, +Northward inflow)",
    },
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
    "CanESM5": "r1i1p1f1",
    "CanESM5-CanOE": "r1i1p2f1",
    "CNRM-ESM2-1": "r1i1p1f2",
    "MIROC-ES2L": "r1i1p1f2",
}


# ===================== Spherical & Section Geometry =====================
def ll_to_xyz(lon_deg, lat_deg):
    lon_r = np.deg2rad(np.asarray(lon_deg, dtype=np.float64))
    lat_r = np.deg2rad(np.asarray(lat_deg, dtype=np.float64))
    cl = np.cos(lat_r)
    return np.stack((cl * np.cos(lon_r), cl * np.sin(lon_r), np.sin(lat_r)), axis=-1)


def xyz_to_ll(xyz):
    x, y, z = xyz[..., 0], xyz[..., 1], np.clip(xyz[..., 2], -1.0, 1.0)
    lat = np.rad2deg(np.arcsin(z))
    lon = np.rad2deg(np.arctan2(y, x)) % 360.0
    return lon, lat


def norm_vec(v):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    n = np.where(n > 1e-15, n, 1.0)
    return v / n


def arc_dist_rad(xyz_a, xyz_b):
    dot = np.clip(np.sum(xyz_a * xyz_b, axis=-1), -1.0, 1.0)
    return np.arccos(dot)


def slerp_pts(p0_xyz, p1_xyz, n_pts):
    """Spherical linear interpolation of n_pts along great circle from p0 to p1."""
    omega = float(arc_dist_rad(p0_xyz, p1_xyz))
    t = np.linspace(0.0, 1.0, n_pts)[:, None]
    if omega < 1e-8:
        return np.repeat(p0_xyz[None, :], n_pts, axis=0)
    so = np.sin(omega)
    w0 = np.sin((1.0 - t) * omega) / so
    w1 = np.sin(t * omega) / so
    return norm_vec(w0 * p0_xyz[None, :] + w1 * p1_xyz[None, :])


def local_en_basis(xyz):
    """Return local unit East (e_E) and North (e_N) vectors on unit sphere at xyz."""
    z_axis = np.zeros_like(xyz)
    z_axis[..., 2] = 1.0
    e_E = np.cross(z_axis, xyz)
    nE = np.linalg.norm(e_E, axis=-1, keepdims=True)
    # Near poles fallback
    fallback = np.zeros_like(xyz)
    fallback[..., 1] = 1.0
    e_E = np.where(nE > 1e-12, e_E / np.where(nE > 1e-12, nE, 1.0), fallback)
    e_N = norm_vec(np.cross(xyz, e_E))
    return e_E, e_N


def vec_to_en(v_3d, pos_xyz):
    """Project 3D tangent/displacement vector onto local (East, North) components."""
    e_E, e_N = local_en_basis(pos_xyz)
    vE = np.sum(v_3d * e_E, axis=-1)
    vN = np.sum(v_3d * e_N, axis=-1)
    mag = np.hypot(vE, vN)
    mag = np.where(mag > 1e-15, mag, 1.0)
    return vE / mag, vN / mag


def parse_section_spec(args):
    """Build unified section specification dict with endpoints, great-circle waypoints, and hand (+1=left, -1=right)."""
    if args.section:
        key = args.section.upper()
        if key not in PRESET_SECTIONS:
            raise ValueError(f"Unknown preset section {args.section!r}; choose from {list(PRESET_SECTIONS)}")
        spec = dict(PRESET_SECTIONS[key])
        name = args.name or key
    elif args.lon is not None and args.lat_range is not None:
        la0, la1 = sorted(args.lat_range)
        spec = {
            "kind": "meridional", "p0": (args.lon, la0), "p1": (args.lon, la1),
            "lon": float(args.lon), "lat_range": (la0, la1),
            "desc": f"Meridional {args.lon:g}E, {la0:g}..{la1:g}N (+Eastward)",
        }
        name = args.name or f"LON{args.lon:g}_{la0:g}_{la1:g}"
    elif args.lat is not None and args.lon_range is not None:
        lo0, lo1 = args.lon_range
        spec = {
            "kind": "zonal", "p0": (lo0, args.lat), "p1": (lo1, args.lat),
            "lat": float(args.lat), "lon_range": (lo0, lo1),
            "desc": f"Zonal {args.lat:g}N, {lo0:g}..{lo1:g}E (+Northward)",
        }
        name = args.name or f"LAT{args.lat:g}_{lo0:g}_{lo1:g}"
    elif args.p0 is not None and args.p1 is not None:
        p0, p1 = tuple(args.p0), tuple(args.p1)
        spec = {
            "kind": "oblique", "p0": p0, "p1": p1,
            "desc": f"Oblique ({p0[0]:g}E,{p0[1]:g}N) -> ({p1[0]:g}E,{p1[1]:g}N)",
        }
        name = args.name or f"SEC_{p0[0]:g}_{p0[1]:g}_to_{p1[0]:g}_{p1[1]:g}"
    else:
        raise ValueError(
            "Specify --section PRESET, OR --lon & --lat-range, OR --lat & --lon-range, OR --p0 & --p1"
        )

    p0_xyz = ll_to_xyz(*spec["p0"])
    p1_xyz = ll_to_xyz(*spec["p1"])
    w_xyz = slerp_pts(p0_xyz, p1_xyz, 41)
    mid_xyz = w_xyz[20]
    tE, tN = vec_to_en(w_xyz[21] - w_xyz[19], mid_xyz)

    # Normal candidates: left = (-tN, +tE), right = (+tN, -tE)
    nL = (-tN, tE)
    nR = (tN, -tE)
    if spec["kind"] == "meridional":
        hand = +1 if nL[0] >= nR[0] else -1  # Eastward (+nE)
    elif spec["kind"] == "zonal":
        hand = +1 if nL[1] >= nR[1] else -1  # Northward (+nN)
    else:
        if abs(tN) >= abs(tE):
            hand = +1 if nL[0] >= nR[0] else -1  # mainly N-S section -> +Eastward
        else:
            hand = +1 if nL[1] >= nR[1] else -1  # mainly E-W section -> +Northward

    if args.flip_normal:
        hand = -hand

    n_want = (-hand * tN, hand * tE)
    gc_pole = norm_vec(np.cross(p0_xyz, p1_xyz))
    length_km = float(arc_dist_rad(p0_xyz, p1_xyz) * R_EARTH / 1000.0)

    spec.update({
        "name": name,
        "p0_xyz": p0_xyz,
        "p1_xyz": p1_xyz,
        "w_xyz": w_xyz,
        "gc_pole": gc_pole,
        "hand": int(hand),
        "n_want": (float(n_want[0]), float(n_want[1])),
        "length_km": length_km,
    })
    return spec


# ===================== Depth, Time & File Helpers =====================
def _find_coord_key(ds, cands, var_dims=None):
    for k in cands:
        if k in ds.variables:
            return k
    if var_dims:
        for d in var_dims:
            if d in ds.variables:
                return d
    return None


def _infer_length_scale_to_m(var_obj, raw_vals):
    units = str(getattr(var_obj, "units", "")).strip()
    ulow = units.lower()
    if ("cm" in ulow) or ("centim" in ulow):
        return 0.01, units or "none", "cm->m(units)"
    if ulow in ("m", "meter", "meters", "metre", "metres"):
        return 1.0, units or "none", "m(units)"
    if np.nanmax(raw_vals) > 12000.0:
        return 0.01, units or "none", "cm->m(range)"
    return 1.0, units or "none", "m(assumed)"


def extract_depth_bounds(ds, var_name, zmin=0.0, zmax=None):
    """
    Extract ocean vertical layer thickness with explicit cm->m unit check applied
    independently to lev and lev_bnds (fixes e.g. CESM2 where lev is cm and lev_bnds is m),
    plus exact clipping to [zmin, zmax].
    Returns (z_center_m, dz_eff_m, z_order, z_mask, conv_note).
    """
    vdims = list(ds.variables[var_name].dimensions)
    cands = [vdims[1]] if len(vdims) >= 2 else []
    for k in ("lev", "olevel", "depth", "z", "deptht", "z_t", "st_ocean", "lev_2"):
        if k not in cands:
            cands.append(k)

    z_k = next((k for k in cands if k in ds.variables and ds.variables[k].ndim == 1), None)
    if z_k is None:
        raise KeyError(f"No 1D depth coordinate found in {list(ds.variables.keys())}")

    zvar = ds.variables[z_k]
    z_raw = np.abs(np.asarray(zvar[:], dtype=np.float64))
    scale, zu_str, conv = _infer_length_scale_to_m(zvar, z_raw)

    z_m = z_raw * scale
    order = np.argsort(z_m)
    z_sorted = z_m[order]

    # Try exact bounds attribute (lev_bnds / lev_bounds / olevel_bounds / depth_bnds)
    bnds_k = getattr(zvar, "bounds", None)
    if not bnds_k:
        bnds_k = next(
            (b for b in (
                f"{z_k}_bnds", f"{z_k}_bounds",
                "lev_bnds", "lev_bounds",
                "olevel_bnds", "olevel_bounds",
                "depth_bnds", "depth_bounds",
            ) if b in ds.variables),
            None,
        )
    conv_note = f"{zu_str}->{conv}"
    if bnds_k and bnds_k in ds.variables and ds.variables[bnds_k].shape == (len(z_raw), 2):
        bvar = ds.variables[bnds_k]
        b_raw = np.abs(np.asarray(bvar[:], dtype=np.float64))
        b_scale, bu_str, _ = _infer_length_scale_to_m(bvar, b_raw)
        zb = b_raw[order] * b_scale
        z_top = np.minimum(zb[:, 0], zb[:, 1])
        z_bot = np.maximum(zb[:, 0], zb[:, 1])
        # Sanity bracket guard in case bounds lack units or mismatch z_sorted by 100x
        if z_bot[-1] < 0.2 * z_sorted[-1]:
            zb *= 100.0
            z_top, z_bot = np.minimum(zb[:, 0], zb[:, 1]), np.maximum(zb[:, 0], zb[:, 1])
            conv_note = f"z:{zu_str},b:{bu_str}->m"
        elif z_bot[-1] > 5.0 * max(100.0, z_sorted[-1]):
            zb *= 0.01
            z_top, z_bot = np.minimum(zb[:, 0], zb[:, 1]), np.maximum(zb[:, 0], zb[:, 1])
            conv_note = f"z:{zu_str},b:{bu_str}->m"
        elif abs(b_scale - scale) > 1e-9:
            conv_note = f"z:{zu_str},b:{bu_str}->m"
    elif len(z_sorted) == 1:
        z_top = np.array([0.0], dtype=np.float64)
        z_bot = np.array([max(1.0, 2.0 * z_sorted[0])], dtype=np.float64)
    else:
        edges = np.r_[
            max(0.0, z_sorted[0] - 0.5 * (z_sorted[1] - z_sorted[0])),
            0.5 * (z_sorted[:-1] + z_sorted[1:]),
            z_sorted[-1] + 0.5 * (z_sorted[-1] - z_sorted[-2]),
        ]
        z_top, z_bot = edges[:-1], edges[1:]

    z_hi = zmax if zmax is not None else float(z_bot[-1])
    z_lo = max(0.0, float(zmin))
    dz_eff = np.maximum(0.0, np.minimum(z_bot, z_hi) - np.maximum(z_top, z_lo))
    active = dz_eff > 1e-6
    return z_sorted[active], dz_eff[active], order, active, conv_note


def _get_ts_unit_transform(ds_t, ds_s):
    """Return (t_offset_to_degC, s_scale_to_psu) with strict guard against mis-scaling '0.001'."""
    tu = str(getattr(ds_t.variables["thetao"], "units", "")).strip().lower()
    su = str(getattr(ds_s.variables["so"], "units", "")).strip().lower()
    t_offset = -273.15 if tu in ("k", "kelvin", "kelvins") else 0.0
    s_scale = 1000.0 if su in ("1", "kg kg-1", "kg/kg") else 1.0
    return t_offset, s_scale


def decode_ym_list(ds):
    """Return list of (year, month) tuples for every timestep in ds['time']."""
    tvar = ds.variables["time"]
    n = len(tvar)
    tvals = np.asarray(tvar[:])
    units = str(getattr(tvar, "units", ""))
    cal = str(getattr(tvar, "calendar", "standard"))
    for fn in (cftime.num2date, nc.num2date):
        try:
            dates = fn(tvals, units=units, calendar=cal)
            return [(int(d.year), int(d.month)) for d in dates]
        except Exception:
            pass
    raise ValueError(f"Could not decode time axis (units={units!r}, cal={cal!r}, n={n})")


def align_four_var_times(datasets, start_year=None, end_year=None):
    """
    Deduplicate each variable's time axis and find exact (year, month) intersection
    across thetao, so, uo, vo (fixes e.g. CanESM5 uo=4464 vs thetao=1032 and CAMS duplicates).
    """
    ym_maps = {}
    for v in VARS_4:
        yms = decode_ym_list(datasets[v])
        m = {}
        for idx, ym in enumerate(yms):
            if ym not in m:
                m[ym] = idx
        ym_maps[v] = m

    common = sorted(set.intersection(*(set(ym_maps[v].keys()) for v in VARS_4)))
    if start_year is not None:
        common = [ym for ym in common if ym[0] >= start_year]
    if end_year is not None:
        common = [ym for ym in common if ym[0] <= end_year]
    if not common:
        raise ValueError(f"No overlapping timestamps in [{start_year}, {end_year}] across {VARS_4}")

    tidx = {v: np.array([ym_maps[v][ym] for ym in common], dtype=np.int64) for v in VARS_4}
    years = np.array([ym[0] for ym in common], dtype=int)
    months = np.array([ym[1] for ym in common], dtype=int)
    return years, months, tidx


def read_time_batch_indices(vobj, t_indices, z_sel, j_slice, col_slices):
    """
    Efficiently read (nt_batch, nz_active, ny_loc, nx_loc) handling both contiguous
    time/z ranges (as slices) and non-contiguous slices, plus cyclic column wrap split into 1 or 2 slices.
    """
    is_contig_t = len(t_indices) == 1 or np.all(np.diff(t_indices) == 1)
    t_arg = slice(int(t_indices[0]), int(t_indices[-1]) + 1) if is_contig_t else t_indices

    is_contig_z = len(z_sel) == 1 or np.all(np.diff(z_sel) == 1)
    z_arg = slice(int(z_sel[0]), int(z_sel[-1]) + 1) if is_contig_z else z_sel
    dual_fancy = (not is_contig_t) and (not is_contig_z)

    def read_one_col_slice(cs):
        if dual_fancy:
            if j_slice is None:
                raw = vobj[t_arg, :, cs]
            else:
                raw = vobj[t_arg, :, j_slice, cs]
        else:
            if j_slice is None:
                raw = vobj[t_arg, z_arg, cs]
            else:
                raw = vobj[t_arg, z_arg, j_slice, cs]
        if np.ma.isMaskedArray(raw):
            arr = np.asarray(raw.filled(np.nan), dtype=np.float32)
        else:
            arr = np.asarray(raw, dtype=np.float32)
        if dual_fancy:
            arr = arr[:, z_sel, ...]
        arr[np.abs(arr) > 1e10] = np.nan
        return arr

    if len(col_slices) == 1:
        return read_one_col_slice(col_slices[0])
    parts = [read_one_col_slice(cs) for cs in col_slices]
    return np.concatenate(parts, axis=-1)


def select_native_file(native_root, exp, var, model, preferred_member=None):
    base = os.path.join(native_root, exp, var)
    cand_dirs = [
        os.path.join(base, "combine", model),
        os.path.join(base, "combine", model + "_bak"),
        os.path.join(base, model),
        os.path.join(base, model + "_bak"),
    ]
    for d in cand_dirs:
        if not os.path.isdir(d):
            continue
        files = sorted(
            os.path.join(d, f) for f in os.listdir(d)
            if f.endswith(".nc") and os.path.exists(os.path.join(d, f)) and os.path.getsize(os.path.join(d, f)) > 500_000
        )
        if not files:
            continue
        pref = preferred_member or PREFERRED_MEMBER.get(model)
        if pref:
            hits = [p for p in files if f"_{pref}_" in os.path.basename(p)]
            if hits:
                files = hits
        gn_hits = [p for p in files if "_gn_" in os.path.basename(p)]
        if gn_hits:
            files = gn_hits
        return files[-1]
    return None


def select_regrid_file(regrid_root, exp, var, model):
    for sub in (
        os.path.join(regrid_root, exp, var, "processed"),
        os.path.join(regrid_root, var, "processed"),
    ):
        for fn in (f"{model}_processed.nc", f"{model}_bak_processed.nc"):
            p = os.path.join(sub, fn)
            if os.path.exists(p) and os.path.getsize(p) > 500_000:
                return p
    return None


def discover_common_models(grid_mode, native_root, regrid_root, exp):
    sets = []
    if grid_mode in ("native", "both"):
        for v in VARS_4:
            mods = set()
            for sub in (os.path.join(native_root, exp, v, "combine"), os.path.join(native_root, exp, v)):
                if not os.path.isdir(sub):
                    continue
                for d in os.listdir(sub):
                    if d in ("download", "raw", "combine", "bak", "annual_mean", "tmp", "processed", "ensemble_mean", "transport_results"):
                        continue
                    dp = os.path.join(sub, d)
                    if os.path.isdir(dp):
                        m = d[:-4] if d.endswith("_bak") else d
                        if any(f.endswith(".nc") for f in os.listdir(dp)):
                            mods.add(m)
            sets.append(mods)
    if grid_mode in ("regrid", "both"):
        for v in VARS_4:
            mods = set()
            for pdir in (
                os.path.join(regrid_root, exp, v, "processed"),
                os.path.join(regrid_root, v, "processed"),
            ):
                if os.path.isdir(pdir):
                    for fn in os.listdir(pdir):
                        if fn.endswith("_processed.nc"):
                            m = fn[:-len("_processed.nc")]
                            if m.endswith("_bak"):
                                m = m[:-4]
                            mods.add(m)
                    if mods:
                        break
            sets.append(mods)
    return sorted(set.intersection(*sets)) if sets else []


# ===================== Transport Accumulator =====================
def integrate_flux_batch(vn_b, T_b, S_b, areas_2d, Tref, Sref, rho0, cp):
    """
    Exact conservation integration over shape (bt, nz, ns) with cell area areas_2d (nz, ns).
    Returns dict of 1D arrays length bt: VT_net/in/out (Sv), OHT_net/in/out (TW), OFT_net/in/out (mSv),
    T_mean (degC), S_mean (psu), area_m2.
    """
    valid = np.isfinite(vn_b) & np.isfinite(T_b) & np.isfinite(S_b) & (areas_2d[None, :, :] > 0)
    a3 = np.where(valid, areas_2d[None, :, :], 0.0)
    vn = np.where(valid, vn_b, 0.0)
    T = np.where(valid, T_b, 0.0)
    S = np.where(valid, S_b, 0.0)

    q = vn * a3  # m^3 s^-1
    q_in = np.where(q > 0, q, 0.0)
    q_out = np.where(q < 0, q, 0.0)

    ht_fac = rho0 * cp * (T - Tref) * 1e-12  # W -> TW per (m^3/s)
    ft_fac = ((Sref - S) / Sref) * 1e-3      # m^3/s -> mSv

    vt_net = np.sum(q, axis=(1, 2)) * 1e-6
    vt_in = np.sum(q_in, axis=(1, 2)) * 1e-6
    vt_out = np.sum(q_out, axis=(1, 2)) * 1e-6

    oht_net = np.sum(q * ht_fac, axis=(1, 2))
    oht_in = np.sum(q_in * ht_fac, axis=(1, 2))
    oht_out = np.sum(q_out * ht_fac, axis=(1, 2))

    oft_net = np.sum(q * ft_fac, axis=(1, 2))
    oft_in = np.sum(q_in * ft_fac, axis=(1, 2))
    oft_out = np.sum(q_out * ft_fac, axis=(1, 2))

    tot_area = np.sum(a3, axis=(1, 2))
    area_safe = np.where(tot_area > 0, tot_area, np.nan)
    T_mean = np.sum(T * a3, axis=(1, 2)) / area_safe
    S_mean = np.sum(S * a3, axis=(1, 2)) / area_safe

    return {
        "VT_net": vt_net, "VT_inflow": vt_in, "VT_outflow": vt_out,
        "OHT_net": oht_net, "OHT_inflow": oht_in, "OHT_outflow": oht_out,
        "OFT_net": oft_net, "OFT_inflow": oft_in, "OFT_outflow": oft_out,
        "T_mean": T_mean, "S_mean": S_mean, "area_m2": tot_area,
    }


def make_empty_series(nt, nz, ns, save_transect):
    keys = ("VT_net", "VT_inflow", "VT_outflow", "OHT_net", "OHT_inflow", "OHT_outflow",
            "OFT_net", "OFT_inflow", "OFT_outflow", "T_mean", "S_mean", "area_m2")
    out = {k: np.full(nt, np.nan, dtype=np.float64) for k in keys}
    if save_transect:
        out["_T_sum"] = np.zeros((nz, ns), dtype=np.float64)
        out["_S_sum"] = np.zeros((nz, ns), dtype=np.float64)
        out["_vn_sum"] = np.zeros((nz, ns), dtype=np.float64)
        out["_cnt_ts"] = np.zeros((nz, ns), dtype=np.float64)
        out["_cnt_vn"] = np.zeros((nz, ns), dtype=np.float64)
    return out


def accumulate_batch(store, batch_res, i0, i1, vn_b=None, T_b=None, S_b=None):
    for k, arr in batch_res.items():
        store[k][i0:i1] = arr
    if "_T_sum" in store and vn_b is not None:
        m_ts = np.isfinite(T_b) & np.isfinite(S_b)
        store["_T_sum"] += np.where(m_ts, T_b, 0.0).sum(axis=0)
        store["_S_sum"] += np.where(m_ts, S_b, 0.0).sum(axis=0)
        store["_cnt_ts"] += m_ts.sum(axis=0)
        m_v = np.isfinite(vn_b)
        store["_vn_sum"] += np.where(m_v, vn_b, 0.0).sum(axis=0)
        store["_cnt_vn"] += m_v.sum(axis=0)


# ===================== Native Grid Solver (Structured & Curvilinear) =====================
def _read_lat_lon_2d(ds, var_name):
    vobj = ds.variables[var_name]
    ch = str(getattr(vobj, "coordinates", "")).split()
    lat_k = _find_coord_key(ds, [c for c in ch if "lat" in c.lower()] + ["latitude", "lat", "nav_lat", "TLAT", "ULAT", "yt_ocean"])
    lon_k = _find_coord_key(ds, [c for c in ch if "lon" in c.lower()] + ["longitude", "lon", "nav_lon", "TLON", "TLONG", "ULONG", "xt_ocean"])
    lat = np.asarray(ds.variables[lat_k][:], dtype=np.float64)
    lon = np.asarray(ds.variables[lon_k][:], dtype=np.float64)
    if lat.ndim == 1 and lon.ndim == 1:
        lon2d, lat2d = np.meshgrid(lon % 360.0, lat)
        return lat2d, lon2d, "regular_1d"
    if lat.ndim == 2 and lon.ndim == 2:
        return lat, lon % 360.0, "curvilinear_2d"
    raise ValueError(f"Unsupported coordinate shape lat={lat.shape}, lon={lon.shape}")


def _detect_halo_and_periodic(lat_t, lon_t):
    """Detect NEMO 1-col or 2-col duplicate longitudinal halos and periodicity."""
    ny, nx = lat_t.shape
    jm = ny // 2

    def pt_dist_deg(ja, ia, jb, ib):
        a = ll_to_xyz(lon_t[ja, ia], lat_t[ja, ia])
        b = ll_to_xyz(lon_t[jb, ib], lat_t[jb, ib])
        return float(np.rad2deg(arc_dist_rad(a, b)))

    halo_slice = slice(0, nx)
    if nx >= 20 and pt_dist_deg(jm, 0, jm, nx - 2) < 1e-3 and pt_dist_deg(jm, 1, jm, nx - 1) < 1e-3:
        halo_slice = slice(1, nx - 1)
    elif nx >= 20 and pt_dist_deg(jm, 0, jm, nx - 1) < 1e-3:
        halo_slice = slice(0, nx - 1)

    lon_c = lon_t[:, halo_slice]
    lat_c = lat_t[:, halo_slice]
    nx_c = lon_c.shape[1]
    dx_typ = max(0.2, float(np.rad2deg(arc_dist_rad(
        ll_to_xyz(lon_c[jm, 0], lat_c[jm, 0]), ll_to_xyz(lon_c[jm, 1], lat_c[jm, 1])
    ))))
    seam_gap = float(np.rad2deg(arc_dist_rad(
        ll_to_xyz(lon_c[jm, 0], lat_c[jm, 0]), ll_to_xyz(lon_c[jm, -1], lat_c[jm, -1])
    )))
    periodic_x = seam_gap < 4.0 * dx_typ
    return halo_slice, periodic_x, dx_typ


def _extract_local_patch_spec(lat_t, lon_t, w_xyz, halo_slice, periodic_x, min_deg=8.0):
    """
    Find tight bounding box around section waypoints w_xyz, automatically splitting across
    periodic x seam at the widest gap so the local patch (ny_loc, nx_loc) is contiguous!
    """
    lat_c = lat_t[:, halo_slice]
    lon_c = lon_t[:, halo_slice]
    ny, nx = lat_c.shape
    xyz_all = ll_to_xyz(lon_c, lat_c)  # (ny, nx, 3)

    # Max dot product across all waypoints -> minimum angular distance
    dots = np.tensordot(xyz_all, w_xyz, axes=([2], [1]))  # (ny, nx, n_wp)
    max_dot = np.max(dots, axis=2)
    min_dist_deg = np.rad2deg(np.arccos(np.clip(max_dot, -1.0, 1.0)))

    margin = min_deg
    mask = min_dist_deg <= margin
    if mask.sum() < 25:
        margin = 16.0
        mask = min_dist_deg <= margin

    js = np.flatnonzero(mask.any(axis=1))
    j0 = max(0, int(js.min()) - 5)
    j1 = min(ny, int(js.max()) + 6)
    j_slice = slice(j0, j1)

    col_hit = mask[j0:j1, :].any(axis=0)
    # Dilate columns by 5 cells
    pad_c = col_hit.copy()
    for sh in range(-5, 6):
        if periodic_x:
            pad_c |= np.roll(col_hit, sh)
        else:
            s_arr = np.zeros_like(col_hit)
            if sh >= 0:
                s_arr[sh:] = col_hit[: nx - sh] if sh > 0 else col_hit
            else:
                s_arr[: nx + sh] = col_hit[-sh:]
            pad_c |= s_arr

    off = halo_slice.start or 0
    if not periodic_x:
        is_ = np.flatnonzero(pad_c)
        i0, i1 = max(0, int(is_.min())), min(nx, int(is_.max()) + 1)
        col_slices = [slice(off + i0, off + i1)]
        loc_periodic_x = False
    else:
        false_idx = np.flatnonzero(~pad_c)
        if len(false_idx) < 12:
            col_slices = [halo_slice]
            loc_periodic_x = True
        else:
            # Find largest contiguous False gap (modulo nx)
            ext = np.concatenate((~pad_c, ~pad_c))
            best_len, best_start = 0, 0
            cur_len, cur_start = 0, 0
            for k, val in enumerate(ext):
                if val and k < nx + cur_len:
                    if cur_len == 0:
                        cur_start = k
                    cur_len += 1
                    if cur_len > best_len and cur_len <= nx:
                        best_len, best_start = cur_len, cur_start
                else:
                    cur_len = 0
            gap_end = (best_start + best_len) % nx
            gap_start = best_start % nx
            if gap_end <= gap_start:
                col_slices = [slice(off + gap_end, off + gap_start)]
            else:
                col_slices = [slice(off + gap_end, off + nx), slice(off + 0, off + gap_start)]
            loc_periodic_x = False

    return j_slice, col_slices, loc_periodic_x


def _clamp_patch_slices(arr_shape, j_slice, col_slices):
    """Clamp T-grid patch slices safely to an auxiliary U/V grid shape (handles e.g. MRI-ESM2-0 362 vs 363)."""
    ny_a, nx_a = arr_shape
    j0 = min(max(0, j_slice.start), max(0, ny_a - 1))
    j1 = min(ny_a, j_slice.stop)
    j_slice_a = slice(j0, max(j0 + 1, j1))
    cols_a = []
    for cs in col_slices:
        c0 = min(max(0, cs.start), nx_a)
        c1 = min(nx_a, cs.stop)
        if c1 > c0:
            cols_a.append(slice(c0, c1))
    if not cols_a:
        cols_a = [slice(0, min(1, nx_a))]
    return j_slice_a, cols_a


def _slice_2d_patch(arr2d, j_slice, col_slices):
    if len(col_slices) == 1:
        return arr2d[j_slice, col_slices[0]]
    return np.concatenate([arr2d[j_slice, cs] for cs in col_slices], axis=-1)


def _solve_staircase_native(latT_loc, lonT_loc, latU_loc, lonU_loc, latV_loc, lonV_loc,
                            grid_type, is_grid_vel, sec_spec, loc_periodic_x,
                            i_east_sign=1.0, j_pole_sign=1.0, j_u_off=0, j_v_off=0):
    """
    Build cell corners C[jv, iv], run Dijkstra shortest path along mesh edges from P0 to P1,
    orient each edge by Gauss divergence hand invariant + verified j_pole_sign/i_east_sign,
    and bind exact T/S & U/V local indices cleanly even when U/V array shape differs from T.
    """
    ny, nx = latT_loc.shape
    xyz_T = ll_to_xyz(lonT_loc, latT_loc)
    xyz_U = ll_to_xyz(lonU_loc, latU_loc)
    xyz_V = ll_to_xyz(lonV_loc, latV_loc)

    # Compute corner unit vectors C[0..ny, 0..nx] (or nx cols if periodic)
    nx_v = nx if loc_periodic_x else nx + 1
    xyz_C = np.zeros((ny + 1, nx_v, 3), dtype=np.float64)

    if loc_periodic_x:
        T_xp = np.roll(xyz_T, -1, axis=1)
        T_xm = xyz_T
        # Interior jv = 1..ny-1, iv = 0..nx-1 (corner iv is SW corner of T[jv, iv])
        T_xm_l = np.roll(xyz_T, 1, axis=1)
        xyz_C[1:ny, :, :] = norm_vec(T_xm_l[:-1] + xyz_T[:-1] + T_xm_l[1:] + xyz_T[1:])
        edge_x0 = norm_vec(T_xm_l[0] + xyz_T[0])
        edge_x1 = norm_vec(T_xm_l[-1] + xyz_T[-1])
        xyz_C[0, :, :] = norm_vec(2.0 * edge_x0 - xyz_C[1, :, :])
        xyz_C[ny, :, :] = norm_vec(2.0 * edge_x1 - xyz_C[ny - 1, :, :])
    else:
        xyz_C[1:ny, 1:nx, :] = norm_vec(
            xyz_T[:-1, :-1] + xyz_T[:-1, 1:] + xyz_T[1:, :-1] + xyz_T[1:, 1:]
        )
        # Extrapolate perimeter corners cleanly (paths stay well inside padding)
        xyz_C[0, 1:nx] = norm_vec(2.0 * norm_vec(xyz_T[0, :-1] + xyz_T[0, 1:]) - xyz_C[1, 1:nx])
        xyz_C[ny, 1:nx] = norm_vec(2.0 * norm_vec(xyz_T[-1, :-1] + xyz_T[-1, 1:]) - xyz_C[ny - 1, 1:nx])
        xyz_C[1:ny, 0] = norm_vec(2.0 * norm_vec(xyz_T[:-1, 0] + xyz_T[1:, 0]) - xyz_C[1:ny, 1])
        xyz_C[1:ny, nx] = norm_vec(2.0 * norm_vec(xyz_T[:-1, -1] + xyz_T[1:, -1]) - xyz_C[1:ny, nx - 1])
        xyz_C[0, 0] = norm_vec(xyz_C[0, 1] + xyz_C[1, 0] - xyz_C[1, 1])
        xyz_C[0, nx] = norm_vec(xyz_C[0, nx - 1] + xyz_C[1, nx] - xyz_C[1, nx - 1])
        xyz_C[ny, 0] = norm_vec(xyz_C[ny, 1] + xyz_C[ny - 1, 0] - xyz_C[ny - 1, 1])
        xyz_C[ny, nx] = norm_vec(xyz_C[ny, nx - 1] + xyz_C[ny - 1, nx] - xyz_C[ny - 1, nx - 1])

    # Typical cell angular scale (rad)
    cell_rad = float(np.nanmedian(arc_dist_rad(xyz_C[1:ny, :-1], xyz_C[1:ny, 1:])))
    cell_rad = max(cell_rad, np.deg2rad(0.05))

    # Pick start & end interior vertices closest to P0 and P1
    j_lo, j_hi = 1, ny
    i_lo, i_hi = (0, nx_v) if loc_periodic_x else (1, nx)
    subC = xyz_C[j_lo:j_hi, i_lo:i_hi]
    d0 = arc_dist_rad(subC, sec_spec["p0_xyz"])
    d1 = arc_dist_rad(subC, sec_spec["p1_xyz"])
    rj0, ri0 = np.unravel_index(np.argmin(d0), d0.shape)
    rj1, ri1 = np.unravel_index(np.argmin(d1), d1.shape)
    start_v = (j_lo + int(rj0), i_lo + int(ri0))
    end_v = (j_lo + int(rj1), i_lo + int(ri1))

    # Allowed bounding box check + Dijkstra along mesh edges
    gc_pole = sec_spec["gc_pole"]
    w_xyz = sec_spec["w_xyz"]

    # Precompute cross-track penalty at every corner vertex (distance to great circle + endpoint slack)
    dots_w = np.tensordot(xyz_C, w_xyz, axes=([2], [1]))
    dist_to_sec = np.arccos(np.clip(np.max(dots_w, axis=2), -1.0, 1.0))

    def edge_cost(va, vb):
        ca, cb = xyz_C[va], xyz_C[vb]
        dl_rad = float(arc_dist_rad(ca, cb))
        mid = norm_vec(ca + cb)
        # Signed distance to section segment (bounded by segment endpoints)
        d_seg = 0.5 * (float(dist_to_sec[va]) + float(dist_to_sec[vb]))
        return dl_rad * (1.0 + 16.0 * (d_seg / cell_rad) ** 2)

    pq = [(0.0, start_v)]
    best = {start_v: 0.0}
    prev = {}
    while pq:
        cost_u, u = heapq.heappop(pq)
        if u == end_v:
            break
        if cost_u > best.get(u, 1e30):
            continue
        jv, iv = u
        nbrs = []
        if jv > 1:
            nbrs.append((jv - 1, iv))
        if jv < ny - 1:
            nbrs.append((jv + 1, iv))
        if loc_periodic_x:
            nbrs.append((jv, (iv - 1) % nx_v))
            nbrs.append((jv, (iv + 1) % nx_v))
        else:
            if iv > 1:
                nbrs.append((jv, iv - 1))
            if iv < nx - 1:
                nbrs.append((jv, iv + 1))
        for v in nbrs:
            nc_ = cost_u + edge_cost(u, v)
            if nc_ < best.get(v, 1e30):
                best[v] = nc_
                prev[v] = u
                heapq.heappush(pq, (nc_, v))

    if end_v not in prev and end_v != start_v:
        raise RuntimeError(f"Dijkstra failed to connect {sec_spec['p0']} -> {sec_spec['p1']}")

    verts = [end_v]
    cur = end_v
    while cur != start_v:
        cur = prev[cur]
        verts.append(cur)
    verts.reverse()

    # Helper to find nearest U/V local index in small neighborhood using target array bounds
    def nearest_pt(xyz_arr, target_xyz, jc, ic):
        ny_a, nx_a = xyz_arr.shape[:2]
        jc_c = min(max(int(jc), 0), ny_a - 1)
        ic_c = (int(ic) % nx_a) if loc_periodic_x else min(max(int(ic), 0), nx_a - 1)
        best_d = 1e30
        best_ji = (jc_c, ic_c)
        for jj in range(max(0, jc_c - 2), min(ny_a, jc_c + 3)):
            for dj in range(-2, 3):
                ii = (ic_c + dj) % nx_a if loc_periodic_x else ic_c + dj
                if 0 <= ii < nx_a:
                    d = float(arc_dist_rad(xyz_arr[jj, ii], target_xyz))
                    if d < best_d:
                        best_d = d
                        best_ji = (jj, ii)
        return best_ji, float(np.rad2deg(best_d))

    hand = sec_spec["hand"]
    edges = []
    max_snap_deg = 0.0
    for k in range(len(verts) - 1):
        v0, v1 = verts[k], verts[k + 1]
        c0, c1 = xyz_C[v0], xyz_C[v1]
        dl_m = float(arc_dist_rad(c0, c1) * R_EARTH)
        mid_xyz = norm_vec(c0 + c1)
        tE, tN = vec_to_en(c1 - c0, mid_xyz)
        n_seg = (-hand * tN, hand * tE)

        jv0, iv0 = v0
        jv1, iv1 = v1

        if jv0 == jv1:
            # i-edge (separates T[jv0-1, iv_cell] and T[jv0, iv_cell]); crossed by +j_pole_sign (vo)
            if loc_periodic_x and ((iv0 == nx - 1 and iv1 == 0) or (iv1 == nx - 1 and iv0 == 0)):
                iv_cell = nx - 1
            else:
                iv_cell = min(iv0, iv1)
            t0_ji = (jv0 - 1, iv_cell)
            t1_ji = (jv0, iv_cell)
            face_kind = "j_face"
            e_pos_E, e_pos_N = vec_to_en(j_pole_sign * (xyz_T[t1_ji] - xyz_T[t0_ji]), mid_xyz)
        else:
            # j-edge (separates T[jv_cell, iv_left] and T[jv_cell, iv0]); crossed by +i_east_sign (uo)
            jv_cell = min(jv0, jv1)
            iv_left = (iv0 - 1) % nx if loc_periodic_x else iv0 - 1
            t0_ji = (jv_cell, iv_left)
            t1_ji = (jv_cell, iv0)
            face_kind = "i_face"
            e_pos_E, e_pos_N = vec_to_en(i_east_sign * (xyz_T[t1_ji] - xyz_T[t0_ji]), mid_xyz)

        # Sign / projection weights for velocity
        if is_grid_vel:
            dot_s = e_pos_E * n_seg[0] + e_pos_N * n_seg[1]
            sgn = 1.0 if dot_s >= 0.0 else -1.0
            w_u, w_v = (sgn, 0.0) if face_kind == "i_face" else (0.0, sgn)
        else:
            w_u, w_v = float(n_seg[0]), float(n_seg[1])

        # Velocity cell indices on this edge (accounting for differing auxiliary array bounds)
        jc_ref = t0_ji[0]
        ic_ref = t0_ji[1]
        if grid_type == "A-grid":
            u_idx = [t0_ji, t1_ji]
            v_idx = [t0_ji, t1_ji]
        elif grid_type == "B-grid":
            # Velocity lives on cell corners C0 and C1
            ua, du0 = nearest_pt(xyz_U, c0, jv0 - j_u_off, iv0 % nx)
            ub, du1 = nearest_pt(xyz_U, c1, jv1 - j_u_off, iv1 % nx)
            va, dv0 = nearest_pt(xyz_V, c0, jv0 - j_v_off, iv0 % nx)
            vb, dv1 = nearest_pt(xyz_V, c1, jv1 - j_v_off, iv1 % nx)
            u_idx = [ua, ub]
            v_idx = [va, vb]
            max_snap_deg = max(max_snap_deg, du0, du1, dv0, dv1)
        else:
            # C-grid: U sits on i-face mid, V sits on j-face mid
            ui, du_ = nearest_pt(xyz_U, mid_xyz, jc_ref - j_u_off, ic_ref)
            vi, dv_ = nearest_pt(xyz_V, mid_xyz, jc_ref - j_v_off, ic_ref)
            u_idx = [ui, ui]
            v_idx = [vi, vi]
            if face_kind == "i_face":
                max_snap_deg = max(max_snap_deg, du_ if is_grid_vel else max(du_, dv_))
            else:
                max_snap_deg = max(max_snap_deg, dv_ if is_grid_vel else max(du_, dv_))

        lon_m, lat_m = xyz_to_ll(mid_xyz)
        edges.append({
            "dl_m": dl_m, "lon": float(lon_m), "lat": float(lat_m),
            "t0": t0_ji, "t1": t1_ji,
            "u0": u_idx[0], "u1": u_idx[1],
            "v0": v_idx[0], "v1": v_idx[1],
            "w_u": w_u, "w_v": w_v,
        })

    return edges, max_snap_deg


def compute_section_native(model, sec_spec, exp="ssp585", native_root=NATIVE_ROOT,
                           zmin=0.0, zmax=None, tref=0.0, sref=34.8, rho0=1026.0, cp=3996.0,
                           start_year=None, end_year=None, preferred_member=None,
                           batch_months=48, save_transect=False, dry_run=False):
    paths = {}
    for v in VARS_4:
        p = select_native_file(native_root, exp, v, model, preferred_member=preferred_member)
        if not p:
            raise FileNotFoundError(f"Missing native {v} for {model} under {native_root}/{exp}/{v}")
        paths[v] = p

    dss = {v: nc.Dataset(paths[v], "r") for v in VARS_4}
    try:
        years, months, tidx = align_four_var_times(dss, start_year=start_year, end_year=end_year)
        nt = len(years)
        z_c, dz_eff, z_order, z_active, z_conv = extract_depth_bounds(dss["thetao"], "thetao", zmin=zmin, zmax=zmax)
        z_slices = {}
        for v in VARS_4:
            _, _, zo_v, za_v, _ = extract_depth_bounds(dss[v], v, zmin=zmin, zmax=zmax)
            z_slices[v] = zo_v[za_v]
        t_offset, s_scale = _get_ts_unit_transform(dss["thetao"], dss["so"])

        v_uo = dss["uo"].variables["uo"]
        std_u = str(getattr(v_uo, "standard_name", "")).lower()
        is_grid_vel = ("x_velocity" in std_u) or ("eastward" not in std_u)

        vdims_t = list(dss["thetao"].variables["thetao"].dimensions)
        is_unstructured = len(vdims_t) == 3  # (time, depth, ncells)

        if is_unstructured:
            # 1D unstructured mesh (e.g. AWI-CM-1-1-MR)
            lat_k = _find_coord_key(dss["thetao"], ["latitude", "lat", "nav_lat"])
            lon_k = _find_coord_key(dss["thetao"], ["longitude", "lon", "nav_lon"])
            lat_n = np.asarray(dss["thetao"].variables[lat_k][:], dtype=np.float64)
            lon_n = np.asarray(dss["thetao"].variables[lon_k][:], dtype=np.float64) % 360.0
            n_samp = max(8, int(round(sec_spec["length_km"] / 25.0)))
            s_xyz = slerp_pts(sec_spec["p0_xyz"], sec_spec["p1_xyz"], n_samp)
            edges_xyz = slerp_pts(sec_spec["p0_xyz"], sec_spec["p1_xyz"], n_samp + 1)
            dl_arr = np.array([arc_dist_rad(edges_xyz[k], edges_xyz[k + 1]) * R_EARTH for k in range(n_samp)])
            tree = cKDTree(ll_to_xyz(lon_n, lat_n))
            d_chord, idx_n = tree.query(s_xyz, k=1, workers=-1)
            idx_n = np.asarray(idx_n, dtype=np.int64)
            u_nodes, inv_nodes = np.unique(idx_n, return_inverse=True)
            max_snap_deg = float(np.rad2deg(2.0 * np.arcsin(np.clip(0.5 * np.max(d_chord), 0.0, 1.0))))
            tE_s, tN_s = vec_to_en(edges_xyz[1:] - edges_xyz[:-1], s_xyz)
            nE_s = -sec_spec["hand"] * tN_s
            nN_s = sec_spec["hand"] * tE_s
            lon_s, lat_s = xyz_to_ll(s_xyz)
            dist_km = np.cumsum(dl_arr) / 1000.0 - 0.5 * dl_arr / 1000.0
            areas_2d = dz_eff[:, None] * dl_arr[None, :]
            nz, ns = len(z_c), n_samp
            geom_k, grid_type, lat_dir_str, halo_str = "unstructured_1d", "UNSTR", "unstructured", "none"
            grid_desc = "unstructured_1d/geo_en"

            if not dry_run:
                vo_t = dss["thetao"].variables["thetao"]
                ch = vo_t.chunking()
                csize = int(ch[2]) if isinstance(ch, (list, tuple)) and len(ch) >= 3 and ch[2] else 131072
                chunk_groups = []
                for ch_id in np.unique(u_nodes // csize):
                    loc_pos = np.flatnonzero((u_nodes // csize) == ch_id)
                    sub_u = u_nodes[loc_pos]
                    chunk_groups.append((loc_pos, int(sub_u.min()), int(sub_u.max()) + 1, sub_u - int(sub_u.min())))

                res_store = make_empty_series(nt, nz, ns, save_transect)
                for i0 in range(0, nt, batch_months):
                    i1 = min(nt, i0 + batch_months)

                    def read_unstr(vname):
                        vo = dss[vname].variables[vname]
                        ti = tidx[vname][i0:i1]
                        zs = z_slices[vname]
                        t_is_contig = len(ti) == 1 or np.all(np.diff(ti) == 1)
                        z_is_contig = len(zs) == 1 or np.all(np.diff(zs) == 1)
                        z_arg = slice(int(zs[0]), int(zs[-1]) + 1) if z_is_contig else slice(None)
                        out = np.empty((len(ti), len(zs), len(u_nodes)), dtype=np.float32)

                        def read_chunk_span(cs_slice):
                            if t_is_contig:
                                t_arg = slice(int(ti[0]), int(ti[-1]) + 1)
                                sub = vo[t_arg, z_arg, cs_slice]
                                a = np.asarray(sub.filled(np.nan) if np.ma.isMaskedArray(sub) else sub, dtype=np.float32)
                                if not z_is_contig:
                                    a = a[:, zs, :]
                                return a
                            parts = []
                            for ti_1 in ti:
                                sub = vo[int(ti_1):int(ti_1) + 1, z_arg, cs_slice]
                                a1 = np.asarray(sub.filled(np.nan) if np.ma.isMaskedArray(sub) else sub, dtype=np.float32)
                                if not z_is_contig:
                                    a1 = a1[:, zs, :]
                                parts.append(a1)
                            return np.concatenate(parts, axis=0)

                        for loc_pos, c0, c1, rel_idx in chunk_groups:
                            a_ch = read_chunk_span(slice(c0, c1))
                            out[:, :, loc_pos] = a_ch[:, :, rel_idx]

                        out[np.abs(out) > 1e10] = np.nan
                        return out[:, :, inv_nodes]

                    Tb, Sb = read_unstr("thetao"), read_unstr("so")
                    if t_offset != 0.0:
                        Tb = Tb + np.float32(t_offset)
                    if s_scale != 1.0:
                        Sb = Sb * np.float32(s_scale)
                    ub, vb = read_unstr("uo"), read_unstr("vo")
                    vnb = ub * nE_s[None, None, :] + vb * nN_s[None, None, :]
                    bres = integrate_flux_batch(vnb, Tb, Sb, areas_2d, tref, sref, rho0, cp)
                    accumulate_batch(res_store, bres, i0, i1, vnb, Tb, Sb)
            else:
                res_store = None
        else:
            # Structured 1D or Curvilinear 2D mesh
            lat_T, lon_T, geom_k = _read_lat_lon_2d(dss["thetao"], "thetao")
            lat_S, lon_S, _ = _read_lat_lon_2d(dss["so"], "so")
            lat_U, lon_U, _ = _read_lat_lon_2d(dss["uo"], "uo")
            lat_V, lon_V, _ = _read_lat_lon_2d(dss["vo"], "vo")

            dlat_med = float(np.nanmedian(np.diff(lat_T, axis=0)))
            dlon_med = float(np.nanmedian(((np.diff(lon_T, axis=1) + 180.0) % 360.0) - 180.0))
            j_pole_sign = 1.0 if dlat_med >= 0.0 else -1.0
            i_east_sign = 1.0 if dlon_med >= 0.0 else -1.0
            lat_dir_str = "S->N" if j_pole_sign > 0 else "N->S"

            halo_sl, per_x, dx_typ = _detect_halo_and_periodic(lat_T, lon_T)
            j_slice, col_slices, loc_per_x = _extract_local_patch_spec(lat_T, lon_T, sec_spec["w_xyz"], halo_sl, per_x)
            j_slice_u, col_slices_u = _clamp_patch_slices(lat_U.shape, j_slice, col_slices)
            j_slice_v, col_slices_v = _clamp_patch_slices(lat_V.shape, j_slice, col_slices)
            j_u_off = j_slice_u.start - j_slice.start
            j_v_off = j_slice_v.start - j_slice.start

            latT_loc = _slice_2d_patch(lat_T, j_slice, col_slices)
            lonT_loc = _slice_2d_patch(lon_T, j_slice, col_slices)
            latU_loc = _slice_2d_patch(lat_U, j_slice_u, col_slices_u)
            lonU_loc = _slice_2d_patch(lon_U, j_slice_u, col_slices_u)
            latV_loc = _slice_2d_patch(lat_V, j_slice_v, col_slices_v)
            lonV_loc = _slice_2d_patch(lon_V, j_slice_v, col_slices_v)

            # Classify A-grid / B-grid / C-grid safely (handles shape mismatches like MRI-ESM2-0)
            if latU_loc.shape != latT_loc.shape or latV_loc.shape != latT_loc.shape:
                if latU_loc.shape == latV_loc.shape:
                    d_UV = float(np.nanmedian(np.rad2deg(arc_dist_rad(ll_to_xyz(lonU_loc, latU_loc), ll_to_xyz(lonV_loc, latV_loc)))))
                    grid_type = "B-grid" if d_UV < 0.08 * dx_typ else "C-grid"
                else:
                    grid_type = "C-grid"
            else:
                d_TU = float(np.nanmedian(np.rad2deg(arc_dist_rad(ll_to_xyz(lonT_loc, latT_loc), ll_to_xyz(lonU_loc, latU_loc)))))
                d_TV = float(np.nanmedian(np.rad2deg(arc_dist_rad(ll_to_xyz(lonT_loc, latT_loc), ll_to_xyz(lonV_loc, latV_loc)))))
                d_UV = float(np.nanmedian(np.rad2deg(arc_dist_rad(ll_to_xyz(lonU_loc, latU_loc), ll_to_xyz(lonV_loc, latV_loc)))))
                if d_TU < 0.08 * dx_typ and d_TV < 0.08 * dx_typ:
                    grid_type = "A-grid"
                elif d_UV < 0.08 * dx_typ:
                    grid_type = "B-grid"
                else:
                    grid_type = "C-grid"

            edges, max_snap_deg = _solve_staircase_native(
                latT_loc, lonT_loc, latU_loc, lonU_loc, latV_loc, lonV_loc,
                grid_type, is_grid_vel, sec_spec, loc_per_x,
                i_east_sign=i_east_sign, j_pole_sign=j_pole_sign,
                j_u_off=j_u_off, j_v_off=j_v_off,
            )
            ns = len(edges)
            nz = len(z_c)
            dl_arr = np.array([e["dl_m"] for e in edges], dtype=np.float64)
            lon_s = np.array([e["lon"] for e in edges], dtype=np.float64)
            lat_s = np.array([e["lat"] for e in edges], dtype=np.float64)
            dist_km = np.cumsum(dl_arr) / 1000.0 - 0.5 * dl_arr / 1000.0
            areas_2d = dz_eff[:, None] * dl_arr[None, :]
            halo_str = f"{halo_sl.start}:{halo_sl.stop}"
            grid_desc = f"{geom_k}/{grid_type}/{lat_dir_str}/{'grid_xy' if is_grid_vel else 'geo_en'}/halo={halo_str}"

            # Handle auxiliary salinity grid if so shape differs from thetao (e.g. GFDL-CM4: so=1deg_gr, T/U/V=0.25deg_gn)
            so_same_grid = (lat_S.shape == lat_T.shape)
            if so_same_grid:
                j_slice_s, col_slices_s = j_slice, col_slices
            else:
                halo_s, per_xs, _ = _detect_halo_and_periodic(lat_S, lon_S)
                j_slice_s, col_slices_s, _ = _extract_local_patch_spec(lat_S, lon_S, sec_spec["w_xyz"], halo_s, per_xs)
                latS_loc = _slice_2d_patch(lat_S, j_slice_s, col_slices_s)
                lonS_loc = _slice_2d_patch(lon_S, j_slice_s, col_slices_s)
                tree_s = cKDTree(ll_to_xyz(lonS_loc, latS_loc).reshape(-1, 3))
                k_nb = min(4, latS_loc.size)
                _, flat_idx = tree_s.query(ll_to_xyz(lon_s, lat_s), k=k_nb, workers=-1)
                if k_nb == 1:
                    flat_idx = flat_idx[:, None]
                sj_k, si_k = np.unravel_index(np.asarray(flat_idx, dtype=np.int64), latS_loc.shape)
                grid_desc += f"/so_mapped_{lat_S.shape[0]}x{lat_S.shape[1]}"

            if not dry_run:
                t0_j = np.array([e["t0"][0] for e in edges])
                t0_i = np.array([e["t0"][1] for e in edges])
                t1_j = np.array([e["t1"][0] for e in edges])
                t1_i = np.array([e["t1"][1] for e in edges])
                u0_j = np.array([e["u0"][0] for e in edges])
                u0_i = np.array([e["u0"][1] for e in edges])
                u1_j = np.array([e["u1"][0] for e in edges])
                u1_i = np.array([e["u1"][1] for e in edges])
                v0_j = np.array([e["v0"][0] for e in edges])
                v0_i = np.array([e["v0"][1] for e in edges])
                v1_j = np.array([e["v1"][0] for e in edges])
                v1_i = np.array([e["v1"][1] for e in edges])
                w_u = np.array([e["w_u"] for e in edges], dtype=np.float32)[None, None, :]
                w_v = np.array([e["w_v"] for e in edges], dtype=np.float32)[None, None, :]

                res_store = make_empty_series(nt, nz, ns, save_transect)
                for i0 in range(0, nt, batch_months):
                    i1 = min(nt, i0 + batch_months)
                    T_p = read_time_batch_indices(dss["thetao"].variables["thetao"], tidx["thetao"][i0:i1], z_slices["thetao"], j_slice, col_slices)
                    S_p = read_time_batch_indices(dss["so"].variables["so"], tidx["so"][i0:i1], z_slices["so"], j_slice_s, col_slices_s)
                    U_p = read_time_batch_indices(dss["uo"].variables["uo"], tidx["uo"][i0:i1], z_slices["uo"], j_slice_u, col_slices_u)
                    V_p = read_time_batch_indices(dss["vo"].variables["vo"], tidx["vo"][i0:i1], z_slices["vo"], j_slice_v, col_slices_v)

                    # Coast-wall mask: require both adjacent T cells (and mapped S) to be ocean
                    T0, T1 = T_p[:, :, t0_j, t0_i], T_p[:, :, t1_j, t1_i]
                    wet_T = np.isfinite(T0) & np.isfinite(T1)
                    Tb = np.where(wet_T, np.float32(0.5) * (T0 + T1), np.nan)
                    if so_same_grid:
                        S0, S1 = S_p[:, :, t0_j, t0_i], S_p[:, :, t1_j, t1_i]
                        wet_S = np.isfinite(S0) & np.isfinite(S1)
                        Sb = np.where(wet_S, np.float32(0.5) * (S0 + S1), np.nan)
                    else:
                        S_cand = S_p[:, :, sj_k, si_k]  # (bt, nz, ns, k_nb)
                        fin_s = np.isfinite(S_cand)
                        first_idx = np.argmax(fin_s, axis=-1)
                        has_s = np.any(fin_s, axis=-1)
                        S_pick = np.take_along_axis(S_cand, first_idx[..., None], axis=-1)[..., 0]
                        Sb = np.where(has_s, S_pick, np.nan)
                    wet_face = wet_T & np.isfinite(Sb)
                    Tb = np.where(wet_face, Tb, np.nan)
                    Sb = np.where(wet_face, Sb, np.nan)
                    if t_offset != 0.0:
                        Tb = Tb + np.float32(t_offset)
                    if s_scale != 1.0:
                        Sb = Sb * np.float32(s_scale)

                    if grid_type == "B-grid":
                        # No-slip coastal vertex boundary: land corner u,v = 0 -> 0.5 * u_wet
                        def bgrid_vel_mean(A, jA, iA, jB, iB):
                            a, b = A[:, :, jA, iA], A[:, :, jB, iB]
                            fa, fb = np.isfinite(a), np.isfinite(b)
                            s = np.where(fa, a, np.float32(0.0)) + np.where(fb, b, np.float32(0.0))
                            return np.where(fa | fb, np.float32(0.5) * s, np.nan)
                        ub = bgrid_vel_mean(U_p, u0_j, u0_i, u1_j, u1_i)
                        vb = bgrid_vel_mean(V_p, v0_j, v0_i, v1_j, v1_i)
                    elif grid_type == "C-grid":
                        ub = U_p[:, :, u0_j, u0_i]
                        vb = V_p[:, :, v0_j, v0_i]
                    else:
                        def strict_vel_mean(A, jA, iA, jB, iB):
                            a, b = A[:, :, jA, iA], A[:, :, jB, iB]
                            return np.where(np.isfinite(a) & np.isfinite(b), np.float32(0.5) * (a + b), np.nan)
                        ub = strict_vel_mean(U_p, u0_j, u0_i, u1_j, u1_i)
                        vb = strict_vel_mean(V_p, v0_j, v0_i, v1_j, v1_i)

                    vnb = np.where(np.isfinite(ub) & (w_u != 0), w_u * ub, np.where(w_u == 0, 0.0, np.nan)) + \
                          np.where(np.isfinite(vb) & (w_v != 0), w_v * vb, np.where(w_v == 0, 0.0, np.nan))
                    need_u = w_u != 0
                    need_v = w_v != 0
                    vnb = np.where((need_u & ~np.isfinite(ub)) | (need_v & ~np.isfinite(vb)), np.nan, vnb)

                    bres = integrate_flux_batch(vnb, Tb, Sb, areas_2d, tref, sref, rho0, cp)
                    accumulate_batch(res_store, bres, i0, i1, vnb, Tb, Sb)
            else:
                res_store = None

        mem_id = str(getattr(dss["thetao"], "variant_label", PREFERRED_MEMBER.get(model, "unknown")))
        meta = {
            "model": model, "grid_mode": "native", "grid_desc": grid_desc,
            "grid_geom": geom_k, "grid_type": grid_type, "lat_dir": lat_dir_str,
            "halo_str": halo_str, "nz": nz, "n_edges": ns, "max_snap_deg": max_snap_deg,
            "member_id": mem_id, "depth_audit": z_conv,
            "years": years, "months": months, "z_m": z_c, "dz_m": dz_eff,
            "lon_s": lon_s, "lat_s": lat_s, "dist_km": dist_km,
            "stair_len_km": float(np.sum(dl_arr) / 1000.0),
        }
        return meta, res_store
    finally:
        for d in dss.values():
            d.close()


# ===================== Regrid Engine =====================
GEO_REGULAR_MODELS = {
    "AWI-CM-1-1-MR", "CAS-ESM2-0", "E3SM-1-0", "E3SM-1-1", "E3SM-1-1-ECA",
    "GISS-E2-1-G", "INM-CM4-8", "INM-CM5-0", "KIOST-ESM", "MCM-UA-1-0",
}


def compute_section_regrid(model, sec_spec, exp="ssp585", regrid_root=REGRID_ROOT,
                           zmin=0.0, zmax=None, tref=0.0, sref=34.8, rho0=1026.0, cp=3996.0,
                           start_year=None, end_year=None, batch_months=48, save_transect=False, dry_run=False):
    paths = {}
    for v in VARS_4:
        p = select_regrid_file(regrid_root, exp, v, model)
        if not p:
            raise FileNotFoundError(f"Missing regridded {v} for {model} under {regrid_root}")
        paths[v] = p

    dss = {v: nc.Dataset(paths[v], "r") for v in VARS_4}
    try:
        uo_std = str(getattr(dss["uo"].variables["uo"], "standard_name", "")).lower()
        unrot_warn = ("x_velocity" in uo_std) and (model not in GEO_REGULAR_MODELS)

        years, months, tidx = align_four_var_times(dss, start_year=start_year, end_year=end_year)
        nt = len(years)
        z_c, dz_eff, _, z_active, z_conv = extract_depth_bounds(dss["thetao"], "thetao", zmin=zmin, zmax=zmax)
        z_slices = {}
        for v in VARS_4:
            _, _, zo_v, za_v, _ = extract_depth_bounds(dss[v], v, zmin=zmin, zmax=zmax)
            z_slices[v] = zo_v[za_v]
        t_offset, s_scale = _get_ts_unit_transform(dss["thetao"], dss["so"])

        lat = np.asarray(dss["thetao"].variables["lat"][:], dtype=np.float64)
        lon = np.asarray(dss["thetao"].variables["lon"][:], dtype=np.float64) % 360.0
        dlat = float(np.median(np.abs(np.diff(lat))))
        dlon = float(np.median(np.abs(np.diff(lon))))
        lon_adj = ((lon + 180.0) % 360.0) - 180.0

        kind = sec_spec["kind"]
        if kind == "meridional":
            target_lon = ((sec_spec["lon"] + 180.0) % 360.0) - 180.0
            i_lon = int(np.argmin(np.abs(lon_adj - target_lon)))
            la0, la1 = sec_spec["lat_range"]
            j_idx = np.flatnonzero((lat >= la0) & (lat <= la1))
            dl_arr = np.full(len(j_idx), R_EARTH * np.deg2rad(dlat), dtype=np.float64)
            lon_s = np.full(len(j_idx), lon[i_lon], dtype=np.float64)
            lat_s = lat[j_idx]
            sgn = 1.0 if sec_spec["n_want"][0] >= 0 else -1.0
            sampling_mode = "slice_meridional"
        elif kind == "zonal":
            target_lat = sec_spec["lat"]
            j_lat = int(np.argmin(np.abs(lat - target_lat)))
            lo0, lo1 = sec_spec["lon_range"]
            lo0_w, lo1_w = ((lo0 + 180.0) % 360.0) - 180.0, ((lo1 + 180.0) % 360.0) - 180.0
            if lo0_w <= lo1_w:
                i_idx = np.flatnonzero((lon_adj >= lo0_w) & (lon_adj <= lo1_w))
            else:
                i_idx = np.flatnonzero((lon_adj >= lo0_w) | (lon_adj <= lo1_w))
            i_idx = i_idx[np.argsort(((lon[i_idx] - (lo0 % 360.0)) % 360.0))]
            dl_arr = np.full(len(i_idx), R_EARTH * np.cos(np.deg2rad(lat[j_lat])) * np.deg2rad(dlon), dtype=np.float64)
            lon_s = lon[i_idx]
            lat_s = np.full(len(i_idx), lat[j_lat], dtype=np.float64)
            sgn = 1.0 if sec_spec["n_want"][1] >= 0 else -1.0
            sampling_mode = "slice_zonal"
        else:
            step_km = max(10.0, 0.5 * dlat * 111.0)
            n_samp = max(8, int(round(sec_spec["length_km"] / step_km)))
            s_xyz = slerp_pts(sec_spec["p0_xyz"], sec_spec["p1_xyz"], n_samp)
            edges_xyz = slerp_pts(sec_spec["p0_xyz"], sec_spec["p1_xyz"], n_samp + 1)
            dl_arr = np.array([arc_dist_rad(edges_xyz[k], edges_xyz[k + 1]) * R_EARTH for k in range(n_samp)])
            lon_s, lat_s = xyz_to_ll(s_xyz)
            tE_s, tN_s = vec_to_en(edges_xyz[1:] - edges_xyz[:-1], s_xyz)
            nE_s = -sec_spec["hand"] * tN_s
            nN_s = sec_spec["hand"] * tE_s
            j_nn = np.array([int(np.argmin(np.abs(lat - la))) for la in lat_s], dtype=np.int64)
            i_nn = np.array([int(np.argmin(np.abs(((lon - lo + 180.0) % 360.0) - 180.0))) for lo in lon_s], dtype=np.int64)
            sampling_mode = "oblique_nn"

        ns = len(dl_arr)
        nz = len(z_c)
        dist_km = np.cumsum(dl_arr) / 1000.0 - 0.5 * dl_arr / 1000.0
        areas_2d = dz_eff[:, None] * dl_arr[None, :]

        if not dry_run:
            res_store = make_empty_series(nt, nz, ns, save_transect)

            def read_reg_var(vname, ti_b):
                vo = dss[vname].variables[vname]
                is_contig_t = len(ti_b) == 1 or np.all(np.diff(ti_b) == 1)
                t_arg = slice(int(ti_b[0]), int(ti_b[-1]) + 1) if is_contig_t else ti_b
                zs = z_slices[vname]
                z_is_contig = len(zs) == 1 or np.all(np.diff(zs) == 1)
                z_arg = slice(int(zs[0]), int(zs[-1]) + 1) if z_is_contig else slice(None)
                if not is_contig_t and not z_is_contig:
                    z_arg = slice(None)

                if sampling_mode == "slice_meridional":
                    j_lo, j_hi = int(j_idx.min()), int(j_idx.max()) + 1
                    sub = vo[t_arg, z_arg, j_lo:j_hi, i_lon]
                    arr = np.asarray(sub.filled(np.nan) if np.ma.isMaskedArray(sub) else sub, dtype=np.float32)
                    arr = arr[:, :, j_idx - j_lo]
                elif sampling_mode == "slice_zonal":
                    sub = vo[t_arg, z_arg, j_lat, :]
                    arr = np.asarray(sub.filled(np.nan) if np.ma.isMaskedArray(sub) else sub, dtype=np.float32)
                    arr = arr[:, :, i_idx]
                else:
                    j0, j1 = int(j_nn.min()), int(j_nn.max()) + 1
                    raw = vo[t_arg, z_arg, j0:j1, :]
                    arr_full = np.asarray(raw.filled(np.nan) if np.ma.isMaskedArray(raw) else raw, dtype=np.float32)
                    arr = arr_full[:, :, j_nn - j0, i_nn]

                if not z_is_contig:
                    arr = arr[:, zs, :]
                arr[np.abs(arr) > 1e10] = np.nan
                return arr

            for i0 in range(0, nt, batch_months):
                i1 = min(nt, i0 + batch_months)
                Tb = read_reg_var("thetao", tidx["thetao"][i0:i1])
                Sb = read_reg_var("so", tidx["so"][i0:i1])
                if t_offset != 0.0:
                    Tb = Tb + np.float32(t_offset)
                if s_scale != 1.0:
                    Sb = Sb * np.float32(s_scale)
                if sampling_mode == "slice_meridional":
                    vnb = sgn * read_reg_var("uo", tidx["uo"][i0:i1])
                elif sampling_mode == "slice_zonal":
                    vnb = sgn * read_reg_var("vo", tidx["vo"][i0:i1])
                else:
                    ub = read_reg_var("uo", tidx["uo"][i0:i1])
                    vb = read_reg_var("vo", tidx["vo"][i0:i1])
                    vnb = ub * nE_s[None, None, :] + vb * nN_s[None, None, :]

                bres = integrate_flux_batch(vnb, Tb, Sb, areas_2d, tref, sref, rho0, cp)
                accumulate_batch(res_store, bres, i0, i1, vnb, Tb, Sb)
        else:
            res_store = None

        mem_id = str(getattr(dss["thetao"], "variant_label", PREFERRED_MEMBER.get(model, "unknown")))
        meta = {
            "model": model, "grid_mode": "regrid",
            "grid_desc": f"1deg_r360x180/{sampling_mode}" + ("/WARN_UNROTATED_CURV" if unrot_warn else ""),
            "grid_geom": "regular_1d", "grid_type": sampling_mode, "lat_dir": "S->N",
            "halo_str": "none", "nz": nz, "n_edges": ns, "max_snap_deg": 0.5,
            "member_id": mem_id, "depth_audit": z_conv,
            "years": years, "months": months, "z_m": z_c, "dz_m": dz_eff,
            "lon_s": lon_s, "lat_s": lat_s, "dist_km": dist_km,
            "stair_len_km": float(np.sum(dl_arr) / 1000.0),
            "unrotated_warning": unrot_warn,
        }
        return meta, res_store
    finally:
        for d in dss.values():
            d.close()


# ===================== Save NetCDF4 & Summary CSV =====================
def save_section_nc(out_path, sec_spec, meta, res_store, args):
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    part_path = out_path + ".part"
    if os.path.exists(part_path):
        os.remove(part_path)

    years, months = meta["years"], meta["months"]
    u_yrs = np.unique(years)
    u_yrs = np.array([y for y in u_yrs if np.sum(years == y) >= 10], dtype=np.int32)
    if len(u_yrs) == 0:
        u_yrs = np.unique(years).astype(np.int32)

    flux_keys = ("VT_net", "VT_inflow", "VT_outflow", "OHT_net", "OHT_inflow", "OHT_outflow",
                 "OFT_net", "OFT_inflow", "OFT_outflow", "T_mean", "S_mean", "area_m2")
    units_map = {
        "VT_net": "Sv", "VT_inflow": "Sv", "VT_outflow": "Sv",
        "OHT_net": "TW", "OHT_inflow": "TW", "OHT_outflow": "TW",
        "OFT_net": "mSv", "OFT_inflow": "mSv", "OFT_outflow": "mSv",
        "T_mean": "degC", "S_mean": "psu", "area_m2": "m2",
    }

    with nc.Dataset(part_path, "w", format="NETCDF4") as ds:
        ds.setncattr("section_name", sec_spec["name"])
        ds.setncattr("section_description", sec_spec["desc"])
        ds.setncattr("model", meta["model"])
        ds.setncattr("member_id", meta["member_id"])
        ds.setncattr("grid_mode", meta["grid_mode"])
        ds.setncattr("grid_detail", meta["grid_desc"])
        ds.setncattr("grid_j_direction", meta.get("lat_dir", "N/A"))
        ds.setncattr("max_velocity_snap_deg", float(meta.get("max_snap_deg", 0.0)))
        ds.setncattr("depth_range_m", f"[{float(args.zmin):g}, {'bottom' if args.zmax is None else f'{args.zmax:g}'}]")
        ds.setncattr("depth_unit_audit", meta["depth_audit"])
        ds.setncattr("T_ref_degC", float(args.tref))
        ds.setncattr("S_ref_psu", float(args.sref))
        ds.setncattr("rho0_kg_m3", float(args.rho0))
        ds.setncattr("cp_J_kg_K", float(args.cp))
        ds.setncattr("normal_target_EN", f"({sec_spec['n_want'][0]:+.3f}, {sec_spec['n_want'][1]:+.3f})")
        ds.setncattr("section_chord_length_km", float(sec_spec["length_km"]))
        ds.setncattr("section_stair_length_km", float(meta["stair_len_km"]))

        ds.createDimension("time", len(years))
        ds.createDimension("year", len(u_yrs))
        ds.createDimension("z", len(meta["z_m"]))
        ds.createDimension("station", len(meta["dist_km"]))

        for dn, arr, u_str in (
            ("year", u_yrs, "year"),
            ("time_year", years.astype(np.int32), "year"),
            ("time_month", months.astype(np.int32), "month"),
            ("z", meta["z_m"], "m"),
            ("dz", meta["dz_m"], "m"),
            ("dist_km", meta["dist_km"], "km"),
            ("lon", meta["lon_s"], "degrees_east"),
            ("lat", meta["lat_s"], "degrees_north"),
        ):
            dim = "time" if dn.startswith("time_") else ("z" if dn in ("z", "dz") else ("station" if dn in ("dist_km", "lon", "lat") else "year"))
            v = ds.createVariable(dn, "i4" if "i" in str(arr.dtype) else "f8", (dim,))
            v.setncattr("units", u_str)
            v[:] = arr

        for k in flux_keys:
            vm = ds.createVariable(k, "f8", ("time",))
            vm.setncattr("units", units_map[k])
            vm[:] = res_store[k]

            va = ds.createVariable(f"{k}_annual", "f8", ("year",))
            va.setncattr("units", units_map[k])
            ann = np.array([np.nanmean(res_store[k][years == y]) for y in u_yrs], dtype=np.float64)
            va[:] = ann

        if "_T_sum" in res_store:
            for nm, sk, ck, u_s in (
                ("T_clim", "_T_sum", "_cnt_ts", "degC"),
                ("S_clim", "_S_sum", "_cnt_ts", "psu"),
                ("vn_clim", "_vn_sum", "_cnt_vn", "m s-1"),
            ):
                cnt = res_store[ck]
                clim = np.where(cnt > 0, res_store[sk] / np.where(cnt > 0, cnt, 1.0), np.nan)
                vc = ds.createVariable(nm, "f4", ("z", "station"), zlib=True, complevel=1, fill_value=np.float32(1e20))
                vc.setncattr("units", u_s)
                vc[:] = np.where(np.isfinite(clim), clim, np.float32(1e20))

    os.replace(part_path, out_path)


def summarize_series(meta, res_store, ty0, ty1):
    yrs = meta["years"]
    u_yrs = np.array([y for y in np.unique(yrs) if np.sum(yrs == y) >= 10], dtype=float)
    if len(u_yrs) == 0:
        u_yrs = np.unique(yrs).astype(float)

    row = {
        "model": meta["model"], "grid": meta["grid_mode"], "member": meta["member_id"],
        "n_months": len(yrs), "y_start": int(yrs.min()), "y_end": int(yrs.max()),
        "grid_desc": meta["grid_desc"],
    }
    for k in ("VT_net", "VT_inflow", "VT_outflow", "OHT_net", "OHT_inflow", "OHT_outflow",
              "OFT_net", "OFT_inflow", "OFT_outflow", "T_mean", "S_mean"):
        row[f"{k}_mean"] = float(np.nanmean(res_store[k]))
        ann = np.array([np.nanmean(res_store[k][yrs == y]) for y in u_yrs])
        ok = (u_yrs >= ty0) & (u_yrs <= ty1) & np.isfinite(ann)
        row[f"{k}_tr_{ty0}_{ty1}_per_dec"] = (
            float(10.0 * stats.linregress(u_yrs[ok], ann[ok]).slope) if np.sum(ok) >= 8 else np.nan
        )
    return row


def main():
    ap = argparse.ArgumentParser(
        description="CMIP6 Universal Ocean Section Transport Analyzer (Native & Regridded VT/OHT/OFT)",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    ap.add_argument("--section", default=None, help="Preset section: BSO, FS, BERING, DAVIS, DENMARK")
    ap.add_argument("--name", default=None, help="Output section name tag")
    ap.add_argument("--lon", type=float, default=None, help="Meridional section longitude (use with --lat-range)")
    ap.add_argument("--lat-range", type=float, nargs=2, default=None, metavar=("LAT0", "LAT1"))
    ap.add_argument("--lat", type=float, default=None, help="Zonal section latitude (use with --lon-range)")
    ap.add_argument("--lon-range", type=float, nargs=2, default=None, metavar=("LON0", "LON1"))
    ap.add_argument("--p0", type=float, nargs=2, default=None, metavar=("LON0", "LAT0"), help="Oblique start point")
    ap.add_argument("--p1", type=float, nargs=2, default=None, metavar=("LON1", "LAT1"), help="Oblique end point")
    ap.add_argument("--flip-normal", action="store_true", help="Flip positive transport normal direction")

    ap.add_argument("--zmin", type=float, default=0.0, help="Upper depth bound in meters (default: 0)")
    ap.add_argument("--zmax", type=float, default=None, help="Lower depth bound in meters (default: bottom)")
    ap.add_argument("--tref", type=float, default=0.0, help="Reference temperature degC (default: 0.0)")
    ap.add_argument("--sref", type=float, default=34.8, help="Reference salinity psu (default: 34.8)")
    ap.add_argument("--rho0", type=float, default=1026.0, help="Seawater density kg/m^3 (default: 1026)")
    ap.add_argument("--cp", type=float, default=3996.0, help="Specific heat J/kg/K (default: 3996)")

    ap.add_argument("--grid", choices=["native", "regrid", "both"], default="native",
                    help="Grid engine: native (recommended at high lat), regrid, or both")
    ap.add_argument("--exp", default="ssp585", help="CMIP6 experiment (default: ssp585)")
    ap.add_argument("--models", nargs="+", default=["ALL"], help="Model names or ALL (default: ALL)")
    ap.add_argument("--member", default=None, help="Preferred member_id")
    ap.add_argument("--start-year", type=int, default=None, help="Start year filter")
    ap.add_argument("--end-year", type=int, default=None, help="End year filter")
    ap.add_argument("--trend-years", type=int, nargs=2, default=[2050, 2099], metavar=("Y0", "Y1"))
    ap.add_argument("--native-root", default=NATIVE_ROOT)
    ap.add_argument("--regrid-root", default=REGRID_ROOT)
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR)
    ap.add_argument("--batch-months", type=int, default=48)
    ap.add_argument("--save-transect", action="store_true", help="Save 2D climatological T_clim/S_clim/vn_clim(z, s)")
    ap.add_argument("--dry-run", action="store_true", help="Audit grids, depth units, staggering, and paths without reading 4D flux data")
    args = ap.parse_args()

    sec_spec = parse_section_spec(args)
    if len(args.models) == 1 and args.models[0].upper() == "ALL":
        models = discover_common_models(args.grid, args.native_root, args.regrid_root, args.exp)
    else:
        models = args.models

    print("====================================================================================")
    print(f" CMIP6 Section Transport | Section={sec_spec['name']} ({sec_spec['desc']})")
    print(f" Depth=[{args.zmin:g}, {'bottom' if args.zmax is None else f'{args.zmax:g}'}] m | "
          f"Tref={args.tref} C | Sref={args.sref} psu | grid={args.grid} | models={len(models)}"
          + (" | DRY-RUN" if args.dry_run else ""))
    print(f" Great-circle length={sec_spec['length_km']:.1f} km | target_normal(E,N)=({sec_spec['n_want'][0]:+.2f},{sec_spec['n_want'][1]:+.2f})")
    print("====================================================================================\n", flush=True)

    modes_to_run = ["native", "regrid"] if args.grid == "both" else [args.grid]
    rows_by_mode = {gm: [] for gm in modes_to_run}

    if args.dry_run:
        print(f"{'Model':<18} {'Mode':<6} {'Member':<10} {'Years':<11} {'Geom':<15} {'Stag':<7} {'LDir':<12} {'Halo':<7} {'DepthAudit':<22} {'nz':>3} {'nEd':>4} {'StairKm':>8} {'SnapDeg':>7}", flush=True)
        print("-" * 140, flush=True)
        ok_cnt, fail_cnt = 0, 0
        for m in models:
            for gm in modes_to_run:
                try:
                    if gm == "native":
                        meta, _ = compute_section_native(
                            m, sec_spec, exp=args.exp, native_root=args.native_root,
                            zmin=args.zmin, zmax=args.zmax, start_year=args.start_year,
                            end_year=args.end_year, preferred_member=args.member, dry_run=True,
                        )
                    else:
                        meta, _ = compute_section_regrid(
                            m, sec_spec, exp=args.exp, regrid_root=args.regrid_root,
                            zmin=args.zmin, zmax=args.zmax, start_year=args.start_year,
                            end_year=args.end_year, dry_run=True,
                        )
                    yr_rng = f"{int(meta['years'].min())}-{int(meta['years'].max())}"
                    print(
                        f"{m:<18} {gm:<6} {meta['member_id']:<10} {yr_rng:<11} {meta['grid_geom']:<15} "
                        f"{meta['grid_type']:<7} {meta['lat_dir']:<12} {meta['halo_str']:<7} "
                        f"{meta['depth_audit']:<22} {meta['nz']:>3} {meta['n_edges']:>4} "
                        f"{meta['stair_len_km']:>8.1f} {meta['max_snap_deg']:>7.3f}",
                        flush=True,
                    )
                    ok_cnt += 1
                except Exception as exc:
                    print(f"[FAIL {gm:<6}] {m}: {exc}", flush=True)
                    fail_cnt += 1
        print(f"\n[DRY-RUN SUMMARY] passed={ok_cnt}, failed={fail_cnt}", flush=True)
        return

    for m in models:
        pair_res = {}
        for gm in modes_to_run:
            t0 = time.time()
            try:
                if gm == "native":
                    meta, res = compute_section_native(
                        m, sec_spec, exp=args.exp, native_root=args.native_root,
                        zmin=args.zmin, zmax=args.zmax, tref=args.tref, sref=args.sref,
                        rho0=args.rho0, cp=args.cp, start_year=args.start_year, end_year=args.end_year,
                        preferred_member=args.member, batch_months=args.batch_months,
                        save_transect=args.save_transect,
                    )
                else:
                    meta, res = compute_section_regrid(
                        m, sec_spec, exp=args.exp, regrid_root=args.regrid_root,
                        zmin=args.zmin, zmax=args.zmax, tref=args.tref, sref=args.sref,
                        rho0=args.rho0, cp=args.cp, start_year=args.start_year, end_year=args.end_year,
                        batch_months=args.batch_months, save_transect=args.save_transect,
                    )
                out_nc = os.path.join(args.out_dir, f"{sec_spec['name']}_{gm}_{m}.nc")
                save_section_nc(out_nc, sec_spec, meta, res, args)
                srow = summarize_series(meta, res, args.trend_years[0], args.trend_years[1])
                rows_by_mode[gm].append(srow)
                pair_res[gm] = (meta, srow)
                dt = time.time() - t0
                warn_s = " [WARN: unrotated curvilinear uo/vo!]" if meta.get("unrotated_warning") else ""
                print(
                    f"  [{gm:6s}] {m:16s} ({meta['member_id']}) | VT_in={srow['VT_inflow_mean']:6.2f} Sv, "
                    f"VT_out={srow['VT_outflow_mean']:6.2f} Sv, VT_net={srow['VT_net_mean']:+6.2f} Sv | "
                    f"OHT_in={srow['OHT_inflow_mean']:6.1f} TW, OFT_in={srow['OFT_inflow_mean']:+6.1f} mSv, "
                    f"OFT_net={srow['OFT_net_mean']:+6.1f} mSv | T={srow['T_mean_mean']:5.2f}C, "
                    f"S={srow['S_mean_mean']:5.2f} | {dt:.1f}s{warn_s}",
                    flush=True,
                )
            except Exception as exc:
                print(f"  [FAIL {gm:6s}] {m}: {exc}", flush=True)

        if args.grid == "both" and "native" in pair_res and "regrid" in pair_res:
            rn, rr = pair_res["native"][1], pair_res["regrid"][1]
            print(
                f"    --> COMPARE {m:14s}: dVT_in={rr['VT_inflow_mean']-rn['VT_inflow_mean']:+.2f} Sv | "
                f"dOHT_in={rr['OHT_inflow_mean']-rn['OHT_inflow_mean']:+.1f} TW | "
                f"dOFT_in={rr['OFT_inflow_mean']-rn['OFT_inflow_mean']:+.1f} mSv",
                flush=True,
            )

    for gm, rows in rows_by_mode.items():
        if not rows:
            continue
        csv_path = os.path.join(args.out_dir, f"summary_{sec_spec['name']}_{gm}.csv")
        os.makedirs(os.path.dirname(csv_path) or ".", exist_ok=True)
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\n[SAVED CSV] {csv_path} ({len(rows)} models)", flush=True)


if __name__ == "__main__":
    main()
