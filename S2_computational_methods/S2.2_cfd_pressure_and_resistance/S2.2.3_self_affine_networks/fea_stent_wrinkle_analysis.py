"""
=====================================================================
 fea_stent_wrinkle_analysis.py
=====================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization - self-affine networks

Supplementary Information, Section S2.2.3 (Self-affine networks).

Standalone, single-file per-wrinkle analysis for the FEA-generated
self-affine seal-zone geometries. It isolates each wrinkle in one
cross-section and computes the per-wrinkle dimensionless flow rate Q*
(Eq. S18) plotted in Fig. 2.

WHAT IT DOES
------------
Given one XFlow .vtu and three matching STL surfaces:
    fabric  - the stent graft fabric
    artery  - the artery wall
    ringC   - the nitinol skeleton ring whose contact angles
              define the wrinkle boundaries
and a target z-fraction along the stent (e.g. 0.86 = "86 percent of
the way along"), the script:

    1. Trims the VTU to the stent axial extent.
    2. Keeps only CFD cells in the endoleak region (between fabric
       and artery) by ray-testing each cell center back to the
       device axis and requiring the segment to intersect the
       fabric STL, then pruning any cells whose centers fall
       inside the closed fabric surface.
    3. Picks a target slice plane z0 from the axial fraction.
    4. Fits the artery inner circle at z0 (center + reference
       radius r_ref).
    5. Slices Ring C at z0 and angle-clusters the contact points
       into discrete "Ring C hits". Sectors between adjacent hits
       become individual wrinkles.
    6. Per wrinkle:
         lambda    = chord length on the inner artery circle
                     between the sector's two boundary angles
         h0        = robust mean of (r_ref - t_first_contact)
                     across N_RAYS rays cast through the sector,
                     halved to match manuscript convention
         avg_velocity         = nanmean(VelocityModule on slab cells)
         avg_total_pressure   = nanmean(TotalPressure  on slab cells)
       where the slab is z0 +/- SLAB_HALF_MM.
    7. Writes one CSV row of per-wrinkle ingredients plus a diagnostic PNG.

SCOPE: SINGLE-PLANE INGREDIENT EXTRACTOR
----------------------------------------
This script is an INGREDIENT extractor only. It reports, per Ring-C sector
at one plane: lambda, h0, average velocity, and average total pressure. It
does NOT compute Q* (Eq. S18), and it does NOT apply the two manual steps
that produced the Fig. 2 self-affine points:

    * splitting through-flow sectors that contain more than one wrinkle, and
    * EXCLUDING wrinkles that sit entirely between Ring-C struts (these are
      stagnant, with very low velocity, and are a distinct flow regime).

Those steps, the reference pressure, and the Eq. S18 evaluation were done in
the figure spreadsheet that accompanies this folder
(j130_2p0_sector_stats_86pct.xlsx); see the README. The split point uses a
Fourier-minimum of the wall-to-stent gap profile (the method the manuscript
describes); the README gives the algorithm. The raw per-sector output of this
script shows both populations (through-flow and low-velocity contained) before
pruning.

USAGE
-----
    python fea_stent_wrinkle_analysis.py \\
        --vtu     path/to/case.vtu \\
        --fabric  path/to/fabric.stl \\
        --artery  path/to/artery.stl \\
        --ringC   path/to/ringC.stl \\
        --pct     0.86 \\
        --out     j31_wrinkles.csv

The STLs are in millimetres. The XFlow .vtu is in metres, so it is
scaled to millimetres on load by --vtu-scale (default 1000.0) to share
the STL frame.

REQUIRED VTU FIELDS (cell-data)
-------------------------------
    - VelocityModule  (or 3-component Velocity, in which case the
      script computes the magnitude itself)
    - TotalPressure
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge

import pyvista as pv
from pyvista import _vtk as vtk


# =====================================================================
# Tunable defaults (override on the command line where appropriate)
# =====================================================================

TRIM_FRAC      = 0.02   # +/- 2% trim off each end of stent z-span
SLAB_HALF_MM   = 0.10   # half-thickness of the z0 slab used for averaging
RING_RAD_TOL   = 1.5    # mm; Ring C points kept if |r - r_ref| < this
ANG_GROUP_DEG  = 4.0    # degrees; angular grouping for clustering Ring C hits
MIN_HIT_PTS    = 20     # min points per cluster to count as a Ring C hit

INNER_CIRCLE_Q = 0.10   # quantile of artery outline radii used as r_ref

N_RAYS         = 100    # rays per sector when computing h0
RAY_TOL_MM     = 0.25   # perpendicular distance for a CFD cell center to "contact" a ray
K_EXTREMES     = 5      # K rays at each tail used in robust h0 mean

# Cell-data field names tried in order
VEL_MAG_CANDS = ["VelocityModule", "VelocityMagnitude", "UMag", "U_mag", "speed"]
VEL_VEC_CANDS = ["Velocity", "velocity", "U", "Vel", "Velocities"]
TP_CANDS      = ["TotalPressure", "totalpressure", "pTotal", "Pt", "Total_Pressure"]

# Coordinate scaling: XFlow .vtu is in metres, STLs are in mm. Multiply VTU
# coordinates by this to put both in the same (mm) frame.
VTU_SCALE      = 1000.0

# ---- Fourier-minimum split of through-flow sectors ----
# A wide Ring-C sector spans more than one wrinkle. It is subdivided at the
# local minimum of its wall-to-stent gap profile (the method the manuscript
# describes). The gap profile is Fourier-smoothed before locating the minimum.
N_HARMONICS          = 4       # harmonics in the Fourier fit of the gap profile
EVAL_N               = 3000    # points to evaluate the fitted profile on
EXCLUDE_FRAC         = 0.03    # ignore this fraction at each sector end when seeking the min
SPLIT_PROMINENCE_FRAC = 0.15   # split only if the interior valley is this deep
                               # (fraction of the gap-profile range) -> flags
                               # multi-wrinkle sectors, leaves single ones alone

# ---- Contained-wrinkle exclusion (the "velocity step") ----
# Wrinkles sitting entirely between Ring-C struts are stagnant / recirculating
# (very low velocity) and are a distinct regime, excluded from the hydraulic-
# resistance analysis. They separate cleanly from through-flow wrinkles by mean
# velocity. Sectors below this threshold are flagged "contained" and are NOT
# subdivided; only through-flow sectors are Fourier-split.
VELOCITY_EXCLUDE_MS  = 0.85    # m/s; below this a sector is "contained"
                               # (the two populations separate cleanly: contained
                               # <= ~0.7 m/s, through-flow >= ~0.98 m/s)


# =====================================================================
# Step 1 — Trim VTU to the stent z-window
# =====================================================================

def trim_vtu_to_stent_window(grid, fabric, ringC, trim_frac=TRIM_FRAC):
    """Keep only VTU cells whose center z lies within the stent's
    axial extent (with a small inward trim at each end)."""
    stent_pts = np.vstack([fabric.points, ringC.points])
    z_min = float(stent_pts[:, 2].min())
    z_max = float(stent_pts[:, 2].max())
    span  = z_max - z_min
    z_lo  = z_min + trim_frac * span
    z_hi  = z_max - trim_frac * span

    centers = np.asarray(grid.cell_centers().points)
    keep_ids = np.nonzero((centers[:, 2] >= z_lo) & (centers[:, 2] <= z_hi))[0]
    return grid.extract_cells(keep_ids), (z_lo, z_hi)


# =====================================================================
# Step 2 — Keep only cells in the endoleak region
# =====================================================================
# A cell center belongs to the endoleak if a segment cast from the
# center back to (0, 0, z) intersects the fabric STL. After that
# ray test we additionally drop any cell whose center is enclosed by
# the fabric (a stricter "inside" test that catches stragglers).
# =====================================================================

def keep_outside_fabric(grid, fabric, axis_eps=1e-6):
    """Ray-cast each cell center to the axis at the same z; keep cells
    whose ray hits the fabric (i.e. the center is on the OUTside)."""
    fabric_tri = fabric if fabric.is_all_triangles else fabric.triangulate()
    obb = vtk.vtkOBBTree()
    obb.SetDataSet(fabric_tri)
    obb.BuildLocator()

    centers = np.asarray(grid.cell_centers().points, dtype=np.float64)
    keep = np.zeros(centers.shape[0], dtype=bool)

    pts_vtk = vtk.vtkPoints()
    ids_vtk = vtk.vtkIdList()
    for i, (x, y, z) in enumerate(centers):
        tx = 0.0 if abs(x) > axis_eps else axis_eps
        pts_vtk.Reset(); ids_vtk.Reset()
        keep[i] = bool(obb.IntersectWithLine((float(x), float(y), float(z)),
                                             (tx, 0.0, float(z)),
                                             pts_vtk, ids_vtk))
    return grid.extract_cells(np.nonzero(keep)[0])


def prune_cells_inside_fabric(grid, fabric, tol=1e-6):
    """Drop any cell whose center is ENCLOSED by the fabric surface.
    Uses pyvista.select_enclosed_points which expects a closed surface."""
    fabric_tri = fabric.triangulate() if not fabric.is_all_triangles else fabric
    centers = grid.cell_centers()
    sel = pv.PolyData(np.asarray(centers.points, dtype=float)).select_enclosed_points(
        surface=fabric_tri, tolerance=tol, check_surface=True)
    inside = np.asarray(sel.point_data["SelectedPoints"]).astype(bool)
    keep_ids = np.nonzero(~inside)[0]
    return grid.extract_cells(keep_ids)


# =====================================================================
# Step 3 — Slice helpers and inner-artery-circle fit at z0
# =====================================================================

def fit_inner_circle_at_z(artery, z0, inner_q=INNER_CIRCLE_Q):
    """Slice the artery STL at z=z0, take the largest closed outline,
    fit a least-squares circle center, and use the inner_q quantile of
    radial distances as r_ref."""
    sl = (artery.slice(origin=(0.0, 0.0, float(z0)), normal=(0, 0, 1))
                .extract_surface().clean())
    if sl.n_points < 3:
        raise RuntimeError(f"Artery slice at z={z0} has too few points.")

    pts_xy = np.asarray(sl.points[:, :2], dtype=float)

    # Least-squares circle center
    x = pts_xy[:, 0]; y = pts_xy[:, 1]
    xc0, yc0 = x.mean(), y.mean()
    X, Y = x - xc0, y - yc0
    Z = X * X + Y * Y
    a, b, _ = np.linalg.lstsq(np.column_stack([X, Y, np.ones_like(X)]), -Z, rcond=None)[0]
    cx = float(xc0 - 0.5 * a)
    cy = float(yc0 - 0.5 * b)

    radii = np.hypot(pts_xy[:, 0] - cx, pts_xy[:, 1] - cy)
    r_ref = float(np.quantile(radii, inner_q))
    return cx, cy, r_ref


# =====================================================================
# Step 4 — Ring C hits and wrinkle sectors
# =====================================================================

def _cluster_angles(theta, deg_group):
    """Group sorted angles whose neighbour gap is <= deg_group; merge
    wrap-around clusters."""
    if theta.size == 0:
        return []
    theta = np.sort(theta % (2 * np.pi))
    gap = np.deg2rad(deg_group)
    groups, cur = [], [theta[0]]
    for a in theta[1:]:
        if (a - cur[-1]) <= gap:
            cur.append(a)
        else:
            groups.append(np.array(cur)); cur = [a]
    groups.append(np.array(cur))
    if len(groups) >= 2 and (groups[0][0] + 2 * np.pi - groups[-1][-1]) <= gap:
        merged = np.r_[groups[-1], groups[0] + 2 * np.pi]
        groups = [merged] + groups[1:-1]
    return groups


def ring_c_hits(ringC, z0, cx, cy, r_ref,
                rad_tol=RING_RAD_TOL, ang_group_deg=ANG_GROUP_DEG,
                min_hit_pts=MIN_HIT_PTS):
    """Slice Ring C at z0, keep points whose radius is within rad_tol
    of r_ref, cluster them in angle, and return one mean angle per
    cluster. These angles define the wrinkle boundaries."""
    sl = (ringC.slice(origin=(0.0, 0.0, float(z0)), normal=(0, 0, 1))
                .extract_surface().clean())
    if sl.n_points < 3:
        return np.array([], dtype=float)

    xy = np.asarray(sl.points[:, :2], dtype=float) - np.array([cx, cy])
    th = np.arctan2(xy[:, 1], xy[:, 0]) % (2 * np.pi)
    rr = np.hypot(xy[:, 0], xy[:, 1])
    keep = np.abs(rr - r_ref) <= rad_tol
    if not np.any(keep):
        return np.array([], dtype=float)

    hits = []
    for cl in _cluster_angles(th[keep], ang_group_deg):
        if cl.size >= int(min_hit_pts):
            hits.append(float(np.angle(np.exp(1j * cl).mean()) % (2 * np.pi)))
    return np.array(sorted(hits), dtype=float)


def sectors_from_hits(hits):
    """Sectors are the angular intervals between adjacent (sorted)
    Ring C hits, wrapping around 2 pi."""
    if hits.size < 2:
        raise RuntimeError(f"Need >= 2 Ring C hits to define wrinkles; found {hits.size}.")
    return [(float(hits[i]), float(hits[(i + 1) % hits.size])) for i in range(hits.size)]


# =====================================================================
# Step 5 — Per-sector lambda (chord on inner circle)
# =====================================================================

def chord_on_circle(theta_lo, theta_hi, cx, cy, r):
    p0 = np.array([cx + r * np.cos(theta_lo), cy + r * np.sin(theta_lo)])
    p1 = np.array([cx + r * np.cos(theta_hi), cy + r * np.sin(theta_hi)])
    return float(np.linalg.norm(p1 - p0))


# =====================================================================
# Step 6 — Per-sector h0 from ray casting
# =====================================================================
# For each ray from (cx, cy) at angle theta within [theta_lo, theta_hi):
#   a CFD cell-center point Q "contacts" the ray if its perpendicular
#   distance to the ray <= RAY_TOL_MM and its projection along the
#   ray is positive. The first contact gives t_first, and the local
#   gap is h(ray) = r_ref - t_first.
# A robust amplitude is taken as
#   h0_raw = 0.5 * ( mean(K smallest h) + mean(K largest h) )
# and the reported value is h0 = h0_raw / 2 to match manuscript
# half-amplitude convention.
# =====================================================================

def _first_contact_along_ray(Q_xy, theta, tol):
    if Q_xy.size == 0:
        return np.nan
    u = np.array([np.cos(theta), np.sin(theta)])
    t = Q_xy @ u
    d_perp = np.abs(Q_xy[:, 0] * u[1] - Q_xy[:, 1] * u[0])
    ok = (t > 0.0) & (d_perp <= tol)
    return float(np.min(t[ok])) if np.any(ok) else np.nan


def h0_for_sector(Q_xy_centered, theta_lo, theta_hi, r_ref,
                  n_rays=N_RAYS, ray_tol=RAY_TOL_MM, k_extremes=K_EXTREMES):
    dth = (theta_hi - theta_lo) % (2 * np.pi)
    thetas = (theta_lo + dth * np.linspace(0.0, 1.0, n_rays, endpoint=False)) % (2 * np.pi)
    h_ray = np.full(n_rays, np.nan)
    for i, ang in enumerate(thetas):
        t_first = _first_contact_along_ray(Q_xy_centered, ang, ray_tol)
        h_ray[i] = r_ref - t_first if np.isfinite(t_first) else np.nan

    valid = h_ray[np.isfinite(h_ray)]
    if valid.size == 0:
        return np.nan, np.nan
    K = int(min(k_extremes, valid.size))
    s = np.sort(valid)
    h0_raw = 0.5 * (np.mean(s[:K]) + np.mean(s[-K:]))
    return float(h0_raw), float(h0_raw / 2.0)


# =====================================================================
# Step 7 — CFD averages per sector
# =====================================================================

def get_cell_array(grid, candidates):
    keys = list(grid.cell_data.keys())
    low = {k.lower(): k for k in keys}
    for c in candidates:
        if c.lower() in low:
            return np.asarray(grid.cell_data[low[c.lower()]])
    return None


def velocity_magnitude_array(grid):
    mag = get_cell_array(grid, VEL_MAG_CANDS)
    if mag is not None:
        return np.asarray(mag, dtype=float)
    vec = get_cell_array(grid, VEL_VEC_CANDS)
    if vec is None:
        raise KeyError(f"No velocity field on grid. Tried mag={VEL_MAG_CANDS}, vec={VEL_VEC_CANDS}")
    vec = np.asarray(vec, dtype=float)
    if vec.ndim != 2 or vec.shape[1] < 3:
        raise ValueError(f"Velocity vector has unexpected shape {vec.shape}")
    return np.linalg.norm(vec[:, :3], axis=1)


def in_sector_mask(theta_pts, theta_lo, theta_hi):
    a = theta_lo % (2 * np.pi)
    b = theta_hi % (2 * np.pi)
    if a <= b:
        return (theta_pts >= a) & (theta_pts < b)
    return (theta_pts >= a) | (theta_pts < b)


# =====================================================================
# Step 7.5 — Fourier-minimum split of multi-wrinkle sectors
# =====================================================================
# A wide Ring-C sector spans more than one wrinkle. We subdivide it at the
# local minimum of its wall-to-stent gap profile dist(theta) = r_ref -
# first_contact(theta): fit a Fourier series to smooth dist, then split at the
# deepest interior local minimum, provided that valley is prominent enough to
# indicate two crests. Single-wrinkle sectors (unimodal gap profile) are left
# unsplit. This is the method the manuscript describes.
# =====================================================================

def fit_fourier_series(s, y, M):
    """Least-squares Fourier fit y(s) ~ a0 + sum_k [ak cos + bk sin](2 pi k s).
    Returns (coeffs, evaluator f)."""
    s = np.asarray(s, float).reshape(-1)
    y = np.asarray(y, float).reshape(-1)
    cols = [np.ones_like(s)]
    for k in range(1, M + 1):
        cols.append(np.cos(2 * np.pi * k * s))
        cols.append(np.sin(2 * np.pi * k * s))
    A = np.vstack(cols).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)

    def f(s_eval):
        s_eval = np.asarray(s_eval, float)
        out = c[0] * np.ones_like(s_eval)
        idx = 1
        for k in range(1, M + 1):
            out += c[idx] * np.cos(2 * np.pi * k * s_eval); idx += 1
            out += c[idx] * np.sin(2 * np.pi * k * s_eval); idx += 1
        return out

    return c, f


def interior_local_minimum(s_eval, y_eval, s_lo, s_hi):
    """Deepest interior local minimum of y(s) on [s_lo, s_hi]; global argmin
    fallback if no strict local minimum exists."""
    s_eval = np.asarray(s_eval)
    y_eval = np.asarray(y_eval)
    m = (s_eval >= s_lo) & (s_eval <= s_hi)
    s2 = s_eval[m]
    y2 = y_eval[m]
    if s2.size < 3:
        j = int(np.argmin(y2))
        return float(s2[j]), float(y2[j])
    loc = np.zeros_like(y2, dtype=bool)
    loc[1:-1] = (y2[1:-1] < y2[:-2]) & (y2[1:-1] < y2[2:])
    idxs = np.nonzero(loc)[0]
    if idxs.size > 0:
        j = int(idxs[np.argmin(y2[idxs])])
        return float(s2[j]), float(y2[j])
    j = int(np.argmin(y2))
    return float(s2[j]), float(y2[j])


def fourier_split_sectors(sectors, Q_centered, theta_pts, r_ref,
                          n_rays=N_RAYS, ray_tol=RAY_TOL_MM,
                          n_harmonics=N_HARMONICS, eval_n=EVAL_N,
                          exclude_frac=EXCLUDE_FRAC,
                          prominence_frac=SPLIT_PROMINENCE_FRAC):
    """Return a new sector list with multi-wrinkle sectors split at the
    Fourier-smoothed wall-to-stent gap minimum."""
    new_sectors = []
    for (th0, th1) in sectors:
        in_sec = in_sector_mask(theta_pts, th0, th1)
        Qsec = Q_centered[in_sec]
        dth = (th1 - th0) % (2 * np.pi)

        s = np.linspace(0.0, 1.0, int(n_rays), endpoint=False)
        thetas = (th0 + dth * s) % (2 * np.pi)
        dist = np.full(int(n_rays), np.nan, float)
        for i, ang in enumerate(thetas):
            tf = _first_contact_along_ray(Qsec, ang, ray_tol)
            if np.isfinite(tf):
                dist[i] = r_ref - tf

        valid = np.isfinite(dist)
        if int(np.sum(valid)) < max(10, 2 * n_harmonics + 2):
            new_sectors.append((th0, th1))
            continue

        _, f = fit_fourier_series(s[valid], dist[valid], n_harmonics)
        s_eval = np.linspace(0.0, 1.0, int(eval_n), endpoint=False)
        y = f(s_eval)
        s_min, y_min = interior_local_minimum(s_eval, y, exclude_frac, 1.0 - exclude_frac)

        # Prominence of the valley: a real pinch between two crests splits;
        # a unimodal (single-wrinkle) profile does not.
        left = y[s_eval < s_min]
        right = y[s_eval > s_min]
        yspan = float(np.nanmax(y) - np.nanmin(y))
        if left.size and right.size and yspan > 0:
            prom = min(float(left.max()), float(right.max())) - y_min
            if prom >= prominence_frac * yspan:
                theta_split = (th0 + dth * s_min) % (2 * np.pi)
                new_sectors.append((th0, theta_split))
                new_sectors.append((theta_split, th1))
                continue
        new_sectors.append((th0, th1))
    return new_sectors


# =====================================================================
# Step 8 — Driver
# =====================================================================

def analyze_one_z(grid, fabric, artery, ringC, pct,
                  trim_frac=TRIM_FRAC, slab_half_mm=SLAB_HALF_MM,
                  inner_q=INNER_CIRCLE_Q, rad_tol=RING_RAD_TOL,
                  ang_group_deg=ANG_GROUP_DEG, min_hit_pts=MIN_HIT_PTS,
                  n_rays=N_RAYS, ray_tol=RAY_TOL_MM, k_extremes=K_EXTREMES,
                  do_split=True, vel_exclude=VELOCITY_EXCLUDE_MS, verbose=True):
    """Run the full pipeline for one (vtu, fabric, artery, ringC) at a
    given axial fraction pct in [0, 1]. Returns a per-wrinkle DataFrame
    plus a dict of intermediates for plotting. With do_split, multi-wrinkle
    sectors are subdivided at the Fourier-smoothed gap minimum."""

    # Step 1: trim to stent z-window
    grid_z, (z_lo_stent, z_hi_stent) = trim_vtu_to_stent_window(
        grid, fabric, ringC, trim_frac=trim_frac
    )
    if verbose:
        print(f"Trimmed VTU to stent z-window [{z_lo_stent:.3f}, {z_hi_stent:.3f}] mm "
              f"-> {grid_z.n_cells} cells")

    # Step 2: keep cells in the endoleak region
    grid_endo = keep_outside_fabric(grid_z, fabric)
    grid_endo = prune_cells_inside_fabric(grid_endo, fabric)
    if verbose:
        print(f"After ray test + enclosed-points prune: {grid_endo.n_cells} cells")

    # Step 3: pick z0 from pct
    z0 = z_lo_stent + float(pct) * (z_hi_stent - z_lo_stent)
    if verbose:
        print(f"Target slice: pct={pct:.3f} -> z0={z0:.3f} mm")

    # Step 4: artery inner circle and Ring C hits
    cx, cy, r_ref = fit_inner_circle_at_z(artery, z0, inner_q=inner_q)
    if verbose:
        print(f"Inner circle: center=({cx:.3f}, {cy:.3f}), r_ref={r_ref:.3f} mm")

    hits = ring_c_hits(ringC, z0, cx, cy, r_ref,
                       rad_tol=rad_tol, ang_group_deg=ang_group_deg,
                       min_hit_pts=min_hit_pts)
    sectors = sectors_from_hits(hits)
    if verbose:
        print(f"Ring C hits: {hits.size}  ->  {len(sectors)} wrinkle sectors")

    # Slab points (cell centers) once at z0
    centers = np.asarray(grid_endo.cell_centers().points, dtype=float)
    slab_mask = np.abs(centers[:, 2] - z0) <= slab_half_mm
    slab_ids = np.nonzero(slab_mask)[0]
    Pxy = centers[slab_mask][:, :2]
    Q_centered = Pxy - np.array([cx, cy])
    theta_pts = np.arctan2(Q_centered[:, 1], Q_centered[:, 0]) % (2 * np.pi)

    # CFD field arrays (cell-data) - indexed by grid_endo cell IDs
    vel_mag = velocity_magnitude_array(grid_endo)
    tot_p   = np.asarray(get_cell_array(grid_endo, TP_CANDS), dtype=float)
    if tot_p is None:
        raise KeyError(f"TotalPressure not found. Tried {TP_CANDS}")
    vel_mag = np.where(np.isfinite(vel_mag), vel_mag, np.nan)
    tot_p   = np.where(np.isfinite(tot_p),   tot_p,   np.nan)

    def _sector_mean_velocity(a, b):
        ids = slab_ids[in_sector_mask(theta_pts, a, b)]
        return float(np.nanmean(vel_mag[ids])) if ids.size else np.nan

    # Step 7.5: classify each raw sector by velocity, then split ONLY the
    # through-flow sectors. Contained (low-velocity, between Ring-C) sectors are
    # flagged and left whole; they are excluded from the resistance analysis.
    # final_sectors holds (theta_lo, theta_hi, is_contained).
    final_sectors = []
    for (th0, th1) in sectors:
        contained = bool(np.isfinite(_sector_mean_velocity(th0, th1))
                         and _sector_mean_velocity(th0, th1) < vel_exclude)
        if contained or (not do_split):
            final_sectors.append((th0, th1, contained))
        else:
            for (a, b) in fourier_split_sectors([(th0, th1)], Q_centered, theta_pts,
                                                r_ref, n_rays=n_rays, ray_tol=ray_tol):
                final_sectors.append((a, b, False))
    if verbose:
        n_cont = sum(1 for *_, c in final_sectors if c)
        print(f"Sectors: {len(final_sectors)} total "
              f"({n_cont} contained/excluded, {len(final_sectors) - n_cont} through-flow)")

    # Step 5-7: per-wrinkle metrics
    rows = []
    for sid, (th0, th1, contained) in enumerate(final_sectors):
        in_sec = in_sector_mask(theta_pts, th0, th1)
        ids_sec = slab_ids[in_sec]

        lam_mm = chord_on_circle(th0, th1, cx, cy, r_ref)
        h0_raw, h0_mm = h0_for_sector(Q_centered[in_sec], th0, th1, r_ref,
                                      n_rays=n_rays, ray_tol=ray_tol,
                                      k_extremes=k_extremes)

        v_avg = float(np.nanmean(vel_mag[ids_sec])) if ids_sec.size else np.nan
        p_avg = float(np.nanmean(tot_p[ids_sec]))   if ids_sec.size else np.nan

        rows.append(dict(
            wrinkle_number       = int(sid),
            number_of_cells      = int(ids_sec.size),
            theta_lo_rad         = float(th0),
            theta_hi_rad         = float(th1),
            lambda_mm            = lam_mm,
            h0_mm_raw            = h0_raw,
            h0_mm                = h0_mm,
            lambda_over_h0       = (lam_mm / h0_mm) if (np.isfinite(h0_mm) and h0_mm != 0) else np.nan,
            average_velocity     = v_avg,
            average_total_pressure = p_avg,
            contained            = bool(contained),
        ))

    df = pd.DataFrame(rows)

    intermediates = dict(
        z0=z0, cx=cx, cy=cy, r_ref=r_ref,
        hits=hits,
        sectors=[(a, b) for (a, b, _c) in final_sectors],
        contained=[c for (_a, _b, c) in final_sectors],
        slab_xy=Pxy, theta_pts=theta_pts,
    )
    return df, intermediates


def plot_diagnostic(df, info, out_png):
    """Partitioning PNG: endoleak slab cell centers colored by wrinkle sector,
    Ring C hits, radial sector boundaries, and per-wrinkle ID labels."""
    cx, cy = info["cx"], info["cy"]
    r_ref  = info["r_ref"]
    hits   = info["hits"]
    sectors = info["sectors"]
    Pxy    = info["slab_xy"]
    theta_pts = info["theta_pts"]

    fig, ax = plt.subplots(figsize=(9, 9))
    th = np.linspace(0, 2 * np.pi, 720)
    ax.plot(cx + r_ref * np.cos(th), cy + r_ref * np.sin(th),
            color="0.5", lw=1.5, ls="--", label="inner artery circle", zorder=1)

    cmap = plt.get_cmap("tab20", max(1, len(sectors)))
    contained = info.get("contained", [False] * len(sectors))
    r_lab = 1.18 * r_ref
    for sid, (th0, th1) in enumerate(sectors):
        is_cont = bool(contained[sid]) if sid < len(contained) else False
        # contained (excluded) sectors are greyed; through-flow are colored
        pt_color = "0.7" if is_cont else cmap(sid)
        box_color = "0.85" if is_cont else cmap(sid)

        m = in_sector_mask(theta_pts, th0, th1)
        ax.scatter(Pxy[m, 0], Pxy[m, 1], s=12, color=pt_color, alpha=0.85, zorder=3)

        # radial boundary line at the sector's lower edge
        ax.plot([cx, cx + 1.30 * r_ref * np.cos(th0)],
                [cy, cy + 1.30 * r_ref * np.sin(th0)],
                color="0.3", lw=0.8, alpha=0.6, zorder=2)

        # wrinkle ID label at the sector mid-angle, just outside the circle
        dth = (th1 - th0) % (2 * np.pi)
        tm = (th0 + 0.5 * dth) % (2 * np.pi)
        lam = df.loc[df["wrinkle_number"] == sid, "lambda_mm"]
        lam_txt = f"\n{lam.iloc[0]:.1f}mm" if len(lam) else ""
        tag = "excl\n" if is_cont else ""
        ax.text(cx + r_lab * np.cos(tm), cy + r_lab * np.sin(tm),
                f"{tag}{sid}{lam_txt}", ha="center", va="center", fontsize=7.5,
                color="black",
                bbox=dict(boxstyle="round,pad=0.2", fc=box_color, ec="black",
                          lw=0.6, alpha=0.85), zorder=4)

    ax.scatter(cx + r_ref * np.cos(hits), cy + r_ref * np.sin(hits),
               facecolors="none", edgecolors="black", s=160, lw=2.0,
               label="Ring C hits", zorder=5)
    ax.scatter([cx], [cy], color="black", s=40, zorder=6)
    ax.set_aspect("equal")
    ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    n_cont = int(np.sum(contained))
    ax.set_title(f"Wrinkle partitioning at z0={info['z0']:.2f} mm   "
                 f"r_ref={info['r_ref']:.2f} mm\n"
                 f"Ring C hits={hits.size}   through-flow={len(sectors) - n_cont}   "
                 f"excluded (contained)={n_cont}   (grey = excluded)")
    ax.legend(loc="lower right", fontsize=9)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def dump_partition_npz(df, info, out_npz):
    """Save the slab point cloud, per-point sector id, and sector boundaries so
    the partitioning can be re-plotted without re-reading the large VTU."""
    Pxy = info["slab_xy"]
    theta_pts = info["theta_pts"]
    sectors = info["sectors"]
    sid_per_pt = np.full(Pxy.shape[0], -1, dtype=int)
    for sid, (th0, th1) in enumerate(sectors):
        sid_per_pt[in_sector_mask(theta_pts, th0, th1)] = sid
    np.savez_compressed(
        out_npz,
        slab_xy=Pxy, sector_id=sid_per_pt,
        sectors=np.asarray(sectors, dtype=float),
        contained=np.asarray(info.get("contained", []), dtype=bool),
        hits=np.asarray(info["hits"], dtype=float),
        cx=info["cx"], cy=info["cy"], r_ref=info["r_ref"], z0=info["z0"],
    )


def main():
    ap = argparse.ArgumentParser(
        description="Per-wrinkle self-affine endoleak ingredient extraction at one z-fraction.")
    ap.add_argument("--vtu",    required=True, type=Path, help="XFlow .vtu (metres; scaled by --vtu-scale)")
    ap.add_argument("--fabric", required=True, type=Path, help="Fabric STL (mm)")
    ap.add_argument("--artery", required=True, type=Path, help="Artery STL (mm)")
    ap.add_argument("--ringC",  required=True, type=Path, help="Ring C STL (mm)")
    ap.add_argument("--pct",    required=True, type=float, help="Axial fraction in [0, 1] (e.g. 0.86)")
    ap.add_argument("--out",    type=Path, default=Path("wrinkle_summary.csv"),
                    help="Output CSV path")
    ap.add_argument("--png",    type=Path, default=None,
                    help="Optional diagnostic PNG path (defaults next to --out)")
    ap.add_argument("--vtu-scale",   type=float, default=VTU_SCALE,
                    help=f"Multiply VTU coords by this to match STL mm frame (default {VTU_SCALE})")
    ap.add_argument("--no-split", action="store_true",
                    help="Skip the Fourier-min split of multi-wrinkle sectors (raw Ring-C partition only)")
    args = ap.parse_args()

    grid   = pv.read(str(args.vtu))
    if args.vtu_scale != 1.0:
        grid = grid.scale([args.vtu_scale] * 3, inplace=False)
    fabric = pv.read(str(args.fabric))
    artery = pv.read(str(args.artery))
    ringC  = pv.read(str(args.ringC))

    df, info = analyze_one_z(grid, fabric, artery, ringC, pct=args.pct,
                             do_split=not args.no_split)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    print(f"\nWrote: {args.out}")
    print(df.to_string(index=False))

    out_png = args.png if args.png is not None else args.out.with_suffix(".png")
    plot_diagnostic(df, info, out_png)
    print(f"Wrote: {out_png}")

    out_npz = args.out.with_suffix(".partition.npz")
    dump_partition_npz(df, info, out_npz)
    print(f"Wrote: {out_npz}")


if __name__ == "__main__":
    main()
