"""
================================================================================
SELF-SIMILAR NETWORKS - PER-WRINKLE HYDRAULIC RESISTANCE (Eq. S18, Fig. 2)
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization - self-similar networks

Supplementary Information, Section S2.2.2 (Self-similar networks;
per-wrinkle hydraulic resistance, Fig. 2).

PURPOSE:
    Computes the dimensionless flow rate Q* per wrinkle for one self-similar
    case, from the XFlow slice exports. This is the focused core of the
    analysis: it isolates each wrinkle channel and produces the quantities that
    enter Eq. S18,

        Q*  =  12 * mu * L * Q_CFD / (dP * A^2),      Q_CFD = v_bar * A

    where, per wrinkle:
        A       cross-sectional area at z2 (alpha-shape of the wrinkle's points)
        v_bar   mean of the slice-averaged axial velocity at z1 and z2
        dP      slice-averaged pressure at z2 minus that at z1
        L       z2 - z1 (streamwise spacing of the two slices)
        mu      dynamic viscosity of the simulated fluid

    Wavelength lambda and amplitude 2h0 are also reported per wrinkle (from the
    unwrapped master profile) so Q* can be plotted against lambda/h0 (Fig. 2).

METHOD:
    1. Load the two slice exports (z1 = 0.015 m, z2 = 0.02 m) for each gap as
       whitespace-delimited TXT (columns X Y Z, then Velocity or Pressure).
    2. Mask out the central stent footprint using the bulk STL: any point
       within TOL_BULK of the STL footprint is "bulk" and dropped, leaving the
       wrinkled gap.
    3. Build a master segmentation from the canonical case (gap = 6666, z2):
       unwrap the gap outline to a theta-vs-radial-thickness profile, smooth
       (Savitzky-Golay), find exactly N peaks/valleys (N = wave count), and let
       each valley-bounded angular sector be one persistent WrinkleID (1..N).
    4. For every gap, inherit WrinkleIDs by nearest-neighbour matching, then per
       wrinkle average velocity and pressure at z1 and z2, and compute the area
       at z2 by alpha-shape triangulation.
    5. Pull lambda (peak-to-peak chord) and 2h0 (peak-to-valley amplitude) from
       the unwrapped master profile.
    6. Apply Eq. S18 per (gap, wrinkle).

    This distills the multi-case sweep notebook to a single, runnable case. The
    full sweep (all thicknesses, waves, gaps and both viscosities) and the
    diagnostic image/workbook outputs of the development pipeline are omitted;
    the algorithms that isolate wrinkles and produce the Eq. S18 inputs are
    unchanged.

INPUTS (ship next to this script):
    - slice_txt/g_<gap>/<z>_<Velocity|Pressure>_0.6_w9_g_<gap>_b_13333.txt
    - BC_Bulk_w9_0.6mm.stl     (central stent footprint for masking)

OUTPUTS (written next to this script):
    - wrinkle_hydraulic_resistance_Qstar.csv   per (gap, wrinkle) metrics + Q*
    - segmentation_w9_0.6mm.png                master segmentation with
                                               lambda and 2h0 overlays

DEPENDENCIES:
    pip install numpy pandas matplotlib trimesh scipy
================================================================================
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import trimesh
from scipy.spatial import cKDTree, Delaunay, ConvexHull
from scipy.signal import savgol_filter, find_peaks


# =====================================================================
# CONFIG: the single representative case shipped with this script
# =====================================================================

HERE = os.path.dirname(os.path.abspath(__file__))

THICKNESS = "0.6"        # seal-gap thickness label (mm), matches filenames
WAVE      = "w9"         # wave count token; N wrinkles
N         = int(WAVE[1:])

TXT_ROOT  = os.path.join(HERE, "slice_txt")
BULK_STL  = os.path.join(HERE, "BC_Bulk_w9_0.6mm.stl")

# Only the g_6666 case is shipped as a runnable example. The full study swept
# all five endoleak-outlet pressures; add them back here if you have the data.
GAPS      = ["6666"]     # full sweep: ["0", "3333", "6666", "9999", "13333"]
CANON_GAP = "6666"       # gap used to build the master segmentation
Z1, Z2    = "0.015", "0.02"   # z2 is the canonical segmentation/area slice

# ---- Eq. S18 parameters ----
MU = 0.035               # Pa s; this slice set is the mu = 0.035 batch
L  = float(Z2) - float(Z1)   # 0.005 m, streamwise spacing of the two slices

# ---- bulk-mask tolerance (m): points within this of the STL footprint
#      are treated as inside the stent and dropped from the gap ----
TOL_BULK = 1e-4

# ---- geometry / unwrap tuning (unchanged from the development pipeline) ----
GEOM_DIAMETER = 0.00805365   # m, used for the adaptive alpha radius
RES_SAMPLES   = 720          # angular bins along the unwrapped perimeter
ALPHA_RADIUS  = 0.18 * GEOM_DIAMETER
SG_POLY       = 2            # Savitzky-Golay polynomial order

OUT_CSV = os.path.join(HERE, "wrinkle_hydraulic_resistance_Qstar.csv")
OUT_PNG = os.path.join(HERE, f"segmentation_{WAVE}_{THICKNESS}mm.png")


# =====================================================================
# FILE LOADERS AND BULK / GAP MASKING
# =====================================================================

def _txt_path(gap, z, quantity):
    fname = f"{z}_{quantity}_{THICKNESS}_{WAVE}_g_{gap}_b_13333.txt"
    return os.path.join(TXT_ROOT, f"g_{gap}", fname)


def _read_txt(path, value_col):
    if not os.path.isfile(path):
        return pd.DataFrame(columns=["X", "Y", "Z", value_col])
    return pd.read_csv(path, sep=r"\s+", header=None, skiprows=1,
                       names=["X", "Y", "Z", value_col], encoding="latin-1")


def load_values(gap, z):
    """Return (velocity_df, pressure_df) for one (gap, z)."""
    df_v = _read_txt(_txt_path(gap, z, "Velocity"), "Velocity")
    df_p = _read_txt(_txt_path(gap, z, "Pressure"), "Pressure")
    return df_v, df_p


def load_bulk_tree():
    """KD-tree on the bulk STL XY footprint (vertices mm -> m)."""
    mesh_obj = trimesh.load(BULK_STL, force="mesh")
    if isinstance(mesh_obj, trimesh.Scene):
        mesh_obj = trimesh.util.concatenate(tuple(mesh_obj.geometry.values()))
    return cKDTree(mesh_obj.vertices[:, :2] / 1000.0)


def filter_gap_region(df, tree, tol_m=TOL_BULK):
    """Keep only points OUTSIDE the bulk footprint (the wrinkle gap)."""
    if df.empty:
        return df.copy()
    d, _ = tree.query(df[["X", "Y"]].values, k=1)
    return df.loc[d > tol_m].reset_index(drop=True)


# =====================================================================
# GEOMETRY HELPERS: alpha-shape, perimeter mapping, polygon area
# =====================================================================

def fit_center(x, y):
    return float(np.mean(x)), float(np.mean(y))


def _triangle_circumradius(pa, pb, pc):
    a = np.linalg.norm(pb - pc, axis=1)
    b = np.linalg.norm(pa - pc, axis=1)
    c = np.linalg.norm(pa - pb, axis=1)
    s = (a + b + c) / 2.0
    area = np.sqrt(np.clip(s * (s - a) * (s - b) * (s - c), 0.0, None))
    with np.errstate(divide="ignore", invalid="ignore"):
        R = (a * b * c) / (4.0 * np.maximum(area, 1e-18))
    return R


def alpha_shape_ordered(points_xy, alpha_radius):
    """Concave hull from Delaunay + alpha radius cutoff; convex-hull fallback."""
    P = np.ascontiguousarray(points_xy, dtype=float)
    if P.shape[0] < 3:
        return None
    try:
        tri = Delaunay(P)
    except Exception:
        try:
            return P[ConvexHull(P).vertices]
        except Exception:
            return None

    simp = tri.simplices
    R = _triangle_circumradius(P[simp[:, 0]], P[simp[:, 1]], P[simp[:, 2]])
    keep = np.isfinite(R) & (R <= float(alpha_radius))
    kept = simp[keep]
    if kept.size == 0:
        try:
            return P[ConvexHull(P).vertices]
        except Exception:
            return None

    from collections import Counter
    edges = []
    for t in kept:
        i, j, k = int(t[0]), int(t[1]), int(t[2])
        edges += [(min(i, j), max(i, j)),
                  (min(j, k), max(j, k)),
                  (min(k, i), max(k, i))]
    cnt = Counter(edges)
    boundary_edges = [e for e, c in cnt.items() if c == 1]
    if not boundary_edges:
        try:
            return P[ConvexHull(P).vertices]
        except Exception:
            return None

    adj = {}
    for u, v in boundary_edges:
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)
    start = min(adj.keys(), key=lambda idx: (P[idx, 0], P[idx, 1]))
    loop = [start]
    prev, cur = None, start
    for _ in range(len(boundary_edges) + 5):
        nbrs = adj[cur]
        nxt = [w for w in nbrs if w != prev]
        if not nxt:
            break
        loop.append(nxt[0])
        prev, cur = cur, nxt[0]
        if cur == start:
            break
    loop = list(dict.fromkeys(loop))
    return P[loop] if len(loop) >= 3 else None


def perimeter_parameterization(H):
    diffs = np.diff(np.vstack([H, H[0]]), axis=0)
    seg_len = np.linalg.norm(diffs, axis=1)
    cum_len = np.zeros(len(seg_len) + 1, dtype=float)
    cum_len[1:] = np.cumsum(seg_len)
    return seg_len, cum_len, float(cum_len[-1])


def _proj_to_seg_point_and_d2(P, A, B, sA, lenAB):
    E = B - A
    el2 = float(np.dot(E, E))
    if el2 == 0.0:
        return sA, float(np.sum((P - A) ** 2))
    t = np.clip(float(np.dot(P - A, E) / el2), 0.0, 1.0)
    Q = A + t * E
    return sA + t * lenAB, float(np.sum((P - Q) ** 2))


def map_points_to_perimeter_with_dist(xy, H, seg_len, cum_len):
    tree = cKDTree(H)
    _, j0 = tree.query(xy, k=1)
    Npts = len(H)
    s_out = np.empty(xy.shape[0], dtype=float)
    d_out = np.empty(xy.shape[0], dtype=float)
    for i, p in enumerate(xy):
        j = int(j0[i])
        jL = (j - 1) % Npts
        sL, d2L = _proj_to_seg_point_and_d2(p, H[jL], H[j], cum_len[jL], seg_len[jL])
        sR, d2R = _proj_to_seg_point_and_d2(p, H[j], H[(j + 1) % Npts], cum_len[j], seg_len[j])
        if d2L <= d2R:
            s_out[i], d_out[i] = sL, np.sqrt(d2L)
        else:
            s_out[i], d_out[i] = sR, np.sqrt(d2R)
    return s_out, d_out


def point_on_polyline(H, seg_len, cum_len, s):
    Lp = float(cum_len[-1])
    s = float(s % Lp)
    k = int(np.searchsorted(cum_len, s, side="right") - 1)
    k = max(0, min(k, len(H) - 1))
    sA, lenAB = cum_len[k], seg_len[k]
    A, B = H[k], H[(k + 1) % len(H)]
    if lenAB <= 0:
        return A.copy()
    return A + ((s - sA) / lenAB) * (B - A)


def choose_seam_sparsest_sector(xy, H, seg_len, cum_len, bin_deg=2.0):
    xc, yc = fit_center(H[:, 0], H[:, 1])
    ang = np.degrees(np.arctan2(xy[:, 1] - yc, xy[:, 0] - xc)) % 360.0
    n_bins = max(8, int(round(360.0 / bin_deg)))
    edges = np.linspace(0, 360.0, n_bins + 1)
    hist, _ = np.histogram(ang, bins=edges)
    a0 = edges[int(np.argmin(hist))]
    angH = np.degrees(np.arctan2(H[:, 1] - yc, H[:, 0] - xc)) % 360.0
    j = int(np.argmin(np.abs(((angH - a0 + 180) % 360) - 180)))
    return float(cum_len[j])


def label_points_by_valleys(idx_per_point, n_bins, valley_idx):
    valley_idx = np.sort(np.unique(np.array(valley_idx, dtype=int) % n_bins))
    labels_bins = np.zeros(n_bins, dtype=int)
    if valley_idx.size == 0:
        return labels_bins[idx_per_point]
    last = valley_idx[-1]
    labels_bins[(np.arange(n_bins) >= last) | (np.arange(n_bins) < valley_idx[0])] = 0
    for i in range(1, len(valley_idx)):
        a, b = valley_idx[i - 1], valley_idx[i]
        labels_bins[(np.arange(n_bins) >= a) & (np.arange(n_bins) < b)] = i
    return labels_bins[idx_per_point]


def lambda_from_perimeter(H, seg_len, cum_len, xy_seg):
    if xy_seg.shape[0] < 2:
        return dict(lambda_val=np.nan, x1=np.nan, y1=np.nan, x2=np.nan, y2=np.nan)
    s_pts, _ = map_points_to_perimeter_with_dist(xy_seg, H, seg_len, cum_len)
    s_pts = np.sort(s_pts)
    Lp = float(cum_len[-1])
    gaps_ = np.diff(np.r_[s_pts, s_pts[0] + Lp])
    i_max = int(np.argmax(gaps_))
    s_start = s_pts[(i_max + 1) % len(s_pts)]
    s_end   = s_pts[i_max]
    P1 = point_on_polyline(H, seg_len, cum_len, s_start)
    P2 = point_on_polyline(H, seg_len, cum_len, s_end)
    return dict(lambda_val=float(np.linalg.norm(P2 - P1)),
                x1=P1[0], y1=P1[1], x2=P2[0], y2=P2[1])


def _polygon_area_xy(poly_xy):
    if poly_xy is None or len(poly_xy) < 3:
        return 0.0
    x = poly_xy[:, 0]
    y = poly_xy[:, 1]
    return float(0.5 * np.abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def _adaptive_alpha_radius(points_xy, geom_D=GEOM_DIAMETER):
    P = np.ascontiguousarray(points_xy, dtype=float)
    n = P.shape[0]
    if n < 8:
        return max(0.10 * geom_D, min(0.30 * geom_D, 0.02 * geom_D))
    tree = cKDTree(P)
    d, _ = tree.query(P, k=2)
    nn = d[:, 1]
    r = 2.5 * float(np.median(nn))
    return max(0.10 * geom_D, min(0.30 * geom_D, r))


def wrinkle_polygon_for_area(points_xy):
    P = np.ascontiguousarray(points_xy, dtype=float)
    if P.shape[0] < 3:
        return None
    C = P.mean(axis=0)
    r = np.hypot(P[:, 0] - C[0], P[:, 1] - C[1])
    med = np.median(r)
    mad = np.median(np.abs(r - med)) + 1e-12
    keep = np.abs(r - med) <= 4.0 * mad
    Q = P[keep] if np.count_nonzero(keep) >= 3 else P
    alpha = _adaptive_alpha_radius(Q, geom_D=GEOM_DIAMETER)
    poly = alpha_shape_ordered(Q, alpha)
    if poly is None or len(poly) < 3:
        try:
            poly = Q[ConvexHull(Q).vertices]
        except Exception:
            return None
    return poly


# =====================================================================
# MASTER SEGMENTATION: exactly N wrinkles
# =====================================================================

def _window_odd(n):
    return n if (n % 2 == 1) else (n + 1)


def _find_exact_n_peaks_and_valleys(t_bins, N, win_frac=0.35,
                                    minsep_frac=0.70, prom_frac=0.08):
    n_bins = int(len(t_bins))
    period = n_bins / float(N)
    win = _window_odd(max(5, int(round(win_frac * period))))
    t_sm = savgol_filter(t_bins, win, SG_POLY, mode="wrap")

    min_dist = max(1, int(round(minsep_frac * period)))
    dyn = float(np.nanmax(t_sm) - np.nanmin(t_sm))
    prom = max(1e-12, prom_frac * dyn)

    pk_all, props = find_peaks(t_sm, distance=max(1, min_dist), prominence=prom)
    if pk_all.size == 0:
        pk_all = np.round(np.linspace(0, n_bins - 1, N, endpoint=False)).astype(int)
        pk_strength = t_sm[pk_all]
    else:
        if "prominences" in props and len(props["prominences"]) == len(pk_all):
            pk_strength = props["prominences"]
        else:
            pk_strength = t_sm[pk_all]

    order = np.argsort(pk_strength)[::-1]
    pk_candidates = pk_all[order].tolist()

    chosen = []
    for p in pk_candidates:
        if not chosen:
            chosen.append(int(p))
        else:
            sep = np.min([min((p - q) % n_bins, (q - p) % n_bins) for q in chosen])
            if sep >= min_dist:
                chosen.append(int(p))
        if len(chosen) == N:
            break

    if len(chosen) < N:
        fallback = np.round(np.linspace(0, n_bins - 1, N * 4, endpoint=False)).astype(int)
        for p in fallback:
            if not chosen:
                chosen.append(int(p))
            else:
                sep = np.min([min((p - q) % n_bins, (q - p) % n_bins) for q in chosen])
                if sep >= max(1, int(0.5 * min_dist)):
                    chosen.append(int(p))
            if len(chosen) == N:
                break

    if len(chosen) != N:
        chosen = np.round(np.linspace(0, n_bins - 1, N, endpoint=False)).astype(int).tolist()

    peaks = np.array(sorted(np.unique(chosen)), dtype=int)
    if len(peaks) != N:
        peaks = np.round(np.linspace(0, n_bins - 1, N, endpoint=False)).astype(int)

    valleys = []
    for i in range(N):
        a = int(peaks[i])
        b = int(peaks[(i + 1) % N])
        sector = np.arange(a, b + 1) if a < b else np.r_[np.arange(a, n_bins), np.arange(0, b + 1)]
        valleys.append(int(sector[np.argmin(t_sm[sector])]))
    valleys = np.array(valleys, dtype=int)

    offset = int(np.argmin(valleys))
    valleys = np.roll(valleys, -offset)
    peaks = np.roll(peaks, -offset)
    return peaks.tolist(), valleys.tolist(), t_sm


def build_master():
    """Build the canonical segmentation from gap = CANON_GAP at z2."""
    bulk_tree = load_bulk_tree()
    v0, _ = load_values(CANON_GAP, Z2)
    if v0.empty:
        raise RuntimeError(f"missing canonical velocity for gap={CANON_GAP}, z={Z2}")
    v0 = filter_gap_region(v0, bulk_tree)
    if v0.empty:
        raise RuntimeError("no gap-region points after bulk filter")

    xy0 = v0[["X", "Y"]].to_numpy()
    H = alpha_shape_ordered(xy0, ALPHA_RADIUS)
    if H is None or H.shape[0] < 6:
        raise RuntimeError("hull too small")
    seg_len, cum_len, Lp = perimeter_parameterization(H)

    s_pts, d_pts = map_points_to_perimeter_with_dist(xy0, H, seg_len, cum_len)
    bins = np.clip(np.floor((s_pts / Lp) * RES_SAMPLES).astype(int), 0, RES_SAMPLES - 1)

    t_bins = np.full(RES_SAMPLES, np.nan)
    for b in range(RES_SAMPLES):
        m = (bins == b)
        if np.any(m):
            t_bins[b] = float(np.mean(d_pts[m]))
    valid = ~np.isnan(t_bins)
    if not np.all(valid):
        idxv = np.where(valid)[0]
        for i in range(RES_SAMPLES):
            if not valid[i]:
                t_bins[i] = t_bins[idxv[np.argmin(np.abs(idxv - i))]]

    s0 = choose_seam_sparsest_sector(xy0, H, seg_len, cum_len, bin_deg=2.0)
    shift = int(np.floor((s0 / Lp) * RES_SAMPLES))
    t_rot = np.roll(t_bins, -shift)

    _, valley_idx_rot, _ = _find_exact_n_peaks_and_valleys(
        t_rot, N=N, win_frac=0.35, minsep_frac=0.70, prom_frac=0.08
    )
    cuts_abs = (np.array(valley_idx_rot, dtype=int) + shift) % RES_SAMPLES
    labels_zero_based = label_points_by_valleys(bins, RES_SAMPLES, cuts_abs).astype(int)

    xc, yc = fit_center(xy0[:, 0], xy0[:, 1])
    ang_centroid = []
    for k in sorted(np.unique(labels_zero_based)):
        pts = xy0[labels_zero_based == k]
        ang = 1e9 if pts.size == 0 else (np.degrees(np.arctan2(pts.mean(0)[1] - yc,
                                                               pts.mean(0)[0] - xc)) % 360.0)
        ang_centroid.append((k, float(ang)))
    order = [k for k, _ in sorted(ang_centroid, key=lambda t: t[1])]
    remap = {old: i + 1 for i, old in enumerate(order)}
    final_labels = np.array([remap[k] for k in labels_zero_based], dtype=int)

    if len(np.unique(final_labels)) != N:
        raise RuntimeError(f"segmentation produced {len(np.unique(final_labels))} wrinkles, expected {N}")

    df_master = v0.copy()
    df_master["WrinkleID"] = final_labels
    master_xy = df_master[["X", "Y"]].to_numpy()
    return dict(
        df_master=df_master[["X", "Y", "Z", "Velocity", "WrinkleID"]].reset_index(drop=True),
        H=H, seg_len=seg_len, cum_len=cum_len,
        tree_xy=cKDTree(master_xy),
    )


# =====================================================================
# PER-WRINKLE lambda AND 2h0 FROM THE UNWRAPPED MASTER
# =====================================================================

def _master_bin_profile_unwrapped(master, res_bins=720, p_lo=5.0, p_hi=95.0):
    dfm = master["df_master"]
    H, seg_len, cum_len = master["H"], master["seg_len"], master["cum_len"]
    Lp = float(cum_len[-1])
    xy = dfm[["X", "Y"]].to_numpy()
    labels = dfm["WrinkleID"].to_numpy().astype(int)
    s_pts, d_pts = map_points_to_perimeter_with_dist(xy, H, seg_len, cum_len)
    bins = np.clip(np.floor((s_pts / Lp) * res_bins).astype(int), 0, res_bins - 1)

    t_hi = np.full(res_bins, np.nan)
    t_lo = np.full(res_bins, np.nan)
    bin_label = np.full(res_bins, -1, dtype=int)
    for b in range(res_bins):
        m = (bins == b)
        if not np.any(m):
            continue
        db, lb = d_pts[m], labels[m]
        t_hi[b] = float(np.percentile(db, p_hi))
        t_lo[b] = float(np.percentile(db, p_lo))
        vals, cnts = np.unique(lb, return_counts=True)
        bin_label[b] = int(vals[np.argmax(cnts)])
    return dict(t_hi=t_hi, t_lo=t_lo, bin_label=bin_label, L=Lp)


def _tangent_and_normal_on_polyline(H, seg_len, cum_len, s):
    eps = 1e-6 + 1e-3 * (cum_len[-1] / len(H))
    Pm = point_on_polyline(H, seg_len, cum_len, s - eps)
    Pp = point_on_polyline(H, seg_len, cum_len, s + eps)
    T = Pp - Pm
    tnorm = np.linalg.norm(T)
    T = np.array([1.0, 0.0]) if tnorm == 0 else T / tnorm
    Nvec = np.array([-T[1], T[0]])
    P0 = point_on_polyline(H, seg_len, cum_len, s)
    if np.dot(Nvec, (H.mean(axis=0) - P0)) < 0:
        Nvec = -Nvec
    return T, Nvec, P0


def twoh0_from_master_unwrapped(master, bininfo, wrinkle_id, res_bins=720):
    H, seg_len, cum_len = master["H"], master["seg_len"], master["cum_len"]
    Lp = float(cum_len[-1])
    t_hi = bininfo["t_hi"]; t_lo = bininfo["t_lo"]; lab_bins = bininfo["bin_label"]
    bins_k = np.where(lab_bins == wrinkle_id)[0]
    bins_k = bins_k[np.isfinite(t_hi[bins_k]) & np.isfinite(t_lo[bins_k])]
    if bins_k.size == 0:
        return dict(two_h0=np.nan, x1=np.nan, y1=np.nan, x2=np.nan, y2=np.nan)
    b_star = int(bins_k[np.nanargmax(t_hi[bins_k])])
    s_star = (b_star + 0.5) * (Lp / res_bins)
    _, Nvec, P0 = _tangent_and_normal_on_polyline(H, seg_len, cum_len, s_star)
    h_lo = float(t_lo[b_star]); h_hi = float(t_hi[b_star])
    P_in  = P0 + Nvec * h_lo
    P_out = P0 + Nvec * h_hi
    return dict(two_h0=float(h_hi - h_lo),
                x1=float(P_in[0]),  y1=float(P_in[1]),
                x2=float(P_out[0]), y2=float(P_out[1]))


def metrics_master_lambda_h0(master):
    dfm = master["df_master"]
    H, seg_len, cum_len = master["H"], master["seg_len"], master["cum_len"]
    bininfo = _master_bin_profile_unwrapped(master, res_bins=RES_SAMPLES, p_lo=5.0, p_hi=95.0)
    rows = []
    for k in sorted(dfm["WrinkleID"].unique()):
        seg = dfm[dfm["WrinkleID"] == k][["X", "Y"]].to_numpy()
        lam = lambda_from_perimeter(H, seg_len, cum_len, seg)
        h0  = twoh0_from_master_unwrapped(master, bininfo, wrinkle_id=int(k), res_bins=RES_SAMPLES)
        rows.append({"wrinkle_id": int(k),
                     "lambda": float(lam["lambda_val"]),
                     "two_h0": float(h0["two_h0"])})
    return pd.DataFrame(rows).sort_values("wrinkle_id").reset_index(drop=True), bininfo


# =====================================================================
# PER-WRINKLE VELOCITY / PRESSURE / AREA, THEN Eq. S18
# =====================================================================

def per_wrinkle_metrics(master):
    """For each gap and wrinkle: slice-averaged v and p at z1, z2; area at z2."""
    tree_master = master["tree_xy"]
    ids_master  = master["df_master"]["WrinkleID"].to_numpy()
    bulk_tree   = load_bulk_tree()

    rows = []
    for gap in GAPS:
        slice_data = {}
        for z in (Z1, Z2):
            vdf, pdf = load_values(gap, z)
            if vdf.empty or pdf.empty:
                slice_data[z] = None
                continue
            vdf = filter_gap_region(vdf, bulk_tree)
            pdf = filter_gap_region(pdf, bulk_tree)
            _, iv = tree_master.query(vdf[["X", "Y"]].values, k=1)
            _, ip = tree_master.query(pdf[["X", "Y"]].values, k=1)
            vdf = vdf.assign(WrinkleID=ids_master[iv])
            pdf = pdf.assign(WrinkleID=ids_master[ip])
            slice_data[z] = (vdf, pdf)

        if slice_data.get(Z1) is None or slice_data.get(Z2) is None:
            print(f"(skip) gap={gap}: missing a slice")
            continue
        v1, p1 = slice_data[Z1]
        v2, p2 = slice_data[Z2]

        for k in range(1, N + 1):
            v_z2 = float(v2.loc[v2["WrinkleID"] == k, "Velocity"].mean())
            v_z1 = float(v1.loc[v1["WrinkleID"] == k, "Velocity"].mean())
            p_z2 = float(p2.loc[p2["WrinkleID"] == k, "Pressure"].mean())
            p_z1 = float(p1.loc[p1["WrinkleID"] == k, "Pressure"].mean())

            pts = v2.loc[v2["WrinkleID"] == k, ["X", "Y"]].to_numpy()
            area = np.nan
            if pts.shape[0] >= 3:
                poly = wrinkle_polygon_for_area(pts)
                area = _polygon_area_xy(poly) if poly is not None else np.nan

            rows.append({
                "gap": gap, "wrinkle_id": k,
                "v_z02": v_z2, "v_z015": v_z1,
                "p_z02": p_z2, "p_z015": p_z1,
                "area": area,
            })
    return pd.DataFrame(rows)


def apply_eq_s18(df):
    """Add v_bar, delta_P, Q_CFD and Q* (Eq. S18) columns."""
    df = df.copy()
    df["v_bar"]   = 0.5 * (df["v_z02"] + df["v_z015"])
    df["delta_P"] = df["p_z02"] - df["p_z015"]
    df["L"]       = L
    df["mu"]      = MU
    df["Q_CFD"]   = df["v_bar"] * df["area"]
    # Eq. S18:  Q* = 12 mu L Q_CFD / (dP A^2)
    df["Qstar"]   = 12.0 * MU * L * df["Q_CFD"] / (df["delta_P"] * df["area"] ** 2)
    return df


# =====================================================================
# FIGURE: master segmentation with lambda and 2h0 overlays
# =====================================================================

def save_segmentation_figure(master, bininfo, df_lh):
    dfm = master["df_master"]
    H, segL, cumL = master["H"], master["seg_len"], master["cum_len"]

    fig, ax = plt.subplots(figsize=(6, 6), facecolor="white")
    cmap = plt.colormaps.get_cmap("tab20")
    for k in sorted(dfm["WrinkleID"].unique()):
        sub = dfm[dfm["WrinkleID"] == k]
        ax.scatter(sub["X"] * 1e3, sub["Y"] * 1e3, s=3, color=[cmap((int(k) - 1) % 20)])

    for k in sorted(dfm["WrinkleID"].unique()):
        seg = dfm.loc[dfm["WrinkleID"] == k, ["X", "Y"]].to_numpy()
        lam = lambda_from_perimeter(H, segL, cumL, seg)
        ax.plot([lam["x1"] * 1e3, lam["x2"] * 1e3],
                [lam["y1"] * 1e3, lam["y2"] * 1e3], "-", lw=1.8, color="black")
        h0 = twoh0_from_master_unwrapped(master, bininfo, wrinkle_id=int(k), res_bins=RES_SAMPLES)
        ax.plot([h0["x1"] * 1e3, h0["x2"] * 1e3],
                [h0["y1"] * 1e3, h0["y2"] * 1e3], "-", lw=2.0, color="crimson")
        sub = seg
        cx, cy = sub.mean(axis=0) * 1e3
        ax.text(cx, cy, str(int(k)), ha="center", va="center", fontsize=9, color="white",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="black", ec="white", lw=0.7, alpha=0.85))

    ax.set_aspect("equal")
    ax.set_xlabel("x [mm]"); ax.set_ylabel("y [mm]")
    ax.set_title(f"Master segmentation {WAVE}, {THICKNESS} mm (gap {CANON_GAP}, z2)\n"
                 "lambda chords (black), 2h0 normals (crimson)")
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {OUT_PNG}")


# =====================================================================
# MAIN
# =====================================================================

def main():
    print(f"Building master segmentation ({WAVE}, {THICKNESS} mm, gap {CANON_GAP})...")
    master = build_master()
    print(f"  located {master['df_master']['WrinkleID'].nunique()} wrinkles")

    df_lh, bininfo = metrics_master_lambda_h0(master)

    print("Per-wrinkle velocity / pressure / area across gaps...")
    df = per_wrinkle_metrics(master)

    # Attach lambda / 2h0 (per wrinkle, from the master) and derive h0, lambda/h0.
    df = df.merge(df_lh, on="wrinkle_id", how="left")
    df["h0"] = df["two_h0"] / 2.0
    df["lambda_over_h0"] = df["lambda"] / df["h0"]

    df = apply_eq_s18(df)

    cols = ["gap", "wrinkle_id", "lambda", "two_h0", "h0", "lambda_over_h0",
            "area", "v_z02", "v_z015", "v_bar", "p_z02", "p_z015", "delta_P",
            "L", "mu", "Q_CFD", "Qstar"]
    df = df[cols].sort_values(["gap", "wrinkle_id"]).reset_index(drop=True)
    df.insert(0, "wave", N)
    df.insert(0, "thickness", float(THICKNESS))
    df.to_csv(OUT_CSV, index=False, float_format="%.8g")
    print(f"Saved CSV: {OUT_CSV}  ({len(df)} rows)")

    finite = df["Qstar"].replace([np.inf, -np.inf], np.nan).dropna()
    if len(finite):
        print(f"  Q* range: {finite.min():.4f} to {finite.max():.4f}  "
              f"(median {finite.median():.4f})")
        print(f"  lambda/h0 range: {df['lambda_over_h0'].min():.2f} to "
              f"{df['lambda_over_h0'].max():.2f}")

    save_segmentation_figure(master, bininfo, df_lh)
    print("Done.")


if __name__ == "__main__":
    main()
