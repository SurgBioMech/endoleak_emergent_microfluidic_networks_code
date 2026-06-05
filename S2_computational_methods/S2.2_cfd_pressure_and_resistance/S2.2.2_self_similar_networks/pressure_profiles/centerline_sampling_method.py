"""
================================================================================
CENTERLINE SAMPLING METHOD  -  SEAL-ZONE STATIC PRESSURE PROFILE (FIGURE 1C)
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization - self-similar networks

Supplementary Information, Section S2.2.2 (Self-similar networks;
pressure profiles, Figs. 1B-D). This script demonstrates the centerline
sampling method on the cyclic (equal-pressure) endoleak case that produced
panel 1C.

Figure 1C shows the static-pressure profile along the seal zone for the
"cyclic" (fully pressurized) endoleak case, in which the endoleak outlet and
the bulk outlet are held at the SAME pressure:

        P_E^out  =  P_B^out  =  13,333 Pa     (gap pressure = bulk pressure)

For this single CFD case the script samples three pressure traces along the
flow direction and plots them on one axis:

    * Common inlet  (black)  - centerline of the upstream common lumen
    * Bulk region   (gold)   - centerline of the graft lumen
    * Endoleak      (blue)   - mean +/- std across the n wrinkle channels
                               of the wavy seal-zone gap

It is a single-case, single-file reproduction of the centerline sampling used
for panel 1C, with no external dependencies beyond the two inputs below.

--------------------------------------------------------------------------------
INPUTS  (both ship next to this script)
--------------------------------------------------------------------------------
1. VTU  - the cyclic CFD result (XFlow export, mu = 0.0035 Pa.s blood analog)
              0.5mm_w9_g_13333_b_13333_20.vtu
          0.5 mm seal gap, wave number n = 9, gap = 13333 Pa, bulk = 13333 Pa.
          Required cell-data array: "StaticPressure" (Pa).

2. STL  - the matching wavy-shell geometry, used ONLY to locate the n wrinkle
          channels in each cross-section (their inner wall is not recoverable
          from the thin fluid ring alone):
              WavyShell_wnum9_gapThick_0.50mm.stl

--------------------------------------------------------------------------------
OUTPUT
--------------------------------------------------------------------------------
    centerline_sampling_method.png   (300 dpi, next to this script)

--------------------------------------------------------------------------------
METHOD (how the three traces are built)
--------------------------------------------------------------------------------
The domain runs along +z. z is "flipped" so the common inlet is at 0 mm and the
seal-zone outlet is at 30 mm; the x-axis is reported as % length (z / 30 * 100).
A fixed transition plane at z = 10.8 mm separates the upstream common lumen from
the seal zone.

  GEOMETRY FIT (one reference slice at z = z_max - 18.5 mm):
    - Fit the aorta wall (outer circle) from the outermost fluid cell per
      angular bin  -> center (cx, cy) and R_outer.
    - From the STL, recover the wrinkled graft wall as
          r_inner(theta) = r_mean + h0 * cos(n * theta + phi)
    - Cells with r_inner < r < R_outer are wrinkle (endoleak) cells. Split the
      ring into n angular sectors between wave peaks; each sector's centroid
      marks one channel. The per-channel sampling radius is 3x the median
      nearest-neighbour cell spacing.

  PER-SLICE SAMPLING (every 0.5 mm in z):
    - Upstream (z_flip < 10.8 mm): mean StaticPressure of cells within 0.5 mm of
      the axis  -> common-inlet trace.
    - Seal zone (11 <= z_flip <= 30 mm):
        * bulk trace      = mean of near-axis cells (r < 0.5 mm)
        * endoleak trace  = for each channel, mean of cells within r_cl of the
                            channel centroid; report mean +/- std across channels.

DEPENDENCIES:
    pip install numpy pyvista matplotlib scipy
================================================================================
"""

from pathlib import Path

import numpy as np
import pyvista as pv
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

# ==============================================================================
# CONFIGURATION  -- defaults point at the copies shipped beside this script
# ==============================================================================

HERE = Path(__file__).resolve().parent

VTU_PATH = HERE / "0.5mm_w9_g_13333_b_13333_20.vtu"
STL_PATH = HERE / "WavyShell_wnum9_gapThick_0.50mm.stl"
OUT_PATH = HERE / "centerline_sampling_method.png"

N = 9                           # wrinkle count n for this geometry

# ---- domain / sampling geometry (millimetres unless noted) -------------------
Z_TRANSITION_MM = 10.8          # plane splitting common lumen from seal zone
Z_SAMPLE_START  = 11.0          # seal-zone sampling window (start)
Z_SAMPLE_END    = 30.0          # seal-zone sampling window (end)
Z_TOTAL         = 30.0          # full length used to normalise to % centerline

DZ_STEP        = 0.5e-3         # axial sampling pitch (m)
DZ_TOL         = 0.3e-3         # axial slice half-thickness (m)
R_CL_TOL_BULK  = 0.5            # near-axis radius for common/bulk centerline (mm)

FIT_SLICE_TOL  = 0.3e-3         # half-thickness of the geometry-fit slice (m)
Z_FIT_FLIPPED  = 18.5           # flipped-z location of the geometry-fit slice (mm)
N_ANGLE_BINS   = 120            # angular bins for the outer-wall circle fit
N_CELL_SIZE_MULT = 3            # channel sampling radius = this x median cell pitch

# ---- style (matches the manuscript figure) -----------------------------------
COLOR_COMMON  = "black"
COLOR_BULK    = "#9F7E4C"
COLOR_WRINKLE = "#4754A4"
LINEWIDTH     = 5.0

plt.rcParams.update({
    "font.family":      "Arial",
    "font.weight":      "bold",
    "axes.labelweight": "bold",
    "axes.titleweight": "bold",
    "font.size":        22,
    "axes.labelsize":   25,
    "xtick.labelsize":  25,
    "ytick.labelsize":  25,
})


# ==============================================================================
# GEOMETRY HELPERS
# ==============================================================================

def fit_circle(x, y):
    """Least-squares circle fit. Returns (cx, cy, r)."""
    cx0, cy0 = x.mean(), y.mean()
    r0 = np.sqrt((x - cx0) ** 2 + (y - cy0) ** 2).mean()
    res = lambda p: np.sqrt((x - p[0]) ** 2 + (y - p[1]) ** 2) - p[2]
    return least_squares(res, [cx0, cy0, r0]).x


def find_outer_circle(x, y):
    """Fit the aorta wall from the outermost cell in each angular bin."""
    cx0 = (x.max() + x.min()) / 2
    cy0 = (y.max() + y.min()) / 2
    theta = np.arctan2(y - cy0, x - cx0)
    r = np.sqrt((x - cx0) ** 2 + (y - cy0) ** 2)
    bins = np.linspace(-np.pi, np.pi, N_ANGLE_BINS + 1)
    bx, by = [], []
    for i in range(N_ANGLE_BINS):
        m = (theta >= bins[i]) & (theta < bins[i + 1])
        if m.sum() > 0:
            idx = np.argmax(r[m])
            ii = np.where(m)[0]
            bx.append(x[ii[idx]])
            by.append(y[ii[idx]])
    return fit_circle(np.array(bx), np.array(by))


def median_nn_distance(x, y, max_pts=5000):
    """Median nearest-neighbour spacing of (x, y) cell centres."""
    xy = np.column_stack([x, y])
    _, uniq = np.unique(np.round(xy, 6), axis=0, return_index=True)
    pts = xy[uniq]
    if len(pts) > max_pts:
        idx = np.random.default_rng(42).choice(len(pts), max_pts, replace=False)
        pts = pts[idx]
    dd, _ = cKDTree(pts).query(pts, k=2)
    return np.median(dd[:, 1])


def locate_wrinkle_channels(cc, x_mm, y_mm):
    """
    Find the n wrinkle (endoleak) channel centroids and sampling radius.

    Uses one reference cross-section: fits the aorta wall from the VTU, then
    overlays the wavy graft wall from the STL to mask wrinkle cells, then splits
    the ring into n angular sectors between wave peaks.

    Returns dict with cx, cy, R_outer, centroids (n x 2, mm) and r_cl (mm).
    """
    z_max = cc[:, 2].max()
    z_mid = z_max - Z_FIT_FLIPPED * 1e-3
    sl = np.abs(cc[:, 2] - z_mid) < FIT_SLICE_TOL
    x_sl, y_sl = x_mm[sl], y_mm[sl]

    cx, cy, R_outer = find_outer_circle(x_sl, y_sl)

    # Wavy graft wall from the STL: r_inner(theta) = r_mean + h0 cos(n theta + phi)
    stl_pts = pv.read(str(STL_PATH)).points * 1000.0
    dxs = stl_pts[:, 0] - cx
    dys = stl_pts[:, 1] - cy
    r_stl = np.sqrt(dxs ** 2 + dys ** 2)
    th_stl = np.arctan2(dys, dxs)
    h0 = (r_stl.max() - r_stl.min()) / 2
    r_mean = (r_stl.max() + r_stl.min()) / 2
    phi = -N * th_stl[np.argmax(r_stl)]

    # Wrinkle cells = fluid between the wavy graft wall and the aorta wall
    dxc = x_sl - cx
    dyc = y_sl - cy
    r_cells = np.sqrt(dxc ** 2 + dyc ** 2)
    th_cells = np.arctan2(dyc, dxc)
    r_inner = r_mean + h0 * np.cos(N * th_cells + phi)
    wrinkle = (r_cells > r_inner) & (r_cells < R_outer)

    r_cl = N_CELL_SIZE_MULT * median_nn_distance(x_sl[wrinkle], y_sl[wrinkle])

    # n angular sectors between wave peaks -> one centroid per channel
    peaks = np.array([(2 * np.pi * k - phi) / N for k in range(N)])
    peaks = (peaks + np.pi) % (2 * np.pi) - np.pi
    peaks = np.sort(peaks)
    centroids = []
    for k in range(N):
        a1, a2 = peaks[k], peaks[(k + 1) % N]
        if a2 <= a1:
            sector = (th_cells >= a1) | (th_cells < a2)
        else:
            sector = (th_cells >= a1) & (th_cells < a2)
        m = wrinkle & sector
        if m.sum() > 0:
            centroids.append((x_sl[m].mean(), y_sl[m].mean()))

    return {
        "cx": cx, "cy": cy, "R_outer": R_outer,
        "centroids": np.array(centroids), "r_cl": r_cl,
    }


# ==============================================================================
# SAMPLING
# ==============================================================================

def sample_profiles(cc, p_static, geom):
    """
    Walk every 0.5 mm in z and build the three pressure traces.

    Returns three (z%, P) pairs: common inlet, bulk, and wrinkle (with std).
    """
    cx, cy = geom["cx"], geom["cy"]
    centroids, r_cl = geom["centroids"], geom["r_cl"]

    x_mm = cc[:, 0] * 1000.0
    y_mm = cc[:, 1] * 1000.0
    r_axis = np.sqrt((x_mm - cx) ** 2 + (y_mm - cy) ** 2)
    dist_to_centroid = [np.sqrt((x_mm - c[0]) ** 2 + (y_mm - c[1]) ** 2)
                        for c in centroids]

    z_max = cc[:, 2].max()
    z_positions = np.arange(cc[:, 2].min() + DZ_TOL,
                            cc[:, 2].max() - DZ_TOL, DZ_STEP)

    z_common, p_common = [], []
    z_bulk, p_bulk = [], []
    z_wrk, p_wrk_mean, p_wrk_std = [], [], []

    for z_raw in z_positions:
        z_flip = (z_max - z_raw) * 1000.0
        slice_mask = np.abs(cc[:, 2] - z_raw) < DZ_TOL

        if z_flip < Z_TRANSITION_MM:
            cl = slice_mask & (r_axis < R_CL_TOL_BULK)
            if cl.sum() >= 3:
                z_common.append(z_flip)
                p_common.append(p_static[cl].mean())

        elif Z_SAMPLE_START <= z_flip <= Z_SAMPLE_END:
            if slice_mask.sum() < 5:
                continue

            bulk_cl = slice_mask & (r_axis < R_CL_TOL_BULK)
            if bulk_cl.sum() > 0:
                z_bulk.append(z_flip)
                p_bulk.append(p_static[bulk_cl].mean())

            channel_means = []
            for d in dist_to_centroid:
                ch = slice_mask & (d < r_cl)
                if ch.sum() > 0:
                    channel_means.append(p_static[ch].mean())
            if len(channel_means) >= 2:
                arr = np.array(channel_means)
                z_wrk.append(z_flip)
                p_wrk_mean.append(arr.mean())
                p_wrk_std.append(arr.std())
            elif len(channel_means) == 1:
                z_wrk.append(z_flip)
                p_wrk_mean.append(channel_means[0])
                p_wrk_std.append(0.0)

    to_pct = lambda z: np.array(z) / Z_TOTAL * 100.0
    return {
        "common": (to_pct(z_common), np.array(p_common)),
        "bulk":   (to_pct(z_bulk),   np.array(p_bulk)),
        "wrinkle": (to_pct(z_wrk), np.array(p_wrk_mean), np.array(p_wrk_std)),
    }


# ==============================================================================
# PLOT
# ==============================================================================

def make_figure(profiles):
    fig, ax = plt.subplots(figsize=(11, 7))

    zc, pc = profiles["common"]
    zb, pb = profiles["bulk"]
    zw, pw, sw = profiles["wrinkle"]

    ax.plot(zc, pc, "-", color=COLOR_COMMON,  lw=LINEWIDTH, zorder=3)
    ax.plot(zb, pb, "-", color=COLOR_BULK,    lw=LINEWIDTH, zorder=3)
    ax.plot(zw, pw, "-", color=COLOR_WRINKLE, lw=LINEWIDTH, zorder=3)
    ax.fill_between(zw, pw - sw, pw + sw, color=COLOR_WRINKLE, alpha=0.15)

    ax.axvline(Z_TRANSITION_MM / Z_TOTAL * 100,
               color="gray", ls=":", lw=2, alpha=0.7)

    ax.set_xlabel("% Length Along Centerline", fontsize=25, fontweight="bold")
    ax.set_ylabel("Static Pressure [Pa]", fontsize=25, fontweight="bold")

    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(2.0)
    ax.tick_params(axis="both", direction="in", top=True, right=True,
                   width=1.8, length=6)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontweight("bold")

    fig.tight_layout()
    fig.savefig(str(OUT_PATH), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {OUT_PATH}")


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    if not VTU_PATH.exists():
        raise FileNotFoundError(f"VTU not found: {VTU_PATH}")
    if not STL_PATH.exists():
        raise FileNotFoundError(f"STL not found: {STL_PATH}")

    print(f"Reading VTU: {VTU_PATH.name}")
    vtu = pv.read(str(VTU_PATH))
    cc = vtu.cell_centers().points
    p_static = vtu.cell_data["StaticPressure"].astype(np.float64)
    np.nan_to_num(p_static, copy=False)

    x_mm = cc[:, 0] * 1000.0
    y_mm = cc[:, 1] * 1000.0

    print("Locating wrinkle channels (geometry fit)...")
    geom = locate_wrinkle_channels(cc, x_mm, y_mm)
    print(f"  center=({geom['cx']:.3f}, {geom['cy']:.3f}) mm  "
          f"R_outer={geom['R_outer']:.3f} mm  "
          f"channels={len(geom['centroids'])}  "
          f"r_cl={geom['r_cl']:.3f} mm")

    print("Sampling centerline / bulk / endoleak pressure...")
    profiles = sample_profiles(cc, p_static, geom)
    zc, pc = profiles["common"]
    zb, pb = profiles["bulk"]
    zw, pw, _ = profiles["wrinkle"]
    print(f"  common  : {len(zc):3d} pts   {pc.min():.0f}-{pc.max():.0f} Pa")
    print(f"  bulk    : {len(zb):3d} pts   {pb.min():.0f}-{pb.max():.0f} Pa")
    print(f"  endoleak: {len(zw):3d} pts   {pw.min():.0f}-{pw.max():.0f} Pa")

    make_figure(profiles)
    print("Done.")


if __name__ == "__main__":
    main()
