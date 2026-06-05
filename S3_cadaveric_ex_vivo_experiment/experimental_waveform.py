"""
================================================================================
CADAVERIC EX VIVO EXPERIMENT - REPRESENTATIVE ENDOLEAK VELOCITY WAVEFORM
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization - benchtop cadaveric experiment

Supplementary Information, Section S3.2 (Data extraction and analysis).

PURPOSE:
    Builds the representative experimental endoleak velocity waveform shown in
    Fig. 1B. Pulsed-wave Doppler tracings over three pump cycles were digitized
    from the ultrasound image with WebPlotDigitizer; this script converts each
    digitized trace from pixels to velocity, places the three on a common time
    grid, and averages them point-by-point (mean +/- 1 SD).

INPUTS (in data/):
    replicate_1.csv, replicate_2.csv, replicate_3.csv
        Digitized traces, two columns (x_pixel, y_pixel), no header.
    velocity.csv
        y-pixel -> velocity calibration, three columns (x_pixel, y_pixel,
        velocity_cm_s).
    image_for_data.png
        The source ultrasound spectral-Doppler image (for reference).

OUTPUTS (next to this script):
    experimental_waveform.png        the representative mean +/- SD waveform
    experimental_waveform_mean.csv   time_s, mean_velocity_cm_s, std_velocity_cm_s

NOTE ON Fig. 1B:
    Fig. 1B in the manuscript overlays this experimental waveform with the CFD
    ensemble and the clinical (patient, S4) Doppler trace. Those other two
    sources are produced elsewhere; this script covers only the S3 experimental
    waveform, which is self-contained with the data in this folder.

DEPENDENCIES:
    pip install numpy pandas matplotlib

USAGE:
    python experimental_waveform.py
================================================================================
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

REP_FILES = [os.path.join(DATA, f"replicate_{i}.csv") for i in range(1, 4)]
VEL_CAL   = os.path.join(DATA, "velocity.csv")

# Common time axis the three traces are resampled onto (one pump cycle), and
# the interpolation resolution. T_CYCLE only sets the x-scale; each trace is
# stretched to span [0, T_CYCLE].
T_CYCLE = 0.8508036977   # s
N_GRID  = 400

EXP_COLOR = "#1f77b4"


def load_numeric_cols(path, n=2):
    """Read a digitized CSV and return its first n numeric columns (finite rows).

    NOTE: read with a header row (row 0 becomes column names), matching the
    original digitization workflow. For these headerless exports this drops the
    first row; the published calibration and waveform were built this way, so it
    is preserved here for exact reproducibility.
    """
    df = pd.read_csv(path)
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    num = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    arr = df[num[:n]].to_numpy(float)
    return arr[np.isfinite(arr).all(axis=1)]


def build_calibration(cal_path):
    """y-pixel -> velocity interpolator from the calibration CSV (x, y, vel)."""
    arr = load_numeric_cols(cal_path, n=3)
    y_cal, v_cal = arr[:, 1], arr[:, 2]
    order = np.argsort(y_cal)
    y_cal, v_cal = y_cal[order], v_cal[order]
    y_u, inv = np.unique(y_cal, return_inverse=True)   # average duplicate y
    v_u = np.zeros_like(y_u)
    cnt = np.zeros_like(y_u)
    for i, j in enumerate(inv):
        v_u[j] += v_cal[i]
        cnt[j] += 1
    v_u /= np.maximum(cnt, 1)
    interp = lambda yq: np.interp(np.asarray(yq, float), y_u, v_u,
                                  left=v_u[0], right=v_u[-1])
    return interp, (y_u.min(), y_u.max())


def should_flip_y(y_rep, v_normal, v_flipped):
    """Pixel y runs top-down; detect whether the trace needs flipping so that
    higher velocity reads as larger value."""
    y = y_rep[np.isfinite(y_rep)]
    if y.size < 20:
        return False
    q_lo, q_hi = np.quantile(y, 0.10), np.quantile(y, 0.90)

    def score(v):
        top = v[y_rep <= q_lo]; bot = v[y_rep >= q_hi]
        top, bot = top[np.isfinite(top)], bot[np.isfinite(bot)]
        return np.median(top) - np.median(bot) if top.size and bot.size else -np.inf

    return score(v_flipped) > score(v_normal)


def main():
    v_of_y, (y_min, y_max) = build_calibration(VEL_CAL)
    flip_y = lambda y: (y_min + y_max) - np.asarray(y, float)

    t_common = np.linspace(0, T_CYCLE, N_GRID)

    # Decide flip direction from the first replicate.
    rep0 = load_numeric_cols(REP_FILES[0])
    use_flip = should_flip_y(rep0[:, 1],
                             v_of_y(rep0[:, 1]),
                             v_of_y(flip_y(rep0[:, 1])))

    V_reps = []
    for path in REP_FILES:
        arr = load_numeric_cols(path)
        x, y = arr[:, 0], arr[:, 1]
        v = v_of_y(flip_y(y)) if use_flip else v_of_y(y)
        t = (x - x.min()) / (x.max() - x.min()) * T_CYCLE   # stretch to one cycle
        order = np.argsort(t)
        V_reps.append(np.interp(t_common, t[order], v[order]))

    V_stack = np.vstack(V_reps)
    mean = np.mean(V_stack, axis=0)
    std  = np.std(V_stack, axis=0)

    # Save the averaged waveform.
    out_csv = os.path.join(HERE, "experimental_waveform_mean.csv")
    pd.DataFrame({"time_s": t_common,
                  "mean_velocity_cm_s": mean,
                  "std_velocity_cm_s": std}).to_csv(out_csv, index=False)
    print(f"Wrote: {out_csv}")
    print(f"Peak mean velocity: {mean.max():.2f} cm/s   (y-flip: {use_flip})")

    # Plot mean +/- 1 SD.
    plt.rcParams["font.family"] = "Arial"
    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.fill_between(t_common, mean - std, mean + std, color=EXP_COLOR, alpha=0.25)
    ax.plot(t_common, mean, color=EXP_COLOR, linewidth=3.5)
    ax.grid(False)
    ax.tick_params(axis="both", direction="in", top=True, right=True, labelsize=14)
    ax.set_xlabel("Time (s)", fontsize=20, fontweight="bold")
    ax.set_ylabel("Velocity (cm/s)", fontsize=20, fontweight="bold")
    ax.set_title("Cadaveric experiment: endoleak velocity (mean +/- SD, 3 cycles)",
                 fontsize=13)
    fig.tight_layout()
    out_png = os.path.join(HERE, "experimental_waveform.png")
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_png}")


if __name__ == "__main__":
    main()
