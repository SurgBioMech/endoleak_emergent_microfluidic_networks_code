"""
================================================================================
SINGLE-WRINKLE CFD SLICE FIELD PLOTTER
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization - simple wrinkled channels

Supplementary Information, Section S2.2.1 (Simple wrinkled channels).

PURPOSE:
    Visualizes the velocity-magnitude and total-pressure fields on the two
    cross-sectional slice planes used by compute_slice_metrics.py
    (z1 = 0.024 m, z2 = 0.029 m). This shows what the slice-averaging step
    operates on: the cells the plane cuts, colored by field value.

    The figure is a 2x2 grid:
        top row    = velocity magnitude at z1 and z2
        bottom row = total pressure   at z1 and z2
    Each panel title reports the slice-averaged value, which are exactly the
    quantities (v_bar, dP) that feed the dimensionless flow rate Q* (Eq. S18).
    Velocity panels share one color scale; pressure panels share another, so
    the near-constant velocity and the streamwise pressure drop are both
    visible at a glance.

    Cells are selected with the same slicing logic as compute_slice_metrics.py
    (the unique parent-mesh cells the plane intersects), so the slice means and
    cell counts shown here match that script's CSV output exactly.

DEPENDENCIES:
    pip install numpy pyvista matplotlib

USAGE:
    python plot_slice_fields.py                          # uses lambda_ho_10.47.vtu here
    python plot_slice_fields.py path/to/file.vtu
    python plot_slice_fields.py path/to/file.vtu --out fields.png

OUTPUT:
    <vtu_stem>_slice_fields.png
================================================================================
"""

import argparse
import os
from pathlib import Path

import numpy as np
import pyvista as pv
import matplotlib.pyplot as plt

HERE = Path(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_VTU = HERE / "lambda_ho_10.47.vtu"

Z_UPSTREAM   = 0.024
Z_DOWNSTREAM = 0.029

PRESSURE_FIELD = "TotalPressure"
VELOCITY_FIELD = "VelocityModule"


def slice_unique_cell_ids(mesh, z):
    """Unique parent-mesh cell ids the plane at height z intersects.

    Identical to the slicing in compute_slice_metrics.py, so the cells plotted
    here are exactly the cells that script averages.
    """
    if "vtkOriginalCellIds" not in mesh.cell_data:
        mesh.cell_data["vtkOriginalCellIds"] = np.arange(mesh.n_cells)
    sl = mesh.slice(normal=(0, 0, 1), origin=(0, 0, z), generate_triangles=True)
    return np.unique(sl.cell_data["vtkOriginalCellIds"])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vtu", type=Path, nargs="?", default=DEFAULT_VTU,
                    help="Path to input .vtu (default: lambda_ho_10.47.vtu here)")
    ap.add_argument("--z-upstream", type=float, default=Z_UPSTREAM)
    ap.add_argument("--z-downstream", type=float, default=Z_DOWNSTREAM)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    mesh = pv.read(str(args.vtu))
    centers = mesh.cell_centers().points

    vel = np.asarray(mesh.cell_data[VELOCITY_FIELD])
    pres = np.asarray(mesh.cell_data[PRESSURE_FIELD])

    planes = [("z1", args.z_upstream), ("z2", args.z_downstream)]
    masks = {tag: slice_unique_cell_ids(mesh, z) for tag, z in planes}

    # Shared color scales: one for velocity, one for pressure. Robust
    # (percentile) limits suppress a few near-wall outlier cells that would
    # otherwise stretch the scale and wash out the streamwise pressure drop.
    vel_all = np.concatenate([vel[masks[t]] for t, _ in planes])
    pres_all = np.concatenate([pres[masks[t]] for t, _ in planes])
    v_lo, v_hi = np.nanpercentile(vel_all, [1, 99])
    p_lo, p_hi = np.nanpercentile(pres_all, [2, 98])

    # Marker size in points^2, chosen so the cells roughly tile the section.
    msize = 18

    fig, axes = plt.subplots(2, 2, figsize=(10, 9), constrained_layout=True)

    rows = [
        ("Velocity magnitude", VELOCITY_FIELD, vel, "viridis", v_lo, v_hi, "|u| [m/s]", "%.3f"),
        ("Total pressure",     PRESSURE_FIELD, pres, "plasma",  p_lo, p_hi, "p_total [Pa]", "%.1f"),
    ]

    for r, (row_label, _field, data, cmap, lo, hi, cbar_label, fmt) in enumerate(rows):
        for c, (tag, z) in enumerate(planes):
            ax = axes[r, c]
            m = masks[tag]
            x = centers[m, 0] * 1e3   # mm
            y = centers[m, 1] * 1e3   # mm
            vals = data[m]
            mean_val = float(np.nanmean(vals))

            sc = ax.scatter(x, y, c=vals, cmap=cmap, vmin=lo, vmax=hi,
                            s=msize, marker="s", linewidths=0)
            ax.set_aspect("equal")
            ax.set_title(f"{row_label} at {tag} (z = {z:.3f} m)\n"
                         f"slice mean = {fmt % mean_val} "
                         f"({'m/s' if r == 0 else 'Pa'}), n = {m.size} cells",
                         fontsize=10)
            ax.set_xlabel("x [mm]")
            ax.set_ylabel("y [mm]")
            cb = fig.colorbar(sc, ax=ax, shrink=0.85)
            cb.set_label(cbar_label)

    dp = float(np.nanmean(pres[masks["z1"]]) - np.nanmean(pres[masks["z2"]]))
    vbar = 0.5 * (float(np.nanmean(vel[masks["z1"]])) + float(np.nanmean(vel[masks["z2"]])))
    fig.suptitle(
        f"{args.vtu.stem}: slice fields (S2.2.1)\n"
        f"v_bar = {vbar:.3f} m/s,   dP = {dp:.1f} Pa across L = "
        f"{args.z_downstream - args.z_upstream:.3f} m",
        fontsize=12,
    )

    out = args.out if args.out else HERE / f"{args.vtu.stem}_slice_fields.png"
    fig.savefig(out, dpi=150)
    print(f"Wrote: {out}")


if __name__ == "__main__":
    main()
