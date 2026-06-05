"""
================================================================================
SINGLE-WRINKLE CFD SLICE ANALYSIS
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization - simple wrinkled channels
Input:   One XFlow .vtu field (final frame) for a single-wrinkle channel

Supplementary Information, Section S2.2.1 (Simple wrinkled channels).

PURPOSE:
    Per-VTU slice analysis for the constant-area single-wrinkle (wavy-cylinder)
    study. Given one XFlow .vtu file:

    1. Slice the mesh perpendicular to the flow axis at z = Z_UPSTREAM and
       z = Z_DOWNSTREAM (defaults: 0.024 m and 0.029 m).
    2. For each slice, identify the unique parent-mesh cells the plane
       intersects, then average TotalPressure and VelocityModule over those
       cells.
    3. Report:
         A_slice  = (# unique cells at Z_UPSTREAM) * cell_face_area  [m^2]
         v_bar    = mean of slice-avg velocities at the two z-planes [m/s]
         dP       = P(Z_UPSTREAM) - P(Z_DOWNSTREAM)                  [Pa]
                    (pressure drop across the slab of length L = z2 - z1)

    These are the quantities that feed the dimensionless flow rate
    Q* = 12 * mu * L * Q / (dP * A^2) (Eq. S18), with Q = v_bar * A.

    The mesh is assumed to be uniform cubic LBM cells; the cube edge length
    defaults to 7.5e-5 m (matches the constant-area sweep) but can be overridden
    with --cell-edge, or auto-detected from the first cell's volume with
    --auto-cell-edge.

DEPENDENCIES:
    pip install numpy pandas pyvista

USAGE:
    python compute_slice_metrics.py path/to/lambda_ho_X.vtu
    python compute_slice_metrics.py path/to/file.vtu --csv summary.csv
    python compute_slice_metrics.py path/to/file.vtu --auto-cell-edge
    python compute_slice_metrics.py path/to/file.vtu --z-upstream 0.024 --z-downstream 0.029

REQUIRED VTU FIELDS:
    TotalPressure  (Pa)   and   VelocityModule (m/s)
    These are XFlow's default cell-data names; if you re-export with different
    names, edit PRESSURE_FIELD / VELOCITY_FIELD below.
================================================================================
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyvista as pv

Z_UPSTREAM   = 0.024
Z_DOWNSTREAM = 0.029
DEFAULT_CELL_EDGE = 7.5e-5

PRESSURE_FIELD = "TotalPressure"
VELOCITY_FIELD = "VelocityModule"


def slice_unique_cell_ids(mesh: pv.DataSet, z: float) -> np.ndarray:
    if "vtkOriginalCellIds" not in mesh.cell_data:
        mesh.cell_data["vtkOriginalCellIds"] = np.arange(mesh.n_cells)
    sl = mesh.slice(normal=(0, 0, 1), origin=(0, 0, z), generate_triangles=True)
    return np.unique(sl.cell_data["vtkOriginalCellIds"])


def slice_metrics(mesh: pv.DataSet, z: float, cell_face_area: float) -> dict:
    ids = slice_unique_cell_ids(mesh, z)
    p = mesh.cell_data[PRESSURE_FIELD][ids]
    v = mesh.cell_data[VELOCITY_FIELD][ids]
    return {
        "z":            z,
        "n_cells":      int(ids.size),
        "area_m2":      ids.size * cell_face_area,
        "avg_pressure": float(np.nanmean(p)) if ids.size else np.nan,
        "avg_velocity": float(np.nanmean(v)) if ids.size else np.nan,
    }


def cell_edge_from_mesh(mesh: pv.DataSet) -> float:
    sized = mesh.compute_cell_sizes(volume=True)
    vol = float(sized.cell_data["Volume"][0])
    return vol ** (1.0 / 3.0)


def analyze(vtu_path: Path, cell_edge: float, z1: float, z2: float) -> dict:
    mesh = pv.read(str(vtu_path))
    face_area = cell_edge ** 2

    s_up = slice_metrics(mesh, z1, face_area)
    s_dn = slice_metrics(mesh, z2, face_area)

    v_bar = float(np.nanmean([s_up["avg_velocity"], s_dn["avg_velocity"]]))
    dP    = s_up["avg_pressure"] - s_dn["avg_pressure"]

    return {
        "vtu_file":              vtu_path.name,
        "cell_edge_m":           cell_edge,
        "cell_face_area_m2":     face_area,
        "z_upstream":            z1,
        "z_downstream":          z2,
        "slab_length_L_m":       z2 - z1,
        "n_cells_upstream":      s_up["n_cells"],
        "n_cells_downstream":    s_dn["n_cells"],
        "A_slice_upstream_m2":   s_up["area_m2"],
        "avg_pressure_upstream":   s_up["avg_pressure"],
        "avg_pressure_downstream": s_dn["avg_pressure"],
        "avg_velocity_upstream":   s_up["avg_velocity"],
        "avg_velocity_downstream": s_dn["avg_velocity"],
        "v_bar_m_s":             v_bar,
        "pressure_drop_Pa":      dP,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vtu", type=Path, help="Path to input .vtu file")
    ap.add_argument("--z-upstream",   type=float, default=Z_UPSTREAM,   help=f"Upstream slice z [m] (default {Z_UPSTREAM})")
    ap.add_argument("--z-downstream", type=float, default=Z_DOWNSTREAM, help=f"Downstream slice z [m] (default {Z_DOWNSTREAM})")
    ap.add_argument("--cell-edge",    type=float, default=DEFAULT_CELL_EDGE, help=f"Cube cell edge length [m] (default {DEFAULT_CELL_EDGE:g})")
    ap.add_argument("--auto-cell-edge", action="store_true", help="Compute cell edge from the mesh's first cell volume instead of using --cell-edge")
    ap.add_argument("--csv", type=Path, default=None, help="Optional CSV path to save the one-row summary")
    args = ap.parse_args()

    if args.auto_cell_edge:
        edge = cell_edge_from_mesh(pv.read(str(args.vtu)))
    else:
        edge = args.cell_edge

    result = analyze(args.vtu, edge, args.z_upstream, args.z_downstream)

    df = pd.DataFrame([result])
    print(df.T.to_string(header=False))

    if args.csv:
        df.to_csv(args.csv, index=False, float_format="%.10g")
        print(f"\nWrote: {args.csv}")


if __name__ == "__main__":
    main()
