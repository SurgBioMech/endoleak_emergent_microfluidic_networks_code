# S2.2.1: Simple Wrinkled Channels (CFD Post-Processing)

**Supplementary Information S2.2.1 (Simple wrinkled channels)**

Computes the dimensionless flow rate Q* for the simple single-wrinkle channels
(geometries from S2.1.1) from their XFlow CFD output. This is the simplest of
the three post-processing pipelines and the most direct check of the universal
Q* scaling shown in Fig. 2.

## What the script does

`compute_slice_metrics.py` takes one XFlow `.vtu` field (final frame) and:

1. Slices the mesh perpendicular to the flow axis at `z1 = 0.024 m` and
   `z2 = 0.029 m`.
2. At each slice, finds the unique parent-mesh cells the plane intersects and
   averages `TotalPressure` and `VelocityModule` over them.
3. Reports the mean axial velocity `v_bar` (average of the two slice
   velocities), the pressure drop `dP = P(z1) - P(z2)`, the slab length
   `L = z2 - z1`, and the slice area `A = n_cells * cell_face_area`.

These feed the dimensionless flow rate (Eq. S18):

```
Q* = 12 * mu * L * Q / (dP * A^2),   with   Q = v_bar * A
```

The lattice is uniform cubic LBM cells; the cube edge defaults to `7.5e-5 m`
(the discretization used for this sweep) and the slice area follows as
`n_cells * (cell_edge)^2`.

## Simulation setup (from the paper)

| Setting | Value |
|---------|-------|
| Solver | XFlow (lattice-Boltzmann, GPU) |
| Inlet velocity | 0.6 m/s (uniform) |
| Outlet pressure | 6666 Pa (uniform) |
| Lattice discretization | 7.5e-5 m (no further refinement) |
| Slice planes | z1 = 0.024 m, z2 = 0.029 m |
| Viscosity (representative case here) | 0.0035 Pa s (whole blood) |

## Dependencies

```
pip install numpy pandas pyvista       # compute_slice_metrics.py
pip install matplotlib                  # additional, for plot_slice_fields.py
```

## Usage

```
python compute_slice_metrics.py path/to/lambda_ho_X.vtu
python compute_slice_metrics.py path/to/file.vtu --csv summary.csv
python compute_slice_metrics.py path/to/file.vtu --auto-cell-edge
```

`--auto-cell-edge` derives the cube edge from the volume of the first cell (use
this if the discretization differs from the 7.5e-5 m default). Required `.vtu`
cell-data fields are `TotalPressure` (Pa) and `VelocityModule` (m/s), which are
XFlow's defaults; edit `PRESSURE_FIELD` / `VELOCITY_FIELD` at the top of the
script if your export uses different names.

## Files included in this folder

| File | Description |
|------|-------------|
| `compute_slice_metrics.py` | The analysis script (v_bar, dP, Q* inputs). |
| `plot_slice_fields.py` | Plots the velocity-magnitude and total-pressure fields on the two slice planes (see Visualization below). |
| `lambda_ho_10.47.vtu` | One representative XFlow field (lambda/h0 = 10.47, mu = 0.0035 Pa s). Same case shipped as the geometry example in S2.1.1, so it can be traced end to end. |
| `lambda_ho_10.47_summary.csv` | The metrics script's output for that case (sample result, for verification). |
| `lambda_ho_10.47_slice_fields.png` | The field figure for that case. |

## Visualization

`plot_slice_fields.py` shows what the slice-averaging operates on. It produces a
2x2 figure: velocity magnitude (top) and total pressure (bottom) on the two
slice planes z1 = 0.024 m and z2 = 0.029 m. It reuses the exact slicing logic of
`compute_slice_metrics.py`, so each panel's slice mean and cell count match the
CSV. Velocity panels share one color scale and pressure panels another (robust
percentile limits), so the near-constant velocity (mass conservation) and the
streamwise pressure drop are both visible.

```
python plot_slice_fields.py                 # uses lambda_ho_10.47.vtu here
python plot_slice_fields.py path/to/file.vtu
```

In the representative figure, velocity peaks mid-channel (about 1.5 m/s) and is
nearly identical between the two planes; total pressure tracks the velocity
(it carries the dynamic head) and its core is visibly larger at z1 than z2,
reflecting the 324 Pa drop.

The full sweep (12 lambda/h0 cases, plus higher-viscosity variants) is not
committed here; it lives on the lab storage. Running the script on any one
`.vtu` reproduces its row of the summary table.

## Representative result

For `lambda_ho_10.47.vtu`: `v_bar` = 0.601 m/s, `dP` = 324 Pa, `L` = 5 mm,
450 cells per slice (`A` = 2.53e-6 m^2), giving Q* approximately 0.15.
The `v_bar` matching the 0.6 m/s inlet confirms mass conservation across the
slab.
