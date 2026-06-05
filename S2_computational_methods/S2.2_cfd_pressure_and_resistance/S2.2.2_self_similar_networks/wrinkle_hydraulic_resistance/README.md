# S2.2.2 (Per-Wrinkle Hydraulic Resistance): Q* via Eq. S18

**Supplementary Information S2.2.2 (Self-similar networks; per-wrinkle hydraulic resistance, Fig. 2)**

Isolates each wrinkle channel in a self-similar cross-section and computes the
dimensionless flow rate Q* per wrinkle, the quantity plotted against lambda/h0
in Fig. 2. This is the focused core of the analysis: it produces the inputs to
Eq. S18 and applies it directly.

```
Q* = 12 * mu * L * Q_CFD / (dP * A^2),     Q_CFD = v_bar * A
```

Per wrinkle:

| Symbol | Meaning |
|--------|---------|
| `A` | cross-sectional area at z2, from an alpha-shape of the wrinkle's points |
| `v_bar` | mean of the slice-averaged axial velocity at z1 and z2 |
| `dP` | slice-averaged pressure at z2 minus that at z1 |
| `L` | z2 - z1 = 0.005 m |
| `mu` | dynamic viscosity (0.035 Pa s for this slice set) |

`lambda` (peak-to-peak chord) and `2h0` (peak-to-valley amplitude) are also
reported per wrinkle, so Q* can be plotted against `lambda/h0`.

## Method

1. Load the two slice exports (z1 = 0.015 m, z2 = 0.02 m) for each gap as
   whitespace-delimited TXT (X Y Z, then Velocity or Pressure).
2. Mask the central stent footprint with the bulk STL: points within `TOL_BULK`
   of the STL footprint are dropped, leaving the wrinkled gap.
3. Build a master segmentation from the canonical case (gap = 6666, z2): unwrap
   the gap outline to a theta-vs-radial-thickness profile, smooth it
   (Savitzky-Golay), find exactly N peaks/valleys (N = wave count), and let each
   valley-bounded angular sector be one persistent WrinkleID (1..N).
4. For every gap, inherit WrinkleIDs by nearest-neighbour matching, then per
   wrinkle average velocity and pressure at z1 and z2 and compute the area at z2
   by alpha-shape triangulation.
5. Pull `lambda` and `2h0` from the unwrapped master profile.
6. Apply Eq. S18 per (gap, wrinkle).

## Relationship to the development pipeline

This is a distillation of a much larger sweep notebook. The full pipeline ran
every (thickness, wave, gap) combination at two viscosities and emitted many
diagnostic image folders and several Excel workbooks. Those have been removed;
the algorithms that isolate wrinkles and produce the Eq. S18 inputs are
unchanged. The dimensionless quantity here is Q* exactly as defined in Eq. S18.
(An earlier development workbook reported a related but different group,
`12 mu L Q / (h0^3 dP lambda)`, which equals `Q* * lambda/h0`; this script uses
Eq. S18.)

## Inputs

| Input | Source |
|-------|--------|
| `slice_txt/g_6666/<z>_<Velocity\|Pressure>_0.6_w9_g_6666_b_13333.txt` | Included here (4 files: 2 z-slices x velocity/pressure). XFlow uniform-raster slice exports. |
| `BC_Bulk_w9_0.6mm.stl` | Included here. Central stent footprint for masking. |

The shipped example is **thickness = 0.6 mm, wave = w9, mu = 0.035 Pa s,
gap = 6666 Pa** (one of the five endoleak-outlet pressures in the full study).
Only this one gap is included to keep the repo small; the script's `GAPS` list
can be extended to `["0", "3333", "6666", "9999", "13333"]` if you have the full
data. (0.6 mm / w9 is the closest fully populated case to the w9 example in the
pressure-profiles folder; the 0.5 mm slice set was not available.)

## Data availability

The representative case ships in this folder, so the script runs out of the box.
The complete slice-export dataset (all thicknesses, waves, gaps, and both
viscosities) is not archived: it is reproducible by regenerating the self-similar
geometries (Section S2.1.2) and rerunning the CFD, then exporting the slice
fields as described in Section S2.2.2.

## Dependencies

```
pip install numpy pandas matplotlib trimesh scipy
```

## Usage

```
python self_similar_analysis_wrinkle_pipeline.py
```

Writes `wrinkle_hydraulic_resistance_Qstar.csv` and `segmentation_w9_0.6mm.png`
into this folder.

## Files included in this folder

| File | Description |
|------|-------------|
| `self_similar_analysis_wrinkle_pipeline.py` | The distilled analysis script. |
| `slice_txt/g_6666/` | Representative slice exports (4 TXT files: 2 z-slices x velocity/pressure). |
| `BC_Bulk_w9_0.6mm.stl` | Bulk footprint for masking. |
| `wrinkle_hydraulic_resistance_Qstar.csv` | Per (gap, wrinkle) metrics and Q* (generated output). |
| `segmentation_w9_0.6mm.png` | Master segmentation with lambda and 2h0 overlays (generated output). |

## Output columns (CSV)

`thickness, wave, gap, wrinkle_id, lambda, two_h0, h0, lambda_over_h0, area,
v_z02, v_z015, v_bar, p_z02, p_z015, delta_P, L, mu, Q_CFD, Qstar`

## Representative result

For 0.6 mm / w9, the 9 wrinkles span `lambda/h0` approximately 5.2 to 5.9 with
Q* approximately 0.27 to 0.30 (median 0.28). This sits on the same G(lambda/h0)
trend as the simple-wrinkle result of S2.2.1 (Q* approximately 0.15 at
lambda/h0 = 10.47): Q* is higher at the lower lambda/h0 here. Q* is
dimensionless, so the different viscosity between the two folders does not affect
the comparison.
