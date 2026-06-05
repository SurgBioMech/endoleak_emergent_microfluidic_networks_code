# S2.2.3: Self-Affine Networks (Per-Wrinkle Analysis)

**Supplementary Information S2.2.3 (Self-affine networks)**

Per-wrinkle analysis for the FEA-generated self-affine seal-zone geometries (the
realistic, deployed-endograft cases). The case presented in Fig. 2 is **j130**;
the geometry is the deployed j130 endograft in its artery.

This folder contains the **analysis script** (`fea_stent_wrinkle_analysis.py`),
the **geometry STLs**, and the **figure spreadsheet**
(`j130_2p0_sector_stats_86pct.xlsx`). Please read "Data of record and
reproducibility" below before comparing the script output to the spreadsheet.

## What the script does

Given one XFlow `.vtu` and three STL surfaces (fabric, artery, Ring C) and an
axial fraction `pct`:

1. Trims the VTU to the stent axial extent.
2. Keeps only endoleak-region cells (between fabric and artery) by ray-testing
   each cell center to the device axis through the fabric, then pruning cells
   enclosed by the fabric.
3. Picks the slice plane `z0` from `pct`.
4. Fits the artery inner circle at `z0` (center, reference radius `r_ref`).
5. Slices Ring C at `z0`, angle-clusters the contact points into "Ring C hits";
   the sectors between adjacent hits are the raw wrinkle sectors.
6. **Classifies each sector by velocity and splits the through-flow ones**
   (see the two steps below).
7. Per (sub)sector reports `lambda`, `h0`, `average_velocity`,
   `average_total_pressure`, and a `contained` flag; writes a CSV and a
   partitioning PNG.

### Step 6a: exclude contained wrinkles (the velocity step)

Some wrinkles sit *entirely between adjacent Ring-C struts*. These are stagnant /
recirculating rather than through-flow, a physically distinct regime that does
not belong on the hydraulic-resistance curve. The two populations separate
cleanly by mean velocity, so sectors below `VELOCITY_EXCLUDE_MS` (0.85 m/s) are
flagged `contained = True` and are excluded from the resistance analysis (they
are NOT split):

| population | average velocity | `contained` |
|------------|------------------|-------------|
| through-flow wrinkles | ~1.0 to 1.5 m/s | False |
| contained between Ring C | ~0.3 to 0.7 m/s | True |

### Step 6b: Fourier-minimum split of through-flow sectors

A wide through-flow sector spans more than one wrinkle. It is subdivided at the
local minimum of its wall-to-stent gap profile (the method the manuscript
describes, "subdivided at the local minima of the wall-to-stent distance
profile"). Across the sector:

```
dist(s) = r_ref - first_contact_distance(ray at theta_lo + s*(theta_hi - theta_lo))
f       = least-squares Fourier series fit of dist(s)        (4 harmonics)
s_min   = interior local minimum of f over s in [0.03, 0.97]
theta_split = theta_lo + s_min * (theta_hi - theta_lo)
```

The sector is cut at `theta_split` if the valley is prominent enough
(`SPLIT_PROMINENCE_FRAC`); single-wrinkle sectors are left whole. The split is at
the gap minimum, so the two halves are generally unequal. (`--no-split` recovers
the raw Ring-C partition.)

### Q* (Eq. S18)

Q* itself is evaluated in the figure spreadsheet from these ingredients:

```
A     = number_of_cells * cell_area
flux  = average_velocity * A
dP    = P_ref - average_total_pressure        (pre-stent reference pressure)
Q*    = 12 * mu * L * flux / (dP * (lambda * h0)^2),   mu = 0.0035
```

## Data of record and reproducibility (please read)

**The Fig. 2 self-affine data of record is the spreadsheet**
`j130_2p0_sector_stats_86pct.xlsx`. The script is provided to document and
reproduce the *method*; it is runnable and produces results **consistent with**
that spreadsheet.

- The original analysis was carried out in a **recentered, z-flipped coordinate
  frame** (center forced to the origin, a specific measurement plane). The
  standalone script works in the raw STL/VTU frame, so the measurement plane and
  center differ slightly. Individual per-wrinkle `lambda` values therefore differ
  by roughly **5 to 15%**.
- This does **not** affect the result: `lambda` and the flow quantities shift
  together with the plane, so the Q* vs `lambda/h0` collapse (what Fig. 2 shows)
  is robust to it. Per-wrinkle numbers are sensitive to the exact slice; the
  aggregate trend is not.

Running the script on the raw j130 data (Ring C = Ring-3, `pct = 0.15`) gives:

| quantity | script | spreadsheet (used data) |
|----------|--------|-------------------------|
| contained (excluded) wrinkles | 9 | 9 |
| contained velocity | 0.31 to 0.70 m/s | 0.28 to 0.64 m/s |
| through-flow velocity | 0.96 to 1.51 m/s | 0.91 to 1.58 m/s |
| through-flow `lambda` | ~2.0 to 4.8 mm | 1.96 to 4.63 mm |

The contained set, the through-flow velocities, and the `lambda` distribution all
match; individual values carry the few-percent frame offset described above.

## Coordinate note

STLs are in mm; the XFlow `.vtu` is in metres and is scaled to mm on load by
`--vtu-scale` (default 1000.0). Because the original analysis used a flipped
frame, the "86%" plane sits at the low-z (proximal) end of the raw geometry, near
Ring-3, so the raw-data run uses **Ring C = Ring-3** at `pct ~ 0.15`.

## Inputs

| Input | Source |
|-------|--------|
| `j130_2percentj130_stent_graft_fabric.stl` | Included (fabric / graft membrane). |
| `j130_2percentj130_FEA_scaled.stl` | Included (artery wall). |
| `j130_2percentRing-3.001.stl` | Included (Ring C; defines wrinkle boundaries). |
| `j130_2percentRing-4.001.stl`, `...Ring-5.001.stl` | Included (the other skeleton rings). |
| `j130_3percent_artery_scaling_1.vtu` | Not in the repo (464 MB). See Data availability. |

## Data availability

The CFD field is too large for GitHub and is archived on Zenodo:

> Zenodo DOI: **[10.5281/zenodo.20562714](https://doi.org/10.5281/zenodo.20562714)**
> Dataset: "Large .vtu data for 'Endoleaks as Emergent Microfluidic Networks' Submission"
> File: `j130_3percent_artery_scaling_1.vtu`

## Dependencies

```
pip install numpy pandas matplotlib pyvista
```

## Usage

```
python fea_stent_wrinkle_analysis.py \
    --vtu    j130_3percent_artery_scaling_1.vtu \
    --fabric j130_2percentj130_stent_graft_fabric.stl \
    --artery j130_2percentj130_FEA_scaled.stl \
    --ringC  j130_2percentRing-3.001.stl \
    --pct    0.15 \
    --out    j130_wrinkles.csv
```

`--no-split` disables the Fourier split (raw Ring-C partition only).

## Files included in this folder

| File | Description |
|------|-------------|
| `fea_stent_wrinkle_analysis.py` | The analysis script (partition, exclusion, Fourier-min split). |
| `j130_2p0_sector_stats_86pct.xlsx` | Figure spreadsheet: the data of record, with the Eq. S18 / Q* that went into Fig. 2. |
| `j130_2percent*.stl` | Fabric, artery, and the three skeleton rings (Ring-3 = Ring C). |
| `j130_wrinkles.csv` | Generated per-sector output (with the `contained` flag). |
| `j130_wrinkles.png` | Generated partitioning figure (excluded sectors greyed). |
| `j130_wrinkles.partition.npz` | Saved slab cloud + sector boundaries for instant re-plotting (no 464 MB reload). |

## Output columns (CSV)

`wrinkle_number, number_of_cells, theta_lo_rad, theta_hi_rad, lambda_mm,
h0_mm_raw, h0_mm, lambda_over_h0, average_velocity, average_total_pressure,
contained`
