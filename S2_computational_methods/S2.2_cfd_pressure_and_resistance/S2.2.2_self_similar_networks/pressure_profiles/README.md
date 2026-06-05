# S2.2.2 (Pressure Profiles): Centerline Sampling Method

**Supplementary Information S2.2.2 (Self-similar networks; pressure profiles, Figs. 1B-D)**

Reproduces the seal-zone static-pressure profile of Figure 1C using the
centerline sampling method, demonstrated on the cyclic (equal-pressure) endoleak
case. It samples three pressure traces along the flow direction and plots them
together:

- Common inlet (black): centerline of the upstream common lumen
- Bulk region (gold): centerline of the graft lumen
- Endoleak (blue): mean and standard deviation across the n wrinkle channels of
  the wavy seal-zone gap

The cyclic case holds both outlets at the same pressure
(`P_endoleak = P_bulk = 13,333 Pa`), so the traces show how pressure couples
between the bulk lumen and the endoleak gap along the seal zone.

## Method

1. Flip z so the common inlet is at 0 mm and the seal-zone outlet at 30 mm;
   report position as percent of length. A transition plane at z = 10.8 mm
   separates the common lumen from the seal zone.
2. Geometry fit on one reference slice: fit the aorta wall (outer circle) from
   the outermost fluid cells, overlay the wavy graft wall from the STL
   (`r_inner(theta) = r_mean + h0 cos(n theta + phi)`), and split the wrinkled
   ring into n angular sectors. Each sector centroid marks one channel; the
   per-channel sampling radius is 3x the median cell spacing.
3. Per-slice sampling every 0.5 mm: near-axis cells give the common/bulk traces;
   cells within the sampling radius of each channel centroid give the endoleak
   trace (mean and std across channels).

## Inputs

| Input | Source |
|-------|--------|
| `WavyShell_wnum9_gapThick_0.50mm.stl` | Included here (70 KB). The wavy-shell geometry, used only to locate the n = 9 wrinkle channels. |
| `0.5mm_w9_g_13333_b_13333_20.vtu` | Not in the repo (248 MB). See Data availability below. The cyclic XFlow field; requires the cell-data array `StaticPressure` (Pa). |

## Data availability

The CFD field for this case is too large to host on GitHub and is archived on
Zenodo:

> Zenodo DOI: **[10.5281/zenodo.20562714](https://doi.org/10.5281/zenodo.20562714)**
> Dataset: "Large .vtu data for 'Endoleaks as Emergent Microfluidic Networks' Submission"
> File: `0.5mm_w9_g_13333_b_13333_20.vtu`

Download that file into this folder (next to the script), then run the script.
The script expects it at the default path `VTU_PATH` defined at the top.

## Dependencies

```
pip install numpy pyvista matplotlib scipy
```

## Usage

```
python centerline_sampling_method.py
```

With both inputs present, the script writes `centerline_sampling_method.png`
(300 dpi) into this folder and prints the located channel count and the pressure
range of each trace.

## Files included in this folder

| File | Description |
|------|-------------|
| `centerline_sampling_method.py` | The analysis and plotting script. |
| `WavyShell_wnum9_gapThick_0.50mm.stl` | Wavy-shell geometry for channel location. |
| `centerline_sampling_method.png` | The generated Figure 1C output (shipped so the result is visible without the large input). |

## Notes

- This is the wrinkle wave count `n = 9` case (manuscript notation; the STL tag
  `wnum9` denotes the same count).
- For this representative run the fit located all 9 channels, with the three
  traces spanning roughly 13,340 to 13,800 Pa around the 13,333 Pa cyclic
  condition.
