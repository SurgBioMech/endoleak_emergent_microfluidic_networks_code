# S2.1.2: Self-Similar Wrinkle Networks

**Supplementary Information § S2.1.2 (Self-similar networks)**

Extends the single-wrinkle geometry of § S2.1.1 to a multi-channel idealization
of the endograft-artery complex: `n` identical wrinkles arrayed around a common
lumen, mimicking the periodic ring structure of a deployed stent. The wrinkled
shell is sized so that the cumulative endoleak cross-section matches a prescribed
annular gap, allowing `lambda/h0` to be varied (through `n`) while holding total
gap capacity fixed.

---

## What is and isn't reproducible here

This stage is **partly manual**; only the wrinkled-shell generation is scripted.

| Step | Tool | In this repo? |
|------|------|---------------|
| Smooth outer cylinder (lumen) | provided | Yes, STL included |
| Wrinkled inner shell generation | Python (this script) | Yes, scripted |
| Boolean subtraction (shell from lumen) to fluid domain | Simpleware ScanIP | No, manual (commercial) |
| Concentric placement; shell shortened vs. lumen for a common upstream region | Simpleware ScanIP | No, manual |
| Separate bulk / endoleak outlet surfaces for independent pressure BCs | Simpleware ScanIP | No, manual |

The ScanIP mask-to-STL conversion also introduces the controlled geometric
heterogeneity discussed in the text. The scripted output below is the **input**
to that manual ScanIP step, not the final CFD domain.

---

## Physical model

The wrinkled inner profile, in polar coordinates:

```
r(theta) = r_shrunk - A + A * sin(n * theta),    r_shrunk = (1 - epsilon) * r_lumen
```

- `r_shrunk` sets the wrinkle **crest** radius; the **trough** sits at `r_shrunk - 2A`.
- `epsilon = 0.025` keeps the crest just inside the lumen so the shell never
  touches the outer wall.
- For each target gap thickness `t`, the amplitude `A` is found by **bisection**
  so the wrinkled cross-section encloses exactly the area that yields the target
  annular gap `A_gap(t)` when subtracted from the lumen.

The gap-area target is the empirical linear fit (from ScanIP-measured reference
shells at `t ∈ {0.40, 0.60, 0.80, 1.00} mm`, `n ∈ {9, 11, 13, 15, 21}`):

```
A_gap(t) = 19.258 * t + 0.947   [mm^2]
```

resampled at 0.05 mm steps over `t ∈ [0.20, 2.00] mm`.

---

## Parameters

| Parameter | Value |
|-----------|-------|
| Wrinkle counts `n` (`WAVE_NUMBERS`) | 9, 11, 13, 15 |
| Gap-thickness levels `t` | 0.20 to 2.00 mm, 0.05 mm steps (37 levels) |
| Shrink factor `epsilon` | 0.025 |
| Bisection iterations | 60 |
| Angular resolution | 720 samples/loop |

The generator produces every `(n, t)` combination. The area-matched subset
actually carried forward to CFD (§ S2.2.2 reports **20** self-similar geometries:
`n ∈ {9, 11, 13, 15}` × five cross-sections) is selected downstream.

---

## Units

The outer cylinder STL is in **mm**. The script converts it to **m** internally,
so the exported wrinkled-shell STLs are in **meters**; they are reconciled with
the lumen on import into ScanIP. (The preview below rescales the shell to mm to
overlay the two correctly.)

---

## Dependencies

```
pip install numpy trimesh shapely mapbox-earcut   # generation
pip install plotly                                # additional, for the preview only
```

`mapbox-earcut` provides the polygon triangulation engine that
`trimesh.creation.extrude_polygon` requires.

## Usage

```
python self_similar_networks_wrinkled_inner_cylinder.py
```

## Output

Open wrinkled-shell STLs (sidewalls only, no end caps, for clean Boolean
subtraction), named:

```
WavyShell_wnum<n>_gapThick_<t>mm.stl
```

The `wnum` tag denotes the wrinkle count `n` (retained for pipeline compatibility).

---

## Files included in this folder

| File | Description |
|------|-------------|
| `self_similar_networks_outer_cylinder.stl` | Smooth outer cylinder / lumen (~10 mm dia × ~33 mm, in mm). The reference geometry the script reads. |
| `WavyShell_wnum13_gapThick_1.00mm.stl` | One representative wrinkled inner shell (`n=13`, `t=1.00 mm`, in m). |
| `self_similar_network_preview.html` | Interactive 3D preview (see below). |

## Interactive preview (no software required)

**`self_similar_network_preview.html`** overlays the outer cylinder (rendered
semi-transparent) with the representative wrinkled inner shell nested inside it.
Double-click to open in any browser (drag to rotate, scroll to zoom) to see
the self-similar network concept directly. The plotting library is embedded, so
it works offline.

> Note: the shell here spans the full lumen length; the axial shortening that
> creates the common upstream region is done later in ScanIP (see table above).

To regenerate the preview:

```
python preview_geometry.py
```

---

## Downstream

The ScanIP-built dual-outlet fluid domains are simulated in **XFlow** (§ S2.2.2)
and post-processed by `centerline_sampling_method.py` (pressure profiles,
Figs. 1B-D) and `self_similar_analysis_wrinkle_pipeline.py` (per-wrinkle Q*,
Fig. 2) in the `S2.2_cfd_postprocessing/` directory.
