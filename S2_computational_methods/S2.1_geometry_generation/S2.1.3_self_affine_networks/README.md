# S2.1.3: Self-Affine Networks (FEA-Generated)

**Supplementary Information S2.1.3 (Self-affine networks)**

Self-affine networks are the most realistic of the three geometry classes. They
reproduce endograft-artery seal-zone geometries that more closely reflect in
vivo conditions than the idealized self-similar networks of S2.1.2, with
considerable variation in `lambda/h0` in both the axial and circumferential
directions.

## Why there is no generation script here

Unlike S2.1.1 and S2.1.2, this stage is not produced by a standalone Python
script. The geometry comes from a finite-element deployment simulation followed
by manual geometric preparation:

1. A high-fidelity model of a commercially available endograft was built in Gmsh,
   and arteries of varying diameter were used as outer cylinders to set the
   stent-oversizing ratio.
2. Dynamic-explicit analysis in LS-DYNA simulated in silico endograft
   deployment. The deployment workflow is described in our prior work (ref [S4]
   in the Supplementary Information).
3. Post-deployment geometries (artery, endograft membrane, endograft rings) were
   imported into Blender for manual preparation: trimming axially to retain four
   consecutive rings spanning the seal zone, preserving a common upstream
   channel proximal to the leading ring, capping the proximal end with a flat
   inlet face, and capping the distal end with two coplanar faces that separate
   the bulk region (interior to the membrane) from the endoleak region (between
   membrane and artery wall) so the two outlet pressures can be set
   independently.
4. The final geometry was exported as an STL for import into XFlow.

Because steps 2 and 3 are commercial-tool and manual operations, this folder
provides the representative artifacts directly rather than code.

The realization included here corresponds to a stent-oversizing ratio of
approximately 25% (one of the two self-affine cases in S2.1.3). The
`two_percent_scaling` label in the filenames is the internal model tag from the
deployment study and is retained for traceability; it does not denote the
oversizing ratio.

## Files included in this folder

| File | Description |
|------|-------------|
| `j31_two_percent_scaling.blend` | Blender project file for the manual preparation step. Open in Blender to inspect the trimmed four-ring seal zone, the preserved upstream channel, and the inlet / dual-outlet cap faces. |
| `j31_two_percent_scaling_fluid_domain.stl` | The exported fluid-domain surface (the cut geometry sent to XFlow), for the ~25% oversizing case. About 197k faces, ~33 mm diameter by ~61 mm long, in mm. Open (not watertight) by design, since the inlet and the two outlet faces are the flow boundaries. |
| `j31_two_percent_scaling_fluid_domain_preview.html` | Interactive 3D preview (see below). |

## Interactive preview (no software required)

`j31_two_percent_scaling_fluid_domain_preview.html` is a standalone interactive
3D view of the fluid-domain STL. Double-click to open in any web browser (drag
to rotate, scroll to zoom). The plotting library is embedded, so it works
offline with no CAD software.

The full STL has roughly 197k faces, which is heavy to render live, so the
preview decimates the mesh for display only. The STL on disk is unchanged. To
regenerate the preview:

```
python preview_geometry.py
```

Dependencies for the preview:

```
pip install trimesh numpy plotly
pip install fast-simplification   # optional, lighter preview
```

## Downstream

The fluid-domain STL is simulated in XFlow (S2.2.3) with the dual-outlet
structure of the self-similar networks retained (bulk outlet held at fixed
pressure, endoleak outlet at zero). Because of the axial and circumferential
heterogeneity, post-processing is done directly on the unstructured `.vtu` field
rather than on slices, by `fea_stent_wrinkle_analysis.py` in the
`S2.2_cfd_postprocessing/` directory.
