# Endoleaks as Emergent Microfluidic Networks — Code

Code and representative data accompanying the manuscript
**"Endoleaks as Emergent Microfluidic Networks."**

The repository is organized to mirror the paper's Supplementary Information.
Each folder has its own README describing inputs, outputs, and how to run the
scripts. The large CFD field exports that some scripts consume are archived
separately on Zenodo (see Large data below).

## Layout (by Supplementary Information section)

| SI section | Folder | Contents |
|------------|--------|----------|
| S2.1.1 Simple wrinkles | `S2_computational_methods/S2.1_geometry_generation/S2.1.1_simple_wrinkles/` | Single-wrinkle channel geometry generation (Gmsh). |
| S2.1.2 Self-similar networks | `.../S2.1_geometry_generation/S2.1.2_self_similar_networks/` | Area-matched wrinkled inner-shell generation; outer-cylinder STL. |
| S2.1.3 Self-affine networks | `.../S2.1_geometry_generation/S2.1.3_self_affine_networks/` | Representative FEA-deployed seal-zone geometry (Blender + STL). |
| S2.2.1 Simple wrinkled channels | `S2_computational_methods/S2.2_cfd_pressure_and_resistance/S2.2.1_simple_wrinkled_channels/` | Slice metrics and Q* from XFlow output. |
| S2.2.2 Pressure profiles | `.../S2.2.2_self_similar_networks/pressure_profiles/` | Seal-zone static-pressure profiles (Fig. 1B-D). |
| S2.2.2 Wrinkle resistance | `.../S2.2.2_self_similar_networks/wrinkle_hydraulic_resistance/` | Per-wrinkle Q* via Eq. S18 (Fig. 2). |
| S2.2.3 Self-affine networks | `.../S2.2_cfd_pressure_and_resistance/S2.2.3_self_affine_networks/` | Per-wrinkle analysis of the FEA seal zone (Fig. 2). |
| S3 Cadaveric experiment | `S3_cadaveric_ex_vivo_experiment/` | Representative experimental Doppler waveform (Fig. 1B). |
| S4 Patient data | `S4_patient_data/` | Note only; clinical data not redistributed. |

S1 (Theoretical Derivation) is analytic; the conductance function G(lambda-bar)
was evaluated in Mathematica (NDSolve) and is not included as code.

## Large data (Zenodo)

The two large XFlow `.vtu` fields used by the S2.2.2 pressure-profile and S2.2.3
self-affine scripts are too large for GitHub and are archived on Zenodo:

> **DOI: [10.5281/zenodo.20562714](https://doi.org/10.5281/zenodo.20562714)**
> "Large .vtu data for 'Endoleaks as Emergent Microfluidic Networks' Submission"

Download the relevant file into the folder indicated by that folder's README,
then run its script.

## Dependencies

```
pip install -r requirements.txt
```

The scripts are plain Python 3. Some use commercial or GUI tools upstream that
are documented but not included (XFlow, Simpleware ScanIP, LS-DYNA, Blender,
ParaView, Mathematica, WebPlotDigitizer); see the per-folder READMEs.

## Notes

- Representative inputs/outputs are committed so most scripts run out of the box;
  full parametric sweeps are reproducible from the geometry scripts plus CFD.
- Geometry STLs are in millimetres; XFlow `.vtu` exports are in metres (scripts
  document any unit handling).

## License

Released under the MIT License (see `LICENSE`) — free to use, modify, and
redistribute with attribution.
