#!/usr/bin/env python3
"""
================================================================================
SELF-AFFINE NETWORK - INTERACTIVE GEOMETRY PREVIEW
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization (Supplementary Information S2.1.3)

PURPOSE:
    Writes a self-contained interactive 3D HTML preview of the representative
    self-affine fluid-domain STL. This lets a reader inspect the realistic,
    FEA-generated seal-zone geometry in a browser without a CAD viewer.

    The full-resolution STL has ~200k faces, which is heavy to render live, so
    the mesh is decimated for display only (the shipped STL is unchanged). If
    the decimation backend (fast-simplification) is not installed, the full
    mesh is plotted instead.

    The HTML embeds plotly.js and so opens offline with no further software.

DEPENDENCIES:
    pip install trimesh numpy plotly
    pip install fast-simplification    # optional, for lighter preview

USAGE:
    python preview_geometry.py

OUTPUT:
    j31_two_percent_scaling_fluid_domain_preview.html  (standalone)
================================================================================
"""

import os
import trimesh
import numpy as np
import plotly.graph_objects as go

HERE = os.path.dirname(os.path.abspath(__file__))
STL_PATH = os.path.join(HERE, "j31_two_percent_scaling_fluid_domain.stl")
OUT_HTML = os.path.join(HERE, "j31_two_percent_scaling_fluid_domain_preview.html")

# Target face count for the on-screen preview (display only; the STL on disk is
# never modified). Set to None to skip decimation and plot the full mesh.
PREVIEW_TARGET_FACES = 45000


def load_for_preview(path, target_faces=PREVIEW_TARGET_FACES):
    """Load the STL and, if possible, decimate it to target_faces for display."""
    mesh = trimesh.load(path)
    n_faces = len(mesh.faces)
    print(f"Loaded {os.path.basename(path)}: {n_faces} faces")

    if target_faces is None or n_faces <= target_faces:
        return mesh

    try:
        # trimesh routes to fast-simplification when it is installed.
        ratio = target_faces / n_faces
        reduced = mesh.simplify_quadric_decimation(percent=ratio)
        print(f"    decimated to {len(reduced.faces)} faces for preview")
        return reduced
    except Exception as exc:
        print(f"    decimation unavailable ({exc}); plotting full mesh")
        return mesh


def main():
    mesh = load_for_preview(STL_PATH)
    v, f = mesh.vertices, mesh.faces

    surface = go.Mesh3d(
        x=v[:, 0], y=v[:, 1], z=v[:, 2],
        i=f[:, 0], j=f[:, 1], k=f[:, 2],
        color="#4c72b0",
        opacity=1.0,
        flatshading=False,
        lighting=dict(ambient=0.45, diffuse=0.85, specular=0.2, roughness=0.6),
        lightposition=dict(x=100, y=100, z=200),
        hoverinfo="skip",
        name="self-affine fluid domain",
    )

    fig = go.Figure(data=[surface])
    fig.update_layout(
        title=dict(
            text=("Self-affine endoleak fluid domain (j31, ~25% oversizing)<br>"
                  "<sub>S2.1.3 - FEA-generated seal zone; "
                  "drag to rotate, scroll to zoom</sub>"),
            x=0.5,
        ),
        scene=dict(
            xaxis_title="x [mm]",
            yaxis_title="y [mm]",
            zaxis_title="z [mm] (flow axis)",
            aspectmode="data",
        ),
        margin=dict(l=0, r=0, t=60, b=0),
    )

    fig.write_html(OUT_HTML, include_plotlyjs=True, full_html=True)
    print(f"    Wrote: {OUT_HTML}")


if __name__ == "__main__":
    main()
