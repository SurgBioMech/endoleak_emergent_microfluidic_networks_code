#!/usr/bin/env python3
"""
================================================================================
SELF-SIMILAR NETWORK — INTERACTIVE GEOMETRY PREVIEW
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization (Supplementary Information § S2.1.2)

PURPOSE:
    Writes a self-contained interactive 3D HTML preview overlaying the smooth
    outer cylinder (rendered semi-transparent) with one representative wrinkled
    inner shell nested inside it. This shows the self-similar network concept —
    a wrinkled shell concentric within the lumen, whose Boolean subtraction in
    ScanIP defines the annular endoleak fluid domain (see README / § S2.1.2).

    The HTML embeds plotly.js, so it opens in any browser with no internet
    connection and no software beyond a web browser.

UNITS:
    The outer cylinder STL is in mm. The wrinkled shell STL is exported by
    self_similar_networks_wrinkled_inner_cylinder.py in METERS, so it is
    scaled by SHELL_TO_MM (= 1000) here to overlay correctly in mm.

DEPENDENCIES:
    pip install trimesh numpy plotly

USAGE:
    python preview_geometry.py

OUTPUT:
    self_similar_network_preview.html  (standalone, double-click to open)
================================================================================
"""

import os
import trimesh
import numpy as np
import plotly.graph_objects as go

HERE = os.path.dirname(os.path.abspath(__file__))

OUTER_STL = os.path.join(HERE, "self_similar_networks_outer_cylinder.stl")   # mm
SHELL_STL = os.path.join(HERE, "WavyShell_wnum13_gapThick_1.00mm.stl")       # m

# The wrinkled shell is exported in meters; convert to mm to match the outer.
SHELL_TO_MM = 1000.0

OUT_HTML = os.path.join(HERE, "self_similar_network_preview.html")


def mesh3d_from_stl(path, scale=1.0, **kwargs):
    """Load an STL and return a plotly Mesh3d trace (vertices scaled by `scale`)."""
    m = trimesh.load(path)
    v = m.vertices * scale
    f = m.faces
    return go.Mesh3d(
        x=v[:, 0], y=v[:, 1], z=v[:, 2],
        i=f[:, 0], j=f[:, 1], k=f[:, 2],
        hoverinfo="skip",
        **kwargs,
    )


def main():
    print("Building self-similar network preview...")

    # Outer lumen: light grey, semi-transparent so the inner shell shows through.
    outer = mesh3d_from_stl(
        OUTER_STL, scale=1.0,
        color="#9aa7b1", opacity=0.18, flatshading=False,
        name="outer cylinder (lumen)",
    )

    # Wrinkled inner shell: opaque red, the structure that carves the endoleak gap.
    shell = mesh3d_from_stl(
        SHELL_STL, scale=SHELL_TO_MM,
        color="#c44e52", opacity=1.0, flatshading=False,
        lighting=dict(ambient=0.45, diffuse=0.85, specular=0.2, roughness=0.6),
        lightposition=dict(x=100, y=100, z=200),
        name="wrinkled inner shell (n=13, t=1.00 mm)",
    )

    fig = go.Figure(data=[outer, shell])
    fig.update_layout(
        title=dict(
            text=("Self-similar network: wrinkled shell within the lumen<br>"
                  "<sub>§ S2.1.2 — outer cylinder shown transparent; "
                  "drag to rotate, scroll to zoom</sub>"),
            x=0.5,
        ),
        scene=dict(
            xaxis_title="x [mm]",
            yaxis_title="y [mm]",
            zaxis_title="z [mm] (flow axis)",
            aspectmode="data",
        ),
        legend=dict(orientation="h", yanchor="bottom", y=0.0, xanchor="center", x=0.5),
        margin=dict(l=0, r=0, t=60, b=0),
    )

    fig.write_html(OUT_HTML, include_plotlyjs=True, full_html=True)
    print(f"    Wrote: {OUT_HTML}")


if __name__ == "__main__":
    main()
