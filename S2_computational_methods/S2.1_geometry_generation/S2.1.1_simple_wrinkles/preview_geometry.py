#!/usr/bin/env python3
"""
================================================================================
SINGLE-WRINKLE CHANNEL — INTERACTIVE GEOMETRY PREVIEW
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization (Supplementary Information § S2.1.1)

PURPOSE:
    Surface-meshes a single-wrinkle channel STEP file and writes a
    self-contained interactive 3D HTML preview. The HTML embeds plotly.js,
    so it opens in any browser with no internet connection and no software
    beyond a web browser — a quick way to confirm the generated geometry is
    correct without running gmsh or a CAD package.

DEPENDENCIES:
    pip install gmsh numpy plotly

USAGE:
    # Preview the representative geometry shipped in this folder:
    python preview_geometry.py

    # Or preview a specific STEP file:
    python preview_geometry.py path/to/geometry.step

OUTPUT:
    <stepname>_preview.html  (standalone, double-click to open)
================================================================================
"""

import os
import sys
import gmsh
import numpy as np
import plotly.graph_objects as go

# Default STEP file (the representative output shipped in this folder)
DEFAULT_STEP = "lambda_h0_10.47.step"

# Surface mesh resolution [mm]. Fine enough to resolve the wrinkle B-spline
# while keeping the HTML small. Lower = finer mesh, larger file.
MESH_SIZE = 0.6


def surface_triangulation(step_path, mesh_size=MESH_SIZE):
    """
    Load a STEP file, generate a surface (2D) mesh, and return the
    triangulated boundary as vertex coordinates and triangle indices.

    Returns
    -------
    x, y, z : np.ndarray
        Vertex coordinates (one entry per mesh node).
    i, j, k : np.ndarray
        Triangle connectivity (indices into x/y/z), one entry per triangle.
    """
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size * 0.25)

    gmsh.open(step_path)
    gmsh.model.mesh.generate(2)   # surface mesh only

    # Node coordinates: gmsh returns a flat [x0,y0,z0,x1,y1,z1,...] array
    node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
    node_coords = node_coords.reshape(-1, 3)

    # Map (possibly non-contiguous) gmsh node tags -> 0-based row indices
    tag_to_index = {int(tag): idx for idx, tag in enumerate(node_tags)}

    # Element type 2 = 3-node triangle
    tri_node_tags = gmsh.model.mesh.getElementsByType(2)[1]
    tri = np.array([tag_to_index[int(t)] for t in tri_node_tags]).reshape(-1, 3)

    gmsh.finalize()

    x, y, z = node_coords[:, 0], node_coords[:, 1], node_coords[:, 2]
    i, j, k = tri[:, 0], tri[:, 1], tri[:, 2]
    return x, y, z, i, j, k


def build_html(step_path, mesh_size=MESH_SIZE):
    """Mesh the STEP file and write a standalone interactive HTML preview."""
    name = os.path.splitext(os.path.basename(step_path))[0]
    print(f"Meshing {os.path.basename(step_path)} (mesh size {mesh_size} mm)...")

    x, y, z, i, j, k = surface_triangulation(step_path, mesh_size)
    print(f"    {len(x)} vertices, {len(i)} triangles")

    mesh = go.Mesh3d(
        x=x, y=y, z=z, i=i, j=j, k=k,
        color="#c44e52",          # muted red, akin to graft fabric
        opacity=1.0,
        flatshading=False,
        lighting=dict(ambient=0.45, diffuse=0.8, specular=0.25, roughness=0.6),
        lightposition=dict(x=100, y=100, z=120),
        name=name,
        hoverinfo="skip",
    )

    fig = go.Figure(data=[mesh])
    fig.update_layout(
        title=dict(
            text=(f"Single-wrinkle channel: {name}<br>"
                  "<sub>§ S2.1.1 — drag to rotate, scroll to zoom</sub>"),
            x=0.5,
        ),
        scene=dict(
            xaxis_title="x [mm]",
            yaxis_title="y [mm]",
            zaxis_title="z [mm] (flow axis)",
            aspectmode="data",      # true 1:1:1 scaling — no distortion
        ),
        margin=dict(l=0, r=0, t=60, b=0),
    )

    out_path = os.path.join(os.path.dirname(os.path.abspath(step_path)),
                            f"{name}_preview.html")
    # include_plotlyjs=True embeds the full plotly.js library so the HTML is
    # fully self-contained and works offline.
    fig.write_html(out_path, include_plotlyjs=True, full_html=True)
    print(f"    Wrote: {out_path}")
    return out_path


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    step = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, DEFAULT_STEP)

    if not os.path.isfile(step):
        sys.exit(f"STEP file not found: {step}")

    build_html(step)
