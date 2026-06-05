#!/usr/bin/env python3
"""
================================================================================
SELF-SIMILAR WRINKLE NETWORKS — WRINKLED INNER CYLINDER GENERATOR
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization — self-similar wrinkle network sweep
Output:  Open wrinkled-shell STL files (one per (n, gap-thickness) pair)
         intended for Boolean subtraction against the smooth outer cylinder
         in Simpleware ScanIP to define the fluid domain.

Supplementary Information, Section S2.1.2 (Self-similar networks).

PURPOSE:
    Generates a family of "wrinkled inner shell" 3D STL geometries that, when
    Boolean-subtracted from the smooth outer cylinder, yield annular fluid
    domains with prescribed cumulative gap area. The geometry family is
    indexed by:

        n      -- number of azimuthal wrinkles around the inner shell
        t      -- effective gap thickness (mm), used as the area-target index

    For every (n, t) pair the script:
      1. Reads the smooth outer cylinder STL to obtain its bounding diameter,
         length, and centroid.
      2. Defines a "shrunk" reference radius r_shrunk = (1 - epsilon) * r_lumen.
      3. Computes the cross-sectional gap area target A_gap(t) from a linear
         relationship empirically established from a reference set of
         ScanIP-built wrinkled shells (see GAP-AREA TARGETS below).
      4. Searches for the wrinkle amplitude A (via bisection) such that the
         wrinkled inner cross-section encloses exactly the area required to
         yield A_gap(t) inside the lumen.
      5. Extrudes the resulting 2D wrinkled polygon over the lumen length,
         strips top and bottom caps to leave an OPEN shell (so that ScanIP
         can Boolean-subtract it cleanly), and writes the result as STL.

PHYSICAL MODEL:
    The wrinkled inner profile is modeled in polar coordinates as

        r(theta) = r_shrunk - A + A * sin(n * theta)

    where r_shrunk = (1 - epsilon) * r_lumen sets the wrinkle CREST at
    r_shrunk and the TROUGH at r_shrunk - 2A. The fixed shrink factor
    epsilon = 0.025 ensures that the crest sits slightly inside the lumen
    even at zero amplitude, so that the wrinkled shell never intersects the
    outer wall.

GAP-AREA TARGETS:
    The cumulative annular gap cross-sectional area was parameterized in
    terms of an effective gap thickness t. A reference set of wrinkled
    shells was first generated in Simpleware ScanIP at four nominal
    thicknesses (0.40, 0.60, 0.80, 1.00 mm) for n in {9, 11, 13, 15, 21}.
    The gap cross-sectional area of each reference geometry was measured
    directly from its STL. Across this reference set, A_gap varied linearly
    with t, with

        A_gap(t) = 19.258 * t + 0.947  [mm^2].

    This linear relationship is resampled at 0.05 mm increments over
    t in [0.20, 2.00] mm (37 levels), giving the gap_data table below.
    Each level is generated for every n in WAVE_NUMBERS; the area-matched
    subset actually carried forward to CFD is described in § S2.2.2.

GEOMETRY CONSTRUCTION (per (n, t) pair):
    Let A_orig    = pi * r_lumen^2     (cross-sectional area of outer cylinder)
        A_shrunk  = pi * r_shrunk^2    (area enclosed by shrunk reference)
        A_target  = A_gap(t)           (target annular gap area)

    The wrinkled inner polygon is constructed to enclose

        A_desired = A_shrunk - (A_target - (A_orig - A_shrunk))

    so that subtracting it from the lumen yields exactly A_target in the
    annular gap. The wrinkle amplitude A is found by bisection (60 iters)
    on the polygon's enclosed area.

UNITS:
    The outer cylinder STL is read in mm and converted to m internally, so
    all computation is in SI. The exported wrinkled-shell STLs are therefore
    in METERS; they are reconciled with the lumen on import into ScanIP.

DEPENDENCIES:
    pip install numpy trimesh shapely mapbox-earcut
    (mapbox-earcut supplies the polygon triangulation engine used by
     trimesh.creation.extrude_polygon.)

USAGE:
    python self_similar_networks_wrinkled_inner_cylinder.py

OUTPUT:
    STL files named WavyShell_wnum<n>_gapThick_<t:.2f>mm.stl,
    one per (n, t) pair, written to the same directory as this script.
================================================================================
"""

import os
import math
import numpy as np

import trimesh
from shapely.geometry import Polygon


# ==============================================================================
# INPUT / OUTPUT PATHS
# ==============================================================================
#
# All paths are resolved relative to the directory containing this script so
# that the supplemental geometry generation pipeline is self-contained.

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# Smooth outer cylinder. Provides the bounding diameter, axial length, and
# centroid that anchor the wrinkled inner shell.
LUMEN_STL_PATH = os.path.join(SCRIPT_DIR, "self_similar_networks_outer_cylinder.stl")

# Output directory for the generated WavyShell STLs.
OUTPUT_DIR = SCRIPT_DIR


# ==============================================================================
# GAP-AREA TARGET TABLE
# ==============================================================================
#
# 37 (thickness, A_gap) pairs spanning t in [0.20, 2.00] mm at 0.05 mm steps.
# Generated by evaluating the empirical linear relationship
#       A_gap(t) = 19.258 * t + 0.947  [mm^2]
# established from ScanIP-measured gap areas at t in {0.40, 0.60, 0.80, 1.00} mm
# for n in {9, 11, 13, 15, 21}. See module docstring for full provenance.

gap_data = [
    {"thickness": 0.20, "gap_area":  4.798397589},
    {"thickness": 0.25, "gap_area":  5.761294083},
    {"thickness": 0.30, "gap_area":  6.724190578},
    {"thickness": 0.35, "gap_area":  7.687087072},
    {"thickness": 0.40, "gap_area":  8.649983567},
    {"thickness": 0.45, "gap_area":  9.612880062},
    {"thickness": 0.50, "gap_area": 10.57577656},
    {"thickness": 0.55, "gap_area": 11.53867305},
    {"thickness": 0.60, "gap_area": 12.50156955},
    {"thickness": 0.65, "gap_area": 13.46446604},
    {"thickness": 0.70, "gap_area": 14.42736253},
    {"thickness": 0.75, "gap_area": 15.39025903},
    {"thickness": 0.80, "gap_area": 16.35315552},
    {"thickness": 0.85, "gap_area": 17.31605202},
    {"thickness": 0.90, "gap_area": 18.27894851},
    {"thickness": 0.95, "gap_area": 19.24184501},
    {"thickness": 1.00, "gap_area": 20.20474150},
    {"thickness": 1.05, "gap_area": 21.16763800},
    {"thickness": 1.10, "gap_area": 22.13053449},
    {"thickness": 1.15, "gap_area": 23.09343099},
    {"thickness": 1.20, "gap_area": 24.05632748},
    {"thickness": 1.25, "gap_area": 25.01922397},
    {"thickness": 1.30, "gap_area": 25.98212047},
    {"thickness": 1.35, "gap_area": 26.94501696},
    {"thickness": 1.40, "gap_area": 27.90791346},
    {"thickness": 1.45, "gap_area": 28.87080995},
    {"thickness": 1.50, "gap_area": 29.83370645},
    {"thickness": 1.55, "gap_area": 30.79660294},
    {"thickness": 1.60, "gap_area": 31.75949944},
    {"thickness": 1.65, "gap_area": 32.72239593},
    {"thickness": 1.70, "gap_area": 33.68529243},
    {"thickness": 1.75, "gap_area": 34.64818892},
    {"thickness": 1.80, "gap_area": 35.61108541},
    {"thickness": 1.85, "gap_area": 36.57398191},
    {"thickness": 1.90, "gap_area": 37.53687840},
    {"thickness": 1.95, "gap_area": 38.49977490},
    {"thickness": 2.00, "gap_area": 39.46267139},
]


# ==============================================================================
# GEOMETRY PARAMETERS
# ==============================================================================

# Wrinkle counts (n) included in the self-similar network sweep.
WAVE_NUMBERS = [9, 11, 13, 15]

# Fractional radial shrink applied to the lumen radius to define r_shrunk.
# r_shrunk sets the wrinkle CREST radius; epsilon prevents the crest from
# touching the outer wall even at zero amplitude.
SHRINK_FACTOR = 0.025

# Bisection settings for amplitude search.
SEARCH_ITERATIONS = 60      # bisection steps; 60 is well past machine precision
THETA_RESOLUTION  = 720     # samples per polygon edge loop

# Amplitude bracket as a fraction of r_shrunk. The maximum (0.5) corresponds
# to the trough touching the cylinder axis; the minimum is essentially zero.
AMP_MIN_FRAC = 1.0e-4
AMP_MAX_FRAC = 0.5


# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

def build_wavy_polygon(shrunk_radius, amplitude, wave_number,
                       center=(0.0, 0.0), resolution=360):
    """
    Construct a closed 2D Shapely polygon for the wrinkled inner profile.

    The profile in polar coordinates is

        r(theta) = shrunk_radius - amplitude + amplitude * sin(wave_number * theta)

    so that the CREST sits at r = shrunk_radius and the TROUGH at
    r = shrunk_radius - 2 * amplitude. Negative radii (which would only
    occur for unphysically large amplitudes) are clamped to zero.

    Parameters
    ----------
    shrunk_radius : float
        Crest radius of the wrinkled profile [m].
    amplitude : float
        Wrinkle amplitude (half peak-to-peak) [m].
    wave_number : int
        Number of full sine cycles around the circumference (n).
    center : (float, float)
        Centroid (cx, cy) of the polygon [m].
    resolution : int
        Number of angular samples; total points = resolution + 1.

    Returns
    -------
    shapely.geometry.Polygon
        Closed wavy polygon.
    """
    cx, cy = center
    pts = []
    for i in range(resolution + 1):
        theta = 2.0 * math.pi * (i / resolution)
        rad = shrunk_radius - amplitude + amplitude * math.sin(wave_number * theta)
        rad = max(rad, 0.0)
        x = cx + rad * math.cos(theta)
        y = cy + rad * math.sin(theta)
        pts.append((x, y))
    return Polygon(pts)


def remove_caps_open(mesh_in, z_min=0.0, z_max=1.0, atol=1e-9):
    """
    Strip the planar top and bottom caps from an extruded mesh.

    trimesh.creation.extrude_polygon returns a watertight prism; for the
    Boolean operation in ScanIP we want an OPEN shell (sidewalls only) so
    that subtracting it from the lumen does not also subtract its end caps.
    All triangles whose three vertex z-values are flush with z_min or z_max
    are removed, leaving the lateral wrinkled surface.

    Parameters
    ----------
    mesh_in : trimesh.Trimesh
        Closed mesh from extrude_polygon.
    z_min, z_max : float
        Plane heights at which to strip caps.
    atol : float
        Tolerance when matching vertex z-values.
    """
    faces_keep = []
    for f_id, face in enumerate(mesh_in.faces):
        zvals = mesh_in.vertices[face][:, 2]
        if np.allclose(zvals, z_min, atol=atol) or np.allclose(zvals, z_max, atol=atol):
            continue
        faces_keep.append(f_id)
    submesh = mesh_in.submesh([faces_keep], append=True, repair=False)
    submesh.remove_unreferenced_vertices()
    return submesh


# ==============================================================================
# MAIN
# ==============================================================================

def main():

    # Ensure output directory exists.
    if not os.path.exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)

    # --------------------------------------------------------------------------
    # 1) Load the smooth outer cylinder and extract its bounding geometry.
    # --------------------------------------------------------------------------
    # The reference STL is stored in mm; convert to m for downstream geometry
    # so all lengths are SI through the rest of the script.
    lumen_mesh = trimesh.load(LUMEN_STL_PATH)
    lumen_mesh.apply_scale(1.0 / 1000.0)

    x_min, y_min, z_min = lumen_mesh.bounds[0]
    x_max, y_max, z_max = lumen_mesh.bounds[1]
    x_range = x_max - x_min
    y_range = y_max - y_min
    z_range = z_max - z_min

    # Centroid in the (x, y) plane; used to center the wrinkled polygon.
    cx = 0.5 * (x_min + x_max)
    cy = 0.5 * (y_min + y_max)

    # Reference diameter / radius / area of the smooth outer cylinder.
    original_diameter_m = max(x_range, y_range)
    original_radius_m   = 0.5 * original_diameter_m
    original_area_mm2   = math.pi * (original_radius_m ** 2) * 1e6

    # Shrunk reference (sets the wrinkle crest radius; see SHRINK_FACTOR comment).
    shrunk_diameter_m = original_diameter_m * (1.0 - SHRINK_FACTOR)
    shrunk_radius_m   = 0.5 * shrunk_diameter_m
    shrunk_area_mm2   = math.pi * (shrunk_radius_m ** 2) * 1e6

    # --------------------------------------------------------------------------
    # 2) Sweep over all (gap_thickness, n) pairs.
    # --------------------------------------------------------------------------
    for row in gap_data:
        thick_mm = row["thickness"]
        target_gap_area_mm2 = row["gap_area"]

        # The shrink alone already opens up an annular gap of area
        # (A_orig - A_shrunk). The remaining gap area must come from the
        # wrinkled inner profile being smaller than the shrunk reference.
        created_gap_mm2   = original_area_mm2 - shrunk_area_mm2
        remaining_gap_mm2 = target_gap_area_mm2 - created_gap_mm2

        # Required enclosed area of the wrinkled inner polygon.
        desired_area_mm2 = shrunk_area_mm2 - remaining_gap_mm2
        desired_area_m2  = desired_area_mm2 * 1e-6

        for n in WAVE_NUMBERS:

            # ------------------------------------------------------------------
            # Bisection search for the wrinkle amplitude A that yields the
            # desired enclosed polygon area. The polygon area is monotonic in
            # A (larger amplitude => more area carved away from the shrunk
            # disk), so simple bisection on [A_min, A_max] converges cleanly.
            # ------------------------------------------------------------------
            A_min = AMP_MIN_FRAC * shrunk_radius_m
            A_max = AMP_MAX_FRAC * shrunk_radius_m

            best_amp  = A_min
            best_diff = float("inf")

            left_amp, right_amp = A_min, A_max
            for _ in range(SEARCH_ITERATIONS):
                mid_amp = 0.5 * (left_amp + right_amp)
                test_poly = build_wavy_polygon(
                    shrunk_radius_m, mid_amp, n,
                    center=(cx, cy), resolution=THETA_RESOLUTION,
                )
                test_area_m2 = test_poly.area

                # Track best amplitude seen so far (defensive: the bracketed
                # midpoint is not guaranteed to be the closest point).
                diff = abs(test_area_m2 - desired_area_m2)
                if diff < best_diff:
                    best_amp  = mid_amp
                    best_diff = diff

                # Larger amplitude reduces the polygon area, so move the bracket
                # accordingly to drive test_area_m2 toward desired_area_m2.
                if test_area_m2 < desired_area_m2:
                    right_amp = mid_amp
                else:
                    left_amp = mid_amp

            # ------------------------------------------------------------------
            # Build the final 2D polygon at the converged amplitude, extrude it
            # along the lumen length, strip the end caps, and translate so the
            # shell shares the lumen's axial extent.
            # ------------------------------------------------------------------
            final_poly_2d   = build_wavy_polygon(
                shrunk_radius_m, best_amp, n,
                center=(cx, cy), resolution=THETA_RESOLUTION,
            )
            extruded_closed = trimesh.creation.extrude_polygon(final_poly_2d, height=z_range)
            extruded_open   = remove_caps_open(extruded_closed, 0.0, z_range)
            extruded_open.apply_translation([0, 0, z_min])

            # ------------------------------------------------------------------
            # Export. Filenames follow the WavyShell_wnum<n>_gapThick_<t>mm
            # convention used throughout the analysis pipeline (the "wnum" tag
            # denotes the wrinkle count n and is retained for compatibility).
            # ------------------------------------------------------------------
            stl_name     = f"WavyShell_wnum{n}_gapThick_{thick_mm:.2f}mm.stl"
            out_stl_path = os.path.join(OUTPUT_DIR, stl_name)
            extruded_open.export(out_stl_path)

            print(f"Exported => {out_stl_path}")
            print(f"  n = {n}, t = {thick_mm:.2f} mm, "
                  f"amplitude = {best_amp*1e3:.5f} mm")
            print(f"  final wrinkled cross-section area = "
                  f"{final_poly_2d.area * 1e6:.3f} mm^2\n")


if __name__ == "__main__":
    main()
