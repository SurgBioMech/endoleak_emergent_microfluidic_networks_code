#!/usr/bin/env python3
"""
================================================================================
SINGLE-WRINKLE CHANNEL GEOMETRY GENERATOR
================================================================================

Author:  Sanjeev Dhara / Pocivavsek Lab (University of Chicago)
Project: Endoleak flow characterization — wrinkle wavelength/amplitude sweep
Output:  STEP files for import into XFlow (Dassault Systemes LBM solver)

Supplementary Information, Section S2.1.1 (Simple Wrinkles).

PURPOSE:
    Generates 3D single-wrinkle channel geometries for CFD simulation of
    flow through the annular gap between a wrinkled endograft surface and
    the smooth aortic wall.

    Each geometry represents ONE wavelength of the wrinkled graft surface,
    modeled as an angular wedge (sector) of the full annular domain. The
    inner boundary follows a sinusoidal radial perturbation; the outer
    boundary is a smooth circular arc at constant radius r_max (the aorta).

PHYSICAL MODEL:
    The endograft fabric, when compressed axially inside the aorta, develops
    circumferential wrinkles. In cross-section, the wrinkled graft surface
    can be described in polar coordinates as (Eq. S17):

        r(theta) = r_center + h0 * cos(n * theta)

    where:
        r_center = r_max - h0     mean radius of the wrinkled surface
        h0                        wrinkle half-amplitude (crest-to-mean)
        n                         number of wrinkles around the circumference
        r_max                     outer wall (aorta) radius

    The wrinkle wavelength is:

        lambda = 2 * pi * r_max / n

    The key dimensionless group is lambda/h0, which characterizes wrinkle
    sharpness: low lambda/h0 means tight, deep wrinkles; high lambda/h0
    means gentle, shallow undulations.

GEOMETRY CONSTRUCTION:
    For each parameter set, the script:

    1. Computes the inner wall profile r(theta) over one wavelength,
       i.e. theta in [0, 2*pi/n].

    2. Creates a closed 2D cross-section (wedge) bounded by:
       - Inner edge: B-spline through the sinusoidal profile points
       - Outer edge: circular arc at r = r_max
       (Both edges share endpoints at theta=0 and theta=2*pi/n.)

    3. Extrudes the 2D cross-section 30 mm in the axial (z) direction
       to produce the 3D channel volume.

    4. The curve loop orientation is set so that surface normals point
       inward (into the fluid domain), which is required for correct
       boundary condition assignment in XFlow's immersed boundary method.

    5. Exports the result as a STEP file for import into XFlow.

PARAMETER SWEEP:
    12 geometries spanning lambda/h0 from ~2 to ~31:

    lambda/h0     n     h0 [mm]   r_max [mm]   lambda [mm]
    ---------------------------------------------------------
      1.96       16      2.0        10           3.93
      2.62       16      1.5        10           3.93
      3.49       18      1.0        10           3.49
      4.49       14      1.0        10           4.49
      5.71       22      0.5        10           2.86
      6.98       18      0.5        10           3.49
      8.98       14      0.5        10           4.49
      10.47      12      0.5        10           5.24
      12.57      10      0.5        10           6.28
      15.71       8      0.5        10           7.85
      20.94      12      0.5        20          10.47
      31.42       8      0.5        20          15.71

    n and h0 are co-varied to achieve the target lambda/h0 ratio while
    maintaining physically reasonable wrinkle geometries. The two largest
    lambda/h0 cases use r_max = 20 mm to accommodate longer wavelengths.

DEPENDENCIES:
    pip install gmsh numpy

USAGE:
    python single_wrinkle_channel_generation.py

OUTPUT:
    STEP files saved to the same directory as this script:
        lambda_h0_1.96.step
        lambda_h0_2.62.step
        ... (one per parameter set)
================================================================================
"""

import gmsh
import numpy as np
import os


# ==============================================================================
# GEOMETRIC PARAMETERS
# ==============================================================================

# Each tuple: (lambda/h0, n, h0 [mm], r_max [mm])
#
# lambda/h0  -- dimensionless wrinkle sharpness ratio
# n          -- number of wrinkles around the full circumference
# h0         -- wrinkle half-amplitude (crest-to-mean distance) [mm]
# r_max      -- outer wall (aorta) radius [mm]
#
# The wavelength lambda = 2*pi*r_max / n follows from n and r_max.

PARAMETER_SETS = [
    (1.963495408,  16, 2.0, 10),
    (2.617993878,  16, 1.5, 10),
    (3.490658504,  18, 1.0, 10),
    (4.487989505,  14, 1.0, 10),
    (5.711986643,  22, 0.5, 10),
    (6.981317008,  18, 0.5, 10),
    (8.975979010,  14, 0.5, 10),
    (10.47197551,  12, 0.5, 10),
    (12.56637061,  10, 0.5, 10),
    (15.70796327,   8, 0.5, 10),
    (20.94395102,  12, 0.5, 20),
    (31.41592654,   8, 0.5, 20),
]

EXTRUSION_HEIGHT = 30       # [mm] axial length of the 3D channel
POINTS_PER_WAVE = 100       # number of discretization points along one wavelength

# Output directory: same folder as this script
OUTPUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ==============================================================================
# GEOMETRY GENERATION
# ==============================================================================

def generate_single_wrinkle_channel(ratio, n, h0, r_max, output_dir):
    """
    Build and export one single-wrinkle wedge channel geometry.

    Parameters
    ----------
    ratio : float
        Target lambda/h0 ratio (used for naming only).
    n : int
        Number of circumferential wrinkles.
    h0 : float
        Wrinkle half-amplitude [mm].
    r_max : float
        Outer wall radius (smooth aorta) [mm].
    output_dir : str
        Directory for the output STEP file.

    Returns
    -------
    step_path : str
        Path to the exported STEP file.
    """
    model_name = f"lambda_h0_{ratio:.2f}"
    print(f"\n--- Building {model_name} ---")
    print(f"    n={n}, h0={h0} mm, r_max={r_max} mm, "
          f"lambda={2*np.pi*r_max/n:.3f} mm")

    gmsh.clear()
    gmsh.model.add(model_name)

    # --------------------------------------------------------------------------
    # Inner wall profile: r(theta) = r_center + h0 * cos(n * theta)
    #
    # r_center is set so that the crest (maximum radius) touches r_max:
    #   r_crest = r_center + h0 = r_max  =>  r_center = r_max - h0
    #
    # The trough (minimum radius) is at:
    #   r_trough = r_center - h0 = r_max - 2*h0
    # --------------------------------------------------------------------------
    r_center = r_max - h0

    # Sample one full wavelength: theta from 0 to 2*pi/n
    theta_wave = np.linspace(0, 2 * np.pi / n, POINTS_PER_WAVE + 1)
    r_wave = r_center + h0 * np.cos(n * theta_wave)
    x_wave = r_wave * np.cos(theta_wave)
    y_wave = r_wave * np.sin(theta_wave)

    # --------------------------------------------------------------------------
    # Create gmsh points for the inner wall B-spline
    # --------------------------------------------------------------------------
    wave_pts = [
        gmsh.model.occ.addPoint(x, y, 0)
        for x, y in zip(x_wave, y_wave)
    ]
    center_pt = gmsh.model.occ.addPoint(0, 0, 0)
    gmsh.model.occ.synchronize()

    # --------------------------------------------------------------------------
    # Build the 2D cross-section (wedge)
    #
    # Inner edge: B-spline through the sinusoidal profile
    # Outer edge: circular arc at r = r_max connecting the same endpoints
    #
    # The circular arc goes from wave_pts[0] (theta=0) to wave_pts[-1]
    # (theta=2*pi/n), centered at the origin.
    # --------------------------------------------------------------------------
    inner_spline = gmsh.model.occ.addBSpline(wave_pts)
    outer_arc = gmsh.model.occ.addCircleArc(wave_pts[0], center_pt, wave_pts[-1])
    gmsh.model.occ.synchronize()

    # --------------------------------------------------------------------------
    # Close the loop and create a planar surface
    #
    # Loop orientation [inner_spline, -outer_arc] flips the surface normal
    # so it points into the +Z half-space. After extrusion, all surface
    # normals (base, sidewalls, top) point inward — into the fluid volume.
    # This is required for XFlow's immersed boundary to correctly identify
    # the fluid interior.
    # --------------------------------------------------------------------------
    loop = gmsh.model.occ.addCurveLoop([inner_spline, -outer_arc])
    surface = gmsh.model.occ.addPlaneSurface([loop])
    gmsh.model.occ.synchronize()

    # --------------------------------------------------------------------------
    # Extrude the 2D cross-section in +Z to create the 3D channel
    # --------------------------------------------------------------------------
    gmsh.model.occ.extrude([(2, surface)], 0, 0, EXTRUSION_HEIGHT)
    gmsh.model.occ.synchronize()

    # Report surface count for verification
    surfaces = gmsh.model.getEntities(dim=2)
    print(f"    {len(surfaces)} boundary faces generated")

    # --------------------------------------------------------------------------
    # Export as STEP
    # --------------------------------------------------------------------------
    step_path = os.path.join(output_dir, f"{model_name}.step")
    gmsh.write(step_path)
    print(f"    Exported: {step_path}")

    return step_path


# ==============================================================================
# MAIN
# ==============================================================================

if __name__ == "__main__":

    print("=" * 70)
    print("  SINGLE-WRINKLE CHANNEL GEOMETRY GENERATOR")
    print("  Generating STEP files for XFlow CFD")
    print("=" * 70)

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 1)

    for ratio, n, h0, r_max in PARAMETER_SETS:
        generate_single_wrinkle_channel(ratio, n, h0, r_max, OUTPUT_DIR)

    gmsh.finalize()

    # --------------------------------------------------------------------------
    # Summary
    # --------------------------------------------------------------------------
    print(f"\n{'='*70}")
    print(f"  COMPLETE: {len(PARAMETER_SETS)} geometries generated")
    print(f"  Output directory: {OUTPUT_DIR}")
    print(f"{'='*70}")
    print(f"\n  {'lambda/h0':>10s}  {'n':>5s}  {'h0 [mm]':>7s}  "
          f"{'r_max [mm]':>10s}  {'lambda [mm]':>11s}")
    print(f"  {'-'*50}")
    for ratio, n, h0, r_max in PARAMETER_SETS:
        lam = 2 * np.pi * r_max / n
        print(f"  {ratio:10.2f}  {n:5d}  {h0:7.2f}  {r_max:10d}  {lam:11.3f}")
