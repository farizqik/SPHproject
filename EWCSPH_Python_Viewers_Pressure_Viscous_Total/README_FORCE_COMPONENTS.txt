EWCSPH Python Viewers — pressure, viscous and total force update
===============================================================

Use Spyder to open ewcsph_single_viewer.py. The comparison viewer and shared
modules are bundled but its comparison UI is otherwise unchanged.

Hydrodynamic Forces tab:
  - No-slip: plots SPH pressure, viscous and total curves from solver-extracted
    PotentialFlowGlobalComparison_hdp_*.csv when present, independently of
    whether an exact potential-flow reference exists.
  - Free-slip: the same three SPH contributions plus available analytical
    reference curves from the CSV.
  - Supports Fx, Fy, |F|, CD, CL and CF. Total force magnitude is based on
    the resultant force vector; it is not the sum of pressure and viscous
    magnitudes.
  - When no global force CSV exists: wall-pressure integration from timestep
    snapshots is shown. For no-slip ONLY an explicitly labelled first-fluid-
    ring viscous shear estimate and its corresponding estimated total are
    also shown. They are NOT numerically identical to your C++ viscous
    traction formulation. In free-slip mode without exported C++ viscous
    force, that component is left unavailable, not invented.

Local Comparison tab:
  - Exact MATLAB CSV local names are mapped (e.g. dFxPressureSPH,
    dFxViscousSPH, dFxSPH, dFyPressureSPH, dFyViscousSPH, dFySPH,
    dFPressureSPH, dFViscousSPH, dFSPH, tauWall, pSPH, CpSPH).
  - These are read for both no-slip and free-slip cases when present.
  - Pressure, viscous and total x/y/magnitude quantities selectable.
  - Surface force contributions are intended for Boundary (0).
  - If a requested C++ local column is missing, only particle-derived
    estimates with clear annotations are shown. Viscous fallback uses
    rho0 * nu * (u_t(first fluid ring)-u_t(wall))/dr; it omits curvature
    and the C++ wall traction model and should only be used qualitatively.
  - Analytical potential-flow reference is overlaid only for free-slip.

To get solver-identical viscous and total forces, export the corresponding
C++ global and local force columns. The force CSV filenames retain the
legacy PotentialFlow... prefix; this does not mean they are restricted to
free-slip simulations.

Tests: Python syntax compilation, and programmatic graph tests with small
synthetic no-slip C++-format result files. Not run with actual Windows/Spyder
user datasets; inspect values against MATLAB for numerical agreement.
