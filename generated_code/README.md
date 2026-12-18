# Generated simulation code

- `control_test/` contains the shared viscous-control solver and continuation solver.
- `potential_test/` contains the P0-P3 solver copies and radial-sensitivity solver code.
- `python/` contains generated runners, plotters, deck builders, and analysis scripts, grouped by test.
- `legacy_builds/` contains older compiled cylinder variants and Reynolds/scenario executables.

Run outputs remain in `control_test/`, `C_Re100/`, and `potential_test/`. Baseline solver sources and general project scripts remain at the repository root or under `src/`.
