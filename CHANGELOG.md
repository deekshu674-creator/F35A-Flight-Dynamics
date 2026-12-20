# Changelog

## [1.0.0] - 2026-12-14

### Added
- Dual-engine MATLAB (`matlab/src/`, `matlab/tests/`) and Python (`src/f35a_dynamics/`, `tests/`) architecture.
- Fixed missing `Iyy` inertia unpacking bug in `matlab/src/calculate_lateral_directional_derivatives.m` (all **4/4 MATLAB R2026a test suites pass**).
- Polhamus leading-edge/chine vortex-suction polar, transonic neutral-point migration, linearized 6-DOF eigenmode analysis, LQR + integral $n_z$ FBW & yaw-damper SAS synthesis, and nonlinear EHA rate/position-limited 3g pull-up simulation.
- Complete citation & Zenodo archival metadata (`CITATION.cff`, `.zenodo.json`, `AUTHORS.md`).
