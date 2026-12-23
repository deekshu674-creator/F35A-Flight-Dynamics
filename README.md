# F35A-Flight-Dynamics

**Dual-Engine MATLAB & Python Flight Dynamics, Polhamus Vortex Aerodynamics, 6-DOF State-Space Stability, and LQR/SAS Digital Fly-by-Wire Control**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](pyproject.toml)
[![MATLAB R2022b+](https://img.shields.io/badge/MATLAB-R2022b%2B-0076A8.svg)](matlab/startup.m)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--6354--6872-A6CE39.svg)](https://orcid.org/0009-0009-6354-6872)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25559812.svg)](https://doi.org/10.5281/zenodo.25559812)

An open-literature flight dynamics and control engineering suite comparing the **F-35A Lightning II** and **F-22A Raptor** configurations using strictly public Category A–C geometric, inertial, and propulsion estimates. Includes 14 MATLAB stability/control/trim/uncertainty functions and a Python state-space eigenmode, Polhamus vortex-suction, LQR + integral $n_z$ FBW, yaw-damper SAS, and nonlinear EHA actuator simulation package.

> **Export & Data Provenance Notice:** All parameters are derived solely from public USAF/OEM fact sheets (Cat A), textbook equations (Cat B), and illustrative estimates (Cat C). **Zero classified, proprietary, or ITAR-restricted data is included.**

---

## Representative Computational Results

Generated directly at $h = 6{,}000\text{ m}$, $V = 200\text{ m/s}$ ($M = 0.632$):
- **F-35A Open-Loop Unstable Pitch Pole:** `+0.8155 s⁻¹` (relaxed static stability)
- **Closed-Loop LQR + Integral $n_z$ FBW:** `CAP = 2.497 s⁻²`, `ζ_sp = 0.795` (**MIL-STD-1797A Cat A Level 1**)

![Polhamus Vortex Lift and Transonic NP Migration](results/figures/f35a_polhamus_and_np_migration.png)
![FBW Pole Stabilization and Nonlinear 3g Pull-Up](results/figures/f35a_fbw_poles_and_pullup.png)

---

## Installation & Quick Start

**Python Suite:**
```bash
git clone https://github.com/deekshu674-creator/F35A-Flight-Dynamics.git
cd F35A-Flight-Dynamics
pip install -e ".[dev]"
pytest -v
python examples/run_f35a_f22a_stability_and_fbw.py
```

**MATLAB Suite (tested on MATLAB R2026a):**
```matlab
addpath('matlab/src', 'matlab/tests');
run_all_tests
```

---

## Scientific Verification & Validation

| Level | Status | Summary |
| :--- | :---: | :--- |
| **A. Code Correctness** | Verified | **4/4 MATLAB R2026a suites PASS** + **5/5 Python `pytest` tests PASS**. |
| **B. Numerical Verification** | Verified | Analytical vs. finite-difference derivative checks; continuous ARE stabilization. |
| **C. Physical Verification** | Verified | Subsonic RSS $\to$ supersonic stability shift; Polhamus vortex lift; EHA rate/position limits; Level 1 CAP. |
| **D. Flight-Test Validation** | Not Applicable | Open-literature conceptual study; no classified OEM flight-test telemetry. |

---

## How to Cite This Software

If you use this software in academic research, engineering analysis, publications or derivative computational studies, please acknowledge the original software and cite the appropriate version.

- **APA Citation:**  
  Deekshit, M. S. (2026). *F35A-Flight-Dynamics: Open-Literature Stability Derivatives, Polhamus Vortex Lift, 6-DOF State-Space Eigenmodes, and Digital FBW Control* (Version 1.0.0) [Computer software]. GitHub. https://github.com/deekshu674-creator/F35A-Flight-Dynamics (ORCID: https://orcid.org/0009-0009-6354-6872)

- **BibTeX:**
```bibtex
@software{Deekshit2026_F35A,
  author  = {Deekshit, M Sai},
  title   = {{F35A-Flight-Dynamics}: Open-Literature Stability Derivatives, {Polhamus} Vortex Lift, 6-{DOF} State-Space Eigenmodes, and Digital {FBW} Control},
  year    = {2026},
  version = {1.0.0},
  url     = {https://github.com/deekshu674-creator/F35A-Flight-Dynamics},
  orcid   = {https://orcid.org/0009-0009-6354-6872},
  license = {MIT}
}
```

## Research Applications and External Acknowledgements

No external research applications have been registered yet. See [`CONTRIBUTING.md`](CONTRIBUTING.md).

## References

1. Nelson, R. C. (1998). *Flight Stability and Automatic Control* (2nd ed.). McGraw-Hill.
2. Polhamus, E. C. (1966). *A concept of the vortex lift of sharp-edge delta wings based on a leading-edge-suction analogy.* NASA TN D-3767.
3. U.S. Department of Defense (1990). *MIL-STD-1797A: Flying Qualities of Piloted Aircraft.*
