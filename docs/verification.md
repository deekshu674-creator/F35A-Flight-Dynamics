# Verification and Validation Matrix

| Level | Status | Evidence |
| :--- | :---: | :--- |
| **A. Code Correctness** | **Verified** | **4/4 MATLAB R2026a test suites PASS** (`run_all_tests.m`) + **5/5 Python `pytest` tests PASS** (`tests/test_f35a_dynamics.py`). |
| **B. Numerical Verification** | **Verified** | Analytical vs. finite-difference derivative agreement verified in MATLAB (`max error <= 1.00e-02`); continuous-time ARE LQR synthesis stabilizes open-loop unstable pole. |
| **C. Physical Verification** | **Verified** | Subsonic relaxed static stability ($SM < 0, C_{m\alpha} > 0$) transitioning to supersonic static stability ($SM > 0, C_{m\alpha} < 0$); Polhamus vortex lift exceeds potential lift; EHA-limited 3g pull-up tracks command within actuator bounds ($\pm 25^\circ, \pm 60^\circ/\text{s}$); MIL-STD-1797A Level 1 CAP & $\zeta_{\text{sp}}$. |
| **D. Flight-Test Validation** | **Not Applicable** | Uses strictly public open-literature Category A–C estimates; actual classified/OEM flight-test data is unavailable and excluded. |
