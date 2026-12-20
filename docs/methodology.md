# Mathematical Methodology — Flight Dynamics & Digital FBW Control

## 1. Polhamus Leading-Edge / Chine Vortex-Suction Lift

$$C_L(\alpha) = C_{L0} + K_p \sin\alpha \cos^2\alpha + K_v f_{\text{burst}}(\alpha)\sin^2\alpha \cos\alpha$$

where $K_p$ matches the compressible DATCOM/Helmbold–Diederich lift-curve slope and $f_{\text{burst}}(\alpha)$ models smooth vortex-core breakdown above $\alpha_{\text{burst}}$.

## 2. Linearized 6-DOF State-Space Equations

Longitudinal state $x_{\text{lon}} = [\Delta u, \Delta \alpha, q, \Delta \theta]^T$ and lateral-directional state $x_{\text{lat}} = [\beta, p, r, \phi]^T$ satisfy the implicit descriptor equations $E_{\text{lon}}\dot{x}_{\text{lon}} = A_{0,\text{lon}}x_{\text{lon}} + B_{0,\text{lon}}\delta_s$ and $E_{\text{lat}}\dot{x}_{\text{lat}} = A_{0,\text{lat}}x_{\text{lat}} + B_{0,\text{lat}}[\delta_a, \delta_r]^T$, solved cleanly via LU factorization.

## 3. LQR + Integral $n_z$ FBW & MIL-STD-1797A CAP

Augmenting the short-period plant with integral load-factor error $\dot{\xi} = \Delta n_z - \Delta n_{z,\text{cmd}}$ and solving the continuous algebraic Riccati equation yields stabilizing feedback gains $K = [K_\alpha, K_q, K_I]$ evaluated via Control Anticipation Parameter:

$$\text{CAP} = \frac{\omega_{n,\text{sp}}^2}{n_\alpha}, \qquad n_\alpha = \frac{\bar{q} S C_{L\alpha}}{W}$$
