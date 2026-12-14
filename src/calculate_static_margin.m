function sm_res = calculate_static_margin(ac, CL_alpha, x_cg_vec, x_np_val)
% CALCULATE_STATIC_MARGIN Evaluates aircraft neutral point, static margin (SM),
% pitching-moment curve slope, and center-of-gravity sensitivity sweeps.
%
% Governing Equations:
%   SM = (x_NP - x_CG) / c_bar
%   C_m_alpha = - C_L_alpha * SM = - C_L_alpha * (x_NP - x_CG) / c_bar
%
% Stability Criteria:
%   - Statically Stable (Stick-Fixed):   SM > 0  =>  C_m_alpha < 0 (Restoring moment)
%   - Neutrally Stable:                  SM = 0  =>  C_m_alpha = 0 (Neutral equilibrium)
%   - Statically Unstable (RSS Fighter): SM < 0  =>  C_m_alpha > 0 (Divergent, FBW stabilized)
%
% Inputs:
%   ac         - Aircraft parameters structure from aircraft_data()
%   CL_alpha   - Lift curve slope [rad^-1] (default: 3.438)
%   x_cg_vec   - Vector of CG positions normalized by c_bar (default: 0.20 to 0.45)
%   x_np_val   - Subsonic neutral point normalized by c_bar (default: 0.30)
%
% Outputs:
%   sm_res - Structure containing:
%       .x_cg_frac   - Evaluated CG positions [x_CG / c_bar]
%       .x_np_frac   - Neutral point position [x_NP / c_bar]
%       .SM          - Static margin array [-]
%       .SM_percent  - Static margin in percent of chord [%]
%       .Cm_alpha    - Resulting pitching moment slope array [rad^-1]
%       .nominal_SM  - Baseline operational static margin [-0.030]
%       .nominal_Cm_a- Baseline pitching moment slope [+0.1031 rad^-1]

    if nargin < 2 || isempty(CL_alpha)
        CL_alpha = 3.438; % Nominal subsonic lift curve slope
    end
    if nargin < 3 || isempty(x_cg_vec)
        x_cg_vec = linspace(0.20, 0.45, 100);
    end
    if nargin < 4 || isempty(x_np_val)
        x_np_val = ac.f35a.x_NP_frac; % 0.30
    end

    % Static margin evaluation across CG vector
    SM = x_np_val - x_cg_vec;
    SM_percent = SM * 100.0;
    Cm_alpha = - CL_alpha .* SM;

    % Nominal condition
    nominal_CG = ac.f35a.x_CG_frac; % 0.33
    nominal_SM = x_np_val - nominal_CG; % -0.030 (-3.0%)
    nominal_Cm_a = - CL_alpha * nominal_SM; % +0.1031 rad^-1

    % Return results
    sm_res.x_cg_frac    = x_cg_vec;
    sm_res.x_np_frac    = x_np_val;
    sm_res.SM           = SM;
    sm_res.SM_percent   = SM_percent;
    sm_res.Cm_alpha     = Cm_alpha;
    sm_res.nominal_CG   = nominal_CG;
    sm_res.nominal_SM   = nominal_SM;
    sm_res.nominal_Cm_a = nominal_Cm_a;
end
