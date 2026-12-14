function ctrl = calculate_control_effectiveness(ac, ref, long, lat)
% CALCULATE_CONTROL_EFFECTIVENESS Evaluates control surface effectiveness,
% trim authority, steady-state roll rate capability, and crosswind trim limits.
%
% Inputs:
%   ac   - Aircraft parameters structure
%   ref  - Flight condition reference structure
%   long - Longitudinal stability derivatives structure
%   lat  - Lateral-directional stability derivatives structure
%
% Outputs:
%   ctrl - Control effectiveness structure containing trim schedules and authorities

    if nargin < 3 || isempty(long)
        long = calculate_longitudinal_derivatives(ac, ref);
    end
    if nargin < 4 || isempty(lat)
        lat = calculate_lateral_directional_derivatives(ac, ref);
    end

    V0 = ref.V_inf;
    b  = ac.f35a.b;

    %% 1. Longitudinal Trim Deflection vs Angle of Attack
    % Trim equilibrium: Cm(alpha, delta_s) = Cm0 + Cm_alpha * alpha + Cm_delta_s * delta_s = 0
    % delta_s_trim(alpha) = - (Cm0 + Cm_alpha * alpha) / Cm_delta_s
    Cm0 = -0.005; % Small residual zero-AoA pitching moment [Cat C]
    alpha_deg = linspace(-4, 20, 50);
    alpha_rad = deg2rad(alpha_deg);
    
    delta_s_trim_rad = - (Cm0 + long.Cm_alpha .* alpha_rad) ./ long.Cm_delta_s;
    delta_s_trim_deg = rad2deg(delta_s_trim_rad);

    %% 2. Steady-State Roll Rate Capability (Nelson, Eq. 5.64)
    % Pure rolling equilibrium: Cl_p * (p*b / (2*V)) + Cl_delta_a * delta_a = 0
    % p_ss = - (Cl_delta_a / Cl_p) * (2*V / b) * delta_a
    delta_a_max_deg = 20.0; % Max differential deflection [deg] [Cat C]
    delta_a_max_rad = deg2rad(delta_a_max_deg);
    p_ss_radps = - (lat.Cl_delta_a / lat.Cl_p) * (2 * V0 / b) * delta_a_max_rad;
    p_ss_degps = rad2deg(p_ss_radps); % Theoretical steady roll rate

    %% 3. Crosswind / Sideslip Rudder Trim Requirement
    % Steady sideslip equilibrium: Cn_beta * beta + Cn_delta_r * delta_r = 0
    % delta_r_trim(beta) = - (Cn_beta / Cn_delta_r) * beta
    beta_deg = linspace(-15, 15, 50);
    beta_rad = deg2rad(beta_deg);
    delta_r_trim_rad = - (lat.Cn_beta / lat.Cn_delta_r) .* beta_rad;
    delta_r_trim_deg = rad2deg(delta_r_trim_rad);

    %% Store Outputs
    ctrl.alpha_deg        = alpha_deg;
    ctrl.delta_s_trim_deg = delta_s_trim_deg;
    ctrl.p_ss_degps       = p_ss_degps;
    ctrl.beta_deg         = beta_deg;
    ctrl.delta_r_trim_deg = delta_r_trim_deg;
    ctrl.Cm_delta_s       = long.Cm_delta_s;
    ctrl.Cl_delta_a       = lat.Cl_delta_a;
    ctrl.Cn_delta_r       = lat.Cn_delta_r;
end
