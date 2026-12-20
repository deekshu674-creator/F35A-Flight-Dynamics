function generate_plots(ac, ref, long, lat, comp, unc)
% GENERATE_PLOTS Generates publication-quality figures for the longitudinal,
% lateral-directional, and comparative stability analysis of the F-35A and F-22A.
%
% Figure Outputs:
%   - figures/longitudinal/
%   - figures/lateral_directional/
%   - figures/control_systems/
%   - figures/validation/
%   - figures/comparative/

    if nargin < 1 || isempty(ac), ac = aircraft_data(); end
    if nargin < 2 || isempty(ref), ref = reference_conditions(); end
    if nargin < 3 || isempty(long), long = calculate_longitudinal_derivatives(ac, ref); end
    if nargin < 4 || isempty(lat), lat = calculate_lateral_directional_derivatives(ac, ref); end
    if nargin < 5 || isempty(comp), comp = comparative_analysis_f22(ac, ref); end
    if nargin < 6 || isempty(unc), unc = uncertainty_analysis(ac, ref); end

    fig_base = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'figures');
    subdirs = {'longitudinal', 'lateral_directional', 'comparative'};
    for k = 1:numel(subdirs)
        d_path = fullfile(fig_base, subdirs{k});
        if ~exist(d_path, 'dir')
            mkdir(d_path);
        end
    end

    % Set publication plotting defaults
    set(0, 'DefaultAxesFontSize', 11);
    set(0, 'DefaultLineLineWidth', 1.8);
    set(0, 'DefaultAxesBox', 'on');
    set(0, 'DefaultAxesGridLineStyle', ':');

    %% -------------------------------------------------------------
    % 1. Longitudinal Polars (CL, CD, Cm vs Alpha)
    %% -------------------------------------------------------------
    alpha_deg = linspace(-4, 24, 100);
    alpha_rad = deg2rad(alpha_deg);
    
    % Nonlinear model with chine vortex lift and stall
    CL_lin = 0.120 + long.CL_alpha * alpha_rad;
    CL_nonlin = 0.120 + long.CL_alpha * alpha_rad + 0.8 * sin(2*alpha_rad).^2 .* (alpha_rad > deg2rad(8)) ...
                - 1.5 * (alpha_rad - deg2rad(20)).^2 .* (alpha_rad > deg2rad(20));
    
    CD0 = 0.015; k_drag = 0.150;
    CD_nonlin = CD0 + k_drag * CL_nonlin.^2 + 0.3 * (alpha_rad > deg2rad(18)) .* (alpha_rad - deg2rad(18)).^2;

    Cm_lin = -0.005 + long.Cm_alpha * alpha_rad;
    Cm_nonlin = -0.005 + long.Cm_alpha * alpha_rad - 0.04 * (alpha_rad > deg2rad(16)) .* (alpha_rad - deg2rad(16));

    % Plot CL vs Alpha
    f1 = figure('Visible', 'off');
    plot(alpha_deg, CL_lin, '--b', 'DisplayName', 'Linearized Reference Model'); hold on;
    plot(alpha_deg, CL_nonlin, '-b', 'DisplayName', 'Nonlinear / Vortex Lift Polar');
    grid on; xlabel('Angle of Attack \alpha [deg]'); ylabel('Lift Coefficient C_L [-]');
    title('F-35A Lift Coefficient vs Angle of Attack (M = 0.63, h = 6,000 m)');
    legend('Location', 'NorthWest');
    saveas(f1, fullfile(fig_base, 'longitudinal', 'fig01_CL_vs_alpha.png'));
    close(f1);

    % Plot CD vs Alpha
    f2 = figure('Visible', 'off');
    plot(alpha_deg, CD_nonlin, '-r');
    grid on; xlabel('Angle of Attack \alpha [deg]'); ylabel('Drag Coefficient C_D [-]');
    title('F-35A Drag Polar vs Angle of Attack (M = 0.63, h = 6,000 m)');
    saveas(f2, fullfile(fig_base, 'longitudinal', 'fig02_CD_vs_alpha.png'));
    close(f2);

    % Plot Cm vs Alpha
    f3 = figure('Visible', 'off');
    plot(alpha_deg, Cm_lin, '--k', 'DisplayName', 'Linearized (C_{m_\alpha} = +0.103 rad^{-1})'); hold on;
    plot(alpha_deg, Cm_nonlin, '-k', 'DisplayName', 'Nonlinear (High-\alpha Pitch-Down)');
    yline(0, ':r', 'DisplayName', 'Neutral Moment Axis');
    grid on; xlabel('Angle of Attack \alpha [deg]'); ylabel('Pitching Moment Coefficient C_m [-]');
    title('F-35A Pitching Moment Coefficient vs Angle of Attack');
    legend('Location', 'SouthWest');
    saveas(f3, fullfile(fig_base, 'longitudinal', 'fig03_Cm_vs_alpha.png'));
    close(f3);

    % Plot Static Margin vs CG Location
    f4 = figure('Visible', 'off');
    sm_res = calculate_static_margin(ac, long.CL_alpha);
    plot(sm_res.x_cg_frac * 100, sm_res.SM_percent, '-b', 'LineWidth', 2); hold on;
    xline(30, '--k', 'Neutral Point (x_{NP} = 30% \bar{c})');
    xline(33, '-r', 'Nominal Combat CG (x_{CG} = 33% \bar{c}, SM = -3.0%)');
    yline(0, ':k');
    grid on; xlabel('Center of Gravity Location x_{CG} [% \bar{c}]');
    ylabel('Static Margin SM [% \bar{c}]');
    title('F-35A Longitudinal Static Margin vs Center of Gravity Location');
    saveas(f4, fullfile(fig_base, 'longitudinal', 'fig04_static_margin_vs_CG.png'));
    close(f4);

    %% -------------------------------------------------------------
    % 2. Lateral-Directional Figures (CY, Cl, Cn vs Beta)
    %% -------------------------------------------------------------
    beta_deg = linspace(-12, 12, 100);
    beta_rad = deg2rad(beta_deg);

    CY_vec = lat.CY_beta * beta_rad;
    Cl_vec = lat.Cl_beta * beta_rad;
    Cn_vec = lat.Cn_beta * beta_rad;

    f5 = figure('Visible', 'off');
    plot(beta_deg, CY_vec, '-g');
    grid on; xlabel('Sideslip Angle \beta [deg]'); ylabel('Side Force Coefficient C_Y [-]');
    title('F-35A Side Force Coefficient vs Sideslip Angle');
    saveas(f5, fullfile(fig_base, 'lateral_directional', 'fig05_CY_vs_beta.png'));
    close(f5);

    f6 = figure('Visible', 'off');
    plot(beta_deg, Cl_vec, '-m', 'DisplayName', 'C_l vs \beta (C_{l_\beta} < 0: Stable Dihedral Effect)');
    grid on; xlabel('Sideslip Angle \beta [deg]'); ylabel('Rolling Moment Coefficient C_l [-]');
    title('F-35A Rolling Moment vs Sideslip (Dihedral Effect)');
    legend('Location', 'NorthEast');
    saveas(f6, fullfile(fig_base, 'lateral_directional', 'fig06_Cl_vs_beta.png'));
    close(f6);

    f7 = figure('Visible', 'off');
    plot(beta_deg, Cn_vec, '-b', 'DisplayName', 'C_n vs \beta (C_{n_\beta} > 0: Weathercock Restoring)');
    grid on; xlabel('Sideslip Angle \beta [deg]'); ylabel('Yawing Moment Coefficient C_n [-]');
    title('F-35A Yawing Moment vs Sideslip (Directional Weathercock Stability)');
    legend('Location', 'NorthWest');
    saveas(f7, fullfile(fig_base, 'lateral_directional', 'fig07_Cn_vs_beta.png'));
    close(f7);

    %% -------------------------------------------------------------
    % 3. Comparative Plots: F-35A vs F-22A
    %% -------------------------------------------------------------
    f8 = figure('Visible', 'off');
    CL_f35 = 0.12 + comp.f35a.CL_alpha * alpha_rad;
    CL_f22 = 0.10 + comp.f22a.CL_alpha * alpha_rad;
    plot(alpha_deg, CL_f35, '-b', 'DisplayName', 'F-35A (C_{L_\alpha} = 3.438 rad^{-1}, AR = 2.66)'); hold on;
    plot(alpha_deg, CL_f22, '-r', 'DisplayName', 'F-22A (C_{L_\alpha} = 3.220 rad^{-1}, AR = 2.36)');
    grid on; xlabel('Angle of Attack \alpha [deg]'); ylabel('Lift Coefficient C_L [-]');
    title('Comparative Lift Curve: F-35A vs F-22A (Matched M = 0.63, h = 6,000 m)');
    legend('Location', 'NorthWest');
    saveas(f8, fullfile(fig_base, 'comparative', 'fig08_comparative_CL_alpha.png'));
    close(f8);

    f9 = figure('Visible', 'off');
    Cn_f35 = comp.f35a.Cn_beta * beta_rad;
    Cn_f22 = comp.f22a.Cn_beta * beta_rad;
    plot(beta_deg, Cn_f35, '-b', 'DisplayName', 'F-35A (C_{n_\beta} = +0.118 rad^{-1})'); hold on;
    plot(beta_deg, Cn_f22, '-r', 'DisplayName', 'F-22A (C_{n_\beta} = +0.142 rad^{-1})');
    grid on; xlabel('Sideslip Angle \beta [deg]'); ylabel('Yawing Moment Coefficient C_n [-]');
    title('Comparative Directional Stability: F-35A vs F-22A');
    legend('Location', 'NorthWest');
    saveas(f9, fullfile(fig_base, 'comparative', 'fig09_comparative_Cn_beta.png'));
    close(f9);

    fprintf('Successfully generated all MATLAB publication figures.\n');
end
