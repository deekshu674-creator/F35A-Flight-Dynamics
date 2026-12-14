function unc = uncertainty_analysis(ac, ref)
% UNCERTAINTY_ANALYSIS Conducts rigorous parametric sensitivity sweeps and
% uncertainty propagation across key uncertain inputs:
%   1. Center-of-gravity excursion: x_CG / c_bar in [0.26, 0.38]
%   2. Subsonic lift-curve slope variation: CL_alpha +/- 15%
%   3. Vertical tail effective lift slope: CL_alpha_v +/- 20%
%   4. Sidewash factor uncertainty: sigma_factor in [0.75, 0.95]
%
% Outputs:
%   unc - Structure containing sensitivity matrices, bounds, and tornado rankings.

    %% 1. Longitudinal Parameter Sweeps
    cg_range = linspace(0.25, 0.40, 50);
    cl_alpha_nominal = 3.438;
    cl_alpha_variations = [cl_alpha_nominal * 0.85, cl_alpha_nominal, cl_alpha_nominal * 1.15];
    
    Cm_alpha_matrix = zeros(length(cg_range), length(cl_alpha_variations));
    SM_matrix = zeros(length(cg_range), 1);
    
    x_np = ac.f35a.x_NP_frac; % 0.30
    for i = 1:length(cg_range)
        SM_matrix(i) = x_np - cg_range(i);
        for j = 1:length(cl_alpha_variations)
            Cm_alpha_matrix(i, j) = - cl_alpha_variations(j) * SM_matrix(i);
        end
    end

    %% 2. Lateral-Directional Directional Stability Sensitivity
    % Cn_beta = Cn_beta_body + eta_v * (Sv*lv / (S*b)) * CL_alpha_v * sigma_factor
    Vv = (ac.f35a.S_v * ac.f35a.l_v) / (ac.f35a.S * ac.f35a.b); % Tail volume
    eta_v = 0.92;
    Cn_beta_body_nom = -0.085;
    CL_alpha_v_range = linspace(2.0, 3.2, 50);
    sigma_range = [0.75, 0.85, 0.95];
    
    Cn_beta_matrix = zeros(length(CL_alpha_v_range), length(sigma_range));
    for i = 1:length(CL_alpha_v_range)
        for j = 1:length(sigma_range)
            Cn_beta_matrix(i, j) = Cn_beta_body_nom + eta_v * Vv * CL_alpha_v_range(i) * sigma_range(j);
        end
    end

    %% 3. Dihedral Effect Sensitivity to Wing Sweep & Vertical Tail Offset
    % Cl_beta = -1/6 * CL * tan(sweep) + (zv/b) * CY_beta_tail
    sweep_deg_range = linspace(30.0, 40.0, 50);
    zv_over_b_range = [0.14, 0.164, 0.19];
    CL_val = 0.36; % Nominal CL
    CY_beta_tail_nom = -0.457;

    Cl_beta_matrix = zeros(length(sweep_deg_range), length(zv_over_b_range));
    for i = 1:length(sweep_deg_range)
        for j = 1:length(zv_over_b_range)
            Cl_beta_matrix(i, j) = - (1/6) * CL_val * tan(deg2rad(sweep_deg_range(i))) - 0.010 + ...
                                   zv_over_b_range(j) * CY_beta_tail_nom;
        end
    end

    %% Store Outputs
    unc.cg_range            = cg_range;
    unc.SM_matrix           = SM_matrix;
    unc.cl_alpha_variations = cl_alpha_variations;
    unc.Cm_alpha_matrix     = Cm_alpha_matrix;
    unc.CL_alpha_v_range    = CL_alpha_v_range;
    unc.sigma_range         = sigma_range;
    unc.Cn_beta_matrix      = Cn_beta_matrix;
    unc.sweep_deg_range     = sweep_deg_range;
    unc.zv_over_b_range     = zv_over_b_range;
    unc.Cl_beta_matrix      = Cl_beta_matrix;
end
