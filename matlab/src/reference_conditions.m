function ref = reference_conditions(alt_m, V_inf_mps)
% REFERENCE_CONDITIONS Computes atmospheric properties and reference flight
% condition states based on the 1976 US Standard Atmosphere model.
%
% Inputs:
%   alt_m       - Geometric altitude [m] (default: 6000 m ~ 19,685 ft)
%   V_inf_mps   - True airspeed [m/s] (default: 200 m/s ~ 388.8 kts, M ~ 0.632)
%
% Outputs:
%   ref - Struct containing atmospheric and aerodynamic reference states:
%       .alt_m      - Altitude [m]
%       .rho        - Air density [kg/m^3]
%       .T_K        - Static temperature [K]
%       .p_Pa       - Static pressure [Pa]
%       .a_mps      - Speed of sound [m/s]
%       .V_inf      - True airspeed [m/s]
%       .M_inf      - Flight Mach number [-]
%       .q_bar      - Dynamic pressure [N/m^2]
%       .mu         - Dynamic viscosity [kg/(m*s)]
%       .Re_per_m   - Unit Reynolds number [m^-1]

    if nargin < 1 || isempty(alt_m)
        alt_m = 6000.0; % Nominal mid-altitude evaluation condition
    end
    if nargin < 2 || isempty(V_inf_mps)
        V_inf_mps = 200.0; % Nominal subsonic evaluation speed
    end

    % Standard Sea-Level Constants (1976 US Standard Atmosphere)
    T0 = 288.15;        % Sea-level temperature [K]
    p0 = 101325.0;      % Sea-level static pressure [Pa]
    rho0 = 1.225;       % Sea-level density [kg/m^3]
    g0 = 9.80665;       % Gravity [m/s^2]
    R_air = 287.05287;  % Specific gas constant [J/(kg*K)]
    gamma = 1.40;       % Ratio of specific heats [-]
    lapse_rate = 0.0065;% Tropospheric lapse rate [K/m]
    h_trop = 11000.0;   % Troposphere boundary [m]

    % Atmospheric Layer Evaluation
    if alt_m <= h_trop
        T = T0 - lapse_rate * alt_m;
        p = p0 * (T / T0)^(g0 / (lapse_rate * R_air));
    else
        T_trop = T0 - lapse_rate * h_trop;
        p_trop = p0 * (T_trop / T0)^(g0 / (lapse_rate * R_air));
        T = T_trop;
        p = p_trop * exp(-g0 * (alt_m - h_trop) / (R_air * T));
    end

    rho = p / (R_air * T);
    a = sqrt(gamma * R_air * T);
    M = V_inf_mps / a;
    q_bar = 0.5 * rho * V_inf_mps^2;

    % Sutherland's Law for Dynamic Viscosity
    mu0 = 1.716e-5;
    S_suth = 110.4;
    mu = mu0 * (T / T0)^1.5 * (T0 + S_suth) / (T + S_suth);
    Re_per_m = rho * V_inf_mps / mu;

    % Store in Output Structure
    ref.alt_m    = alt_m;
    ref.T_K      = T;
    ref.p_Pa     = p;
    ref.rho      = rho;
    ref.a_mps    = a;
    ref.V_inf    = V_inf_mps;
    ref.M_inf    = M;
    ref.q_bar    = q_bar;
    ref.mu       = mu;
    ref.Re_per_m = Re_per_m;
end
