function is_valid = validate_inputs(ac, ref)
% VALIDATE_INPUTS Asserts physical consistency, positive definiteness,
% and bounds of all aircraft geometric, mass, and atmospheric inputs.
%
% Inputs:
%   ac  - Aircraft data structure from aircraft_data()
%   ref - Atmospheric reference structure from reference_conditions()
%
% Output:
%   is_valid - Boolean flag (true if all validation checks pass)

    is_valid = true;

    % 1. Geometric Consistency Checks
    assert(ac.f35a.S > 0, 'Validation Error: Wing area S must be strictly positive.');
    assert(ac.f35a.b > 0, 'Validation Error: Wingspan b must be strictly positive.');
    assert(ac.f35a.c_bar > 0, 'Validation Error: Mean aerodynamic chord c_bar must be strictly positive.');
    assert(abs(ac.f35a.AR - (ac.f35a.b^2 / ac.f35a.S)) < 1e-4, ...
        'Validation Error: Wing aspect ratio AR does not match b^2 / S.');

    % 2. Mass and Inertia Bounds
    assert(ac.f35a.m_empty > 0 && ac.f35a.m_empty < ac.f35a.m_mtow, ...
        'Validation Error: Empty mass must be positive and less than MTOW.');
    assert(ac.f35a.m_ref >= ac.f35a.m_empty && ac.f35a.m_ref <= ac.f35a.m_mtow, ...
        'Validation Error: Combat reference mass must lie within [Empty, MTOW].');
    assert(ac.f35a.Ixx > 0 && ac.f35a.Iyy > 0 && ac.f35a.Izz > 0, ...
        'Validation Error: Principal moments of inertia must be strictly positive.');
    assert(ac.f35a.Ixx * ac.f35a.Izz > ac.f35a.Ixz^2, ...
        'Validation Error: Inertia tensor determinant test failed (Ixx*Izz > Ixz^2 required).');

    % 3. Aerodynamic and Neutral Point Ranges
    assert(ac.f35a.x_NP_frac > 0 && ac.f35a.x_NP_frac < 1.0, ...
        'Validation Error: Neutral point fraction must lie within (0, 1).');
    assert(ac.f35a.x_CG_frac > 0 && ac.f35a.x_CG_frac < 1.0, ...
        'Validation Error: CG fraction must lie within (0, 1).');

    % 4. Atmospheric Conditions Checks
    assert(ref.rho > 0, 'Validation Error: Atmospheric density must be strictly positive.');
    assert(ref.V_inf > 0, 'Validation Error: True airspeed must be strictly positive.');
    assert(ref.q_bar > 0, 'Validation Error: Dynamic pressure must be strictly positive.');
    assert(ref.M_inf > 0 && ref.M_inf < 3.0, ...
        'Validation Error: Mach number out of physical flight envelope.');

    fprintf('Input validation completed successfully: All physical invariants satisfied.\n');
end
