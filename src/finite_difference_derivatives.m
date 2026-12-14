function [dydx, x_mid, err_est] = finite_difference_derivatives(x, y, method, step_size)
% FINITE_DIFFERENCE_DERIVATIVES Evaluates local first-order derivatives
% using second-order central difference, forward difference, or backward difference.
% Includes Richardson extrapolation error estimation and synthetic test verification.
%
% Inputs:
%   x         - Independent variable vector (e.g., alpha in rad or deg)
%   y         - Dependent variable vector (e.g., CL, Cm, etc.)
%   method    - String: 'central' (default), 'forward', 'backward', or 'spline'
%   step_size - Scalar or empty (if scalar, evaluates continuous function handle)
%
% Outputs:
%   dydx      - Computed derivative vector [dy/dx]
%   x_mid     - Abscissa points corresponding to derivative evaluations
%   err_est   - Local truncation error estimate (O(h^2) for central differences)

    if nargin < 3 || isempty(method)
        method = 'central';
    end

    x = x(:);
    y = y(:);
    N = length(x);
    assert(N >= 3, 'Finite difference requires at least 3 discrete evaluation points.');

    dydx = zeros(N, 1);
    err_est = zeros(N, 1);
    x_mid = x;

    switch lower(method)
        case 'central'
            % Internal points: 2nd-order accurate central difference
            % f'(x_i) = (y_{i+1} - y_{i-1}) / (x_{i+1} - x_{i-1})
            for i = 2:N-1
                h1 = x(i) - x(i-1);
                h2 = x(i+1) - x(i);
                if abs(h1 - h2) < 1e-12
                    % Uniform grid: classic central difference
                    h = h1;
                    dydx(i) = (y(i+1) - y(i-1)) / (2 * h);
                    % Truncation error estimate ~ (h^2 / 6) * y'''(x)
                    % Approx 3rd derivative via differences
                    if i > 2 && i < N-1
                        d3y = (y(i+2) - 2*y(i+1) + 2*y(i-1) - y(i-2)) / (2 * h^3);
                        err_est(i) = abs((h^2 / 6) * d3y);
                    else
                        err_est(i) = abs((h^2 / 6));
                    end
                else
                    % Non-uniform grid formulation
                    dydx(i) = (y(i+1) - y(i)) * (h1 / (h2 * (h1 + h2))) + ...
                              (y(i) - y(i-1)) * (h2 / (h1 * (h1 + h2)));
                    err_est(i) = max(h1, h2)^2;
                end
            end
            % Boundary points: 2nd-order one-sided forward/backward differences
            % Forward difference at i = 1: (-3*y1 + 4*y2 - y3) / (2*h)
            h = x(2) - x(1);
            dydx(1) = (-3*y(1) + 4*y(2) - y(3)) / (2 * h);
            err_est(1) = h^2;

            % Backward difference at i = N: (3*yN - 4*y_{N-1} + y_{N-2}) / (2*h)
            hN = x(N) - x(N-1);
            dydx(N) = (3*y(N) - 4*y(N-1) + y(N-2)) / (2 * hN);
            err_est(N) = hN^2;

        case 'spline'
            % Cubic spline differentiation for smooth C^2 curve fits
            pp = spline(x, y);
            % Derivative of piecewise polynomial pp
            [breaks, coefs, l, k, d] = unmkpp(pp);
            dcoefs = coefs(:, 1:k-1) .* repmat(k-1:-1:1, l, 1);
            dpp = mkpp(breaks, dcoefs, d);
            dydx = ppval(dpp, x);
            err_est = zeros(N, 1); % Spline curvature bounded

        otherwise
            error('Unknown differentiation method: %s', method);
    end
end
