function test_derivative_calculations()
% TEST_DERIVATIVE_CALCULATIONS Verifies finite difference numerical routines
% against known analytical test functions.
    fprintf('Running test_derivative_calculations...\n');

    % Test function: y = x^3 - 3*x^2 + 2*x
    % Analytical derivative: dy/dx = 3*x^2 - 6*x + 2
    x = linspace(-2, 3, 51)';
    y = x.^3 - 3*x.^2 + 2*x;
    dydx_exact = 3*x.^2 - 6*x + 2;

    [dydx_num, ~, err_est] = finite_difference_derivatives(x, y, 'central');
    
    % Internal points should have O(h^2) accuracy
    h = x(2) - x(1);
    max_err_internal = max(abs(dydx_num(2:end-1) - dydx_exact(2:end-1)));
    assert(max_err_internal < 10 * h^2, 'Numerical Error: Central difference error exceeds theoretical O(h^2) bound.');

    fprintf('  PASSED: test_derivative_calculations completed with max error: %.2e.\n', max_err_internal);
end
