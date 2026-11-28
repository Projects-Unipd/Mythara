function E = kepler_equation(M_deg, e)
% KEPLER_EQUATION Solves Kepler's equation M = E - e*sin(E) for E.
% Uses Newton-Raphson iteration.
%
% Input:
%   M_deg - mean anomaly [deg], scalar or array
%   e     - eccentricity [-], scalar (same e applied to all M values)
%
% Output:
%   E     - eccentric anomaly [rad], same size as M_deg
%
% Example:
%   E = kepler_equation(121.72, 0.05)   % Cindrel at t = 0

% --- Input validation -----------------------------------------------
if e < 0 || e >= 1
    error('kepler_equation: eccentricity must be in [0, 1). Got e = %.4f', e);
end

% --- Work in radians internally -------------------------------------
M = deg2rad(M_deg);

% --- Initial guess for E --------------------------------------------
% For low eccentricity E ~ M is enough; M + e*sin(M) improves convergence at higher e
E = M + e .* sin(M);

% --- Newton-Raphson iteration ---------------------------------------
max_iter = 100;
tol      = 1e-12;   % [rad] (~2e-11 deg), well below any physical requirement

for iter = 1:max_iter
    f       = E - e .* sin(E) - M;   % residual
    f_prime = 1 - e .* cos(E);       % derivative

    delta_E = -f ./ f_prime;         % Newton step
    E       = E + delta_E;           % update

    % Check convergence across all elements
    if all(abs(delta_E) < tol)
        return;
    end
end

% Should never trigger for e < 1
error('kepler_equation: did not converge after %d iterations.', max_iter);

end