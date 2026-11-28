function H = kepler_hyperbolic(M, e)
% KEPLER_HYPERBOLIC Solves the hyperbolic Kepler equation M = e*sinh(H) - H.
%
% Uses damped Newton-Raphson iteration to find the hyperbolic anomaly H.
%
% Input:
%   M - hyperbolic mean anomaly [rad], scalar
%   e - eccentricity [-], must be > 1
%
% Output:
%   H - hyperbolic anomaly [rad] (NaN if solver fails to converge)
%
% Note: unlike the elliptic case, M and H here are dimensionless
%       quantities related to the hyperbolic orbit, not angles in [0, 2*pi].

if e <= 1
    error('kepler_hyperbolic: eccentricity must be > 1. Got e = %.4f', e);
end

% Initial guess: linear estimate for small |M|, asymptotic log estimate otherwise
if abs(M) < 6 && abs(M) <= 4 * e
    H = M / (e - 1);
else
    H = sign(M) * log(2 * abs(M) / e + 1.8);
end

% Newton-Raphson with step damping for robustness
tol = 1e-11;
for iter = 1:200
    sh = sinh(H);
    ch = cosh(H);
    f  = e * sh - H - M;      % residual
    fp = e * ch - 1;          % derivative
    if fp < 1e-30, fp = 1e-30; end
    dH = -f / fp;

    % Damp very large steps to avoid overshoot in sinh/cosh
    if abs(dH) > 1
        dH = sign(dH);
    end

    H = H + dH;
    if abs(dH) < tol
        return;
    end
end

% Did not converge: return NaN so callers can reject this case quietly
% (during sequence search, extreme trial hyperbolas are discarded anyway)
H = NaN;
end