function [v1, v2, varargout] = lambert_universal(mu, dt, r1, r2, varargin)
% LAMBERT_UNIVERSAL Solves the 0-revolution Lambert problem using universal variables.
%
% Input:
%   mu       - central body gravitational parameter [km^3/s^2]
%   dt       - time of flight [s]
%   r1, r2   - initial and final position vectors [km]
%   varargin - optional flag: 1 for long way (theta > pi), 0 for short way (default)
%
% Output:
%   v1, v2   - departure and arrival velocity vectors [km/s], 1x3 row vectors

if nargout > 2
    for k = 1:(nargout - 2)
        varargout{k} = 0;
    end
end

r1 = r1(:);
r2 = r2(:);
r1_mag = norm(r1);
r2_mag = norm(r2);

cos_theta = dot(r1, r2) / (r1_mag * r2_mag);
theta = acos(max(-1, min(1, cos_theta)));

% Long-way transfer option
if nargin >= 5 && varargin{1} == 1
    theta = 2 * pi - theta;
end

A = sin(theta) * sqrt(r1_mag * r2_mag / (1 - cos(theta)));

% Bisection on universal variable z (0-revolution bounds)
z_low = -100;             % lower bound for steep hyperbolic transfers
z_up  = 4 * pi^2 - 0.1;   % upper bound for 0-rev elliptic transfers

tol = 1e-6;               % [s] time-of-flight tolerance
for iter = 1:150
    z = (z_low + z_up) / 2;
    [C, S] = stumpff_local(z);
    y = r1_mag + r2_mag + A * (z * S - 1) / sqrt(C);

    if y < 0
        z_low = z;
        continue;
    end

    chi = sqrt(y / C);
    t_calc = (chi^3 * S + A * sqrt(y)) / sqrt(mu);

    if abs(t_calc - dt) < tol
        break;
    end

    if t_calc < dt
        z_low = z;
    else
        z_up = z;
    end
end

% Lagrange coefficients
f     = 1 - y / r1_mag;
g     = A * sqrt(y / mu);
g_dot = 1 - y / r2_mag;

v1 = ((r2 - f * r1) / g)';
v2 = ((g_dot * r2 - r1) / g)';
end


function [C, S] = stumpff_local(z)
% STUMPFF_LOCAL Evaluates Stumpff functions C(z) and S(z).
if z > 1e-6
    C = (1 - cos(sqrt(z))) / z;
    S = (sqrt(z) - sin(sqrt(z))) / (sqrt(z)^3);
elseif z < -1e-6
    C = (cosh(sqrt(-z)) - 1) / (-z);
    S = (sinh(sqrt(-z)) - sqrt(-z)) / (sqrt(-z)^3);
else
    C = 1 / 2;
    S = 1 / 6;
end
end