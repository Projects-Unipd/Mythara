function [r, v] = body_state(body, t_sec, mu_star)
% BODY_STATE Returns the heliocentric state [r, v] of a body at time t.
% Convenience wrapper around elements_to_state.
%
% Input:
%   body    - single body struct from load_bodies (one element of the array)
%   t_sec   - time [s] since epoch t = 0
%   mu_star - gravitational parameter of Mythara [km^3/s^2]
%
% Output:
%   r       - heliocentric position vector [km], 3x1
%   v       - heliocentric velocity vector [km/s], 3x1
%
% Example:
%   bodies  = load_bodies('data/MytharaSystemData.csv');
%   mu_star = 139348062043.343;
%   [r, v]  = body_state(bodies(1), 0, mu_star);   % Cindrel at t = 0

[r, v] = elements_to_state( ...
    body.a,     ...   % semi-major axis [km]
    body.e,     ...   % eccentricity [-]
    body.i,     ...   % inclination [deg]
    body.Omega, ...   % longitude of ascending node [deg]
    body.omega, ...   % argument of periapsis [deg]
    body.M0,    ...   % mean anomaly at t = 0 [deg]
    t_sec,      ...   % time [s]
    mu_star     ...   % Mythara GM [km^3/s^2]
    );

end