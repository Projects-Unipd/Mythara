function [r, v] = elements_to_state(a, e, i_deg, Omega_deg, omega_deg, M0_deg, t, mu_star)
% ELEMENTS_TO_STATE Converts orbital elements to Cartesian state [r, v].
%
% Computes the heliocentric position and velocity of a body at time t,
% given its orbital elements at t = 0.
%
% The output is expressed in the Mythara ecliptic frame:
%   X - along initial spacecraft velocity (toward Mythara)
%   Z - perpendicular to ecliptic, along orbital angular momentum
%   Y - Y = Z x X
%
% Input:
%   a         - semi-major axis [km]
%   e         - eccentricity [-]
%   i_deg     - inclination [deg]
%   Omega_deg - longitude of ascending node [deg]
%   omega_deg - argument of periapsis [deg]
%   M0_deg    - mean anomaly at epoch t = 0 [deg]
%   t         - time [s]
%   mu_star   - gravitational parameter of Mythara [km^3/s^2]
%
% Output:
%   r         - heliocentric position vector [km], 3x1
%   v         - heliocentric velocity vector [km/s], 3x1
%
% Dependencies:
%   kepler_equation.m
%   rot_matrix.m

% --------------------------------------------------------------------
% Step 1: Mean anomaly at time t
%   n = mean motion [rad/s]
%   M = M0 + n*t    [rad]
% --------------------------------------------------------------------
n     = sqrt(mu_star / a^3);          % mean motion [rad/s]
M_deg = M0_deg + rad2deg(n * t);      % mean anomaly at time t [deg]
M_deg = mod(M_deg, 360);              % wrap to [0, 360)

% --------------------------------------------------------------------
% Step 2: Solve Kepler's equation
% --------------------------------------------------------------------
E = kepler_equation(M_deg, e);        % eccentric anomaly [rad]

% --------------------------------------------------------------------
% Step 3: True anomaly nu from E
%   tan(nu/2) = sqrt((1+e)/(1-e)) * tan(E/2)
% --------------------------------------------------------------------
nu = 2 * atan2(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2));  % [rad]

% --------------------------------------------------------------------
% Step 4: Position and velocity in the perifocal frame (PQW)
%
%   The perifocal frame lies in the orbital plane:
%     P - points toward periapsis
%     Q - 90 deg ahead in the direction of motion
%     W - perpendicular to orbital plane (angular momentum direction)
%
%   Orbital radius:
%     r_mag = a*(1 - e^2) / (1 + e*cos(nu))
%
%   Position and velocity in PQW:
%     r_pqw = r_mag * [cos(nu); sin(nu); 0]
%     v_pqw = (mu/h) * [-sin(nu); e + cos(nu); 0]
%     where h = sqrt(mu * a * (1 - e^2)) is the specific angular momentum
% --------------------------------------------------------------------
p     = a * (1 - e^2);                              % semi-latus rectum [km]
r_mag = p / (1 + e * cos(nu));                      % orbital radius [km]
h     = sqrt(mu_star * p);                          % specific angular momentum [km^2/s]

r_pqw = r_mag * [cos(nu); sin(nu); 0];              % position in PQW [km]
v_pqw = (mu_star / h) * [-sin(nu); e + cos(nu); 0]; % velocity in PQW [km/s]

% --------------------------------------------------------------------
% Step 5: Rotate from perifocal (PQW) to ecliptic frame (XYZ)
%   Combined active rotation: Q = R3(Omega) * R1(i) * R3(omega)
% --------------------------------------------------------------------
Q = rot_matrix(Omega_deg, 3) * ...
    rot_matrix(i_deg,     1) * ...
    rot_matrix(omega_deg, 3);

r = Q * r_pqw;    % position in ecliptic frame [km]
v = Q * v_pqw;    % velocity in ecliptic frame [km/s]

end