function state = KM_solver(t, body)
% KM_SOLVER Keplerian orbit propagator for a heliocentric body.
% Computes the inertial state vector [X; Y; Z; Vx; Vy; Vz] at time t [s].
%
% Input:
%   t     - epoch [s]
%   body  - body struct with orbital elements (a [km], e [-], i, Omega, omega, M0 [deg])
%           and optional field mu_star [km^3/s^2]
%
% Output:
%   state - 6x1 heliocentric state vector [km; km/s]

%% 1. Central star gravitational parameter
% Planets orbit the central star, not their own gravitational parameter (body.mu)
if isfield(body, 'mu_star')
    mu_central = body.mu_star;
else
    mu_central = 139348062043.343;  % [km^3/s^2] Mythara star GM
end

%% 2. Orbital elements
a = body.a;                  % semi-major axis [km]
e = body.e;                  % eccentricity [-]

% Convert angular elements from deg (load_bodies convention) to rad
i  = body.i     * (pi / 180);
Om = body.Omega * (pi / 180);
w  = body.omega * (pi / 180);
M0 = body.M0    * (pi / 180);

%% 3. Mean motion and mean anomaly at time t
n = sqrt(mu_central / a^3);
M = mod(M0 + n * t, 2 * pi);

%% 4. Solve Kepler's equation M = E - e*sin(E) via Newton-Raphson
E = M;
if e > 0.8
    E = pi;
end

tol      = 1e-13;
max_iter = 100;
for iter = 1:max_iter
    f  = E - e * sin(E) - M;
    fp = 1 - e * cos(E);
    dE = -f / fp;
    E  = E + dE;
    if abs(dE) < tol
        break;
    end
end

%% 5. True anomaly and orbital radius
nu     = 2 * atan2(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2));
r_norm = a * (1 - e * cos(E));

%% 6. State vector in the perifocal frame (PQW)
r_pqw = [r_norm * cos(nu);
    r_norm * sin(nu);
    0];

p = a * (1 - e^2);
h = sqrt(mu_central * p);

v_pqw = [-(mu_central / h) * sin(nu);
    (mu_central / h) * (e + cos(nu));
    0];

%% 7. Rotation from perifocal (PQW) to heliocentric inertial frame (IJK)
R3_Om = [cos(Om), -sin(Om), 0;
    sin(Om),  cos(Om), 0;
    0,        0,       1];

R1_i  = [1, 0,       0;
    0, cos(i), -sin(i);
    0, sin(i),  cos(i)];

R3_w  = [cos(w), -sin(w), 0;
    sin(w),  cos(w), 0;
    0,       0,      1];

Q_pX = R3_Om * R1_i * R3_w;

r_ijk = Q_pX * r_pqw;
v_ijk = Q_pX * v_pqw;

state = [r_ijk; v_ijk];
end