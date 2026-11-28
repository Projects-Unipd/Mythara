function [r1, v1] = hyperbolic_propagate(r0, v0, dt, mu_star)
% HYPERBOLIC_PROPAGATE Propagates a state on a hyperbolic orbit by dt.
%
% Works for hyperbolic orbits (specific energy > 0, a < 0).
% Strategy: state -> elements -> advance hyperbolic mean anomaly -> state.
%
% Input:
%   r0      - initial position [km], 3x1
%   v0      - initial velocity [km/s], 3x1
%   dt      - time of flight [s]
%   mu_star - gravitational parameter [km^3/s^2]
%
% Output:
%   r1      - final position [km], 3x1
%   v1      - final velocity [km/s], 3x1

    r0 = r0(:);
    v0 = v0(:);
    r0_mag = norm(r0);
    v0_mag = norm(v0);

    % --------------------------------------------------------------------
    % Orbital elements relevant for hyperbola
    % --------------------------------------------------------------------
    h_vec = cross(r0, v0);
    h_mag = norm(h_vec);

    % Specific energy and semi-major axis (a < 0 for hyperbola)
    energy = v0_mag^2 / 2 - mu_star / r0_mag;
    a      = -mu_star / (2 * energy);       % negative for hyperbola

    % Eccentricity vector and magnitude
    e_vec = (1 / mu_star) * ((v0_mag^2 - mu_star / r0_mag) * r0 - dot(r0, v0) * v0);
    e     = norm(e_vec);                    % > 1 for hyperbola

    if e <= 1
        error('hyperbolic_propagate: orbit is not hyperbolic (e = %.4f).', e);
    end

    % Semi-latus rectum
    p = h_mag^2 / mu_star;

    % --------------------------------------------------------------------
    % Current true anomaly nu0 from position
    % --------------------------------------------------------------------
    cos_nu0 = dot(e_vec, r0) / (e * r0_mag);
    cos_nu0 = max(-1, min(1, cos_nu0));
    nu0     = acos(cos_nu0);
    if dot(r0, v0) < 0
        nu0 = -nu0;   % approaching periapsis
    end

    % --------------------------------------------------------------------
    % Hyperbolic anomaly H0 from true anomaly nu0
    %   tanh(H/2) = sqrt((e-1)/(e+1)) * tan(nu/2)
    % --------------------------------------------------------------------
    tanh_H0_2 = sqrt((e - 1) / (e + 1)) * tan(nu0 / 2);
    H0        = 2 * atanh(tanh_H0_2);

    % Mean anomaly at t0
    M0 = e * sinh(H0) - H0;

    % --------------------------------------------------------------------
    % Advance mean anomaly by dt
    %   Mean motion for hyperbola: n = sqrt(mu / (-a)^3)
    % --------------------------------------------------------------------
    n  = sqrt(mu_star / (-a)^3);
    M1 = M0 + n * dt;

    % Solve hyperbolic Kepler equation for H1
    H1 = kepler_hyperbolic(M1, e);

    if ~isfinite(H1)
        % Kepler solver failed (extreme hyperbola): return NaN state
        r1 = NaN(3, 1);
        v1 = NaN(3, 1);
        return;
    end

    % True anomaly at t1
    nu1 = 2 * atan2(sqrt(e + 1) * sinh(H1 / 2), sqrt(e - 1) * cosh(H1 / 2));

    % --------------------------------------------------------------------
    % Position and velocity in perifocal frame at nu1
    % --------------------------------------------------------------------
    r1_mag = p / (1 + e * cos(nu1));

    r_pqw = r1_mag * [cos(nu1); sin(nu1); 0];
    v_pqw = (mu_star / h_mag) * [-sin(nu1); e + cos(nu1); 0];

    % --------------------------------------------------------------------
    % Rotation from perifocal to inertial frame
    % Build rotation from the orbit's own vectors:
    %   P_hat = e_vec direction (toward periapsis)
    %   W_hat = h_vec direction (orbit normal)
    %   Q_hat = W x P
    % --------------------------------------------------------------------
    P_hat = e_vec / e;
    W_hat = h_vec / h_mag;
    Q_hat = cross(W_hat, P_hat);

    % Rotation matrix columns are the perifocal basis in inertial frame
    R = [P_hat, Q_hat, W_hat];

    r1 = R * r_pqw;
    v1 = R * v_pqw;
end