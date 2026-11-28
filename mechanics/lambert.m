function [v1, v2, exitflag] = lambert(r1, r2, dt, mu_star, branch)
% LAMBERT Solves Lambert's problem via shooting on Keplerian propagation.
%
% Strategy: guess v1, propagate (r1, v1) for dt, measure error to r2,
% correct v1 with Newton-Raphson (numerical 3x3 Jacobian). Reuses the
% exact Keplerian propagator for robustness.
%
% Input:
%   r1       - departure position [km], 3x1
%   r2       - arrival position [km], 3x1
%   dt       - time of flight [s], > 0
%   mu_star  - gravitational parameter [km^3/s^2]
%   branch   - 'pro' (prograde, default) or 'retro'
%
% Output:
%   v1       - departure velocity [km/s], 3x1
%   v2       - arrival velocity [km/s], 3x1
%   exitflag - 1 converged, 0 failed

    if nargin < 5, branch = 'pro'; end

    r1 = r1(:);  r2 = r2(:);
    v1 = NaN(3, 1);  v2 = NaN(3, 1);  exitflag = 0;

    if dt <= 0, return; end

    r1_mag = norm(r1);
    r2_mag = norm(r2);

    % --------------------------------------------------------------------
    % Initial guess for v1
    %
    % Use a quasi-circular velocity in the transfer plane defined by r1, r2
    % and the prograde/retrograde branch choice.
    % --------------------------------------------------------------------
    cross12 = cross(r1, r2);
    if norm(cross12) < 1e-10
        return;   % collinear, degenerate
    end

    % Orbit normal (prograde = +Z component)
    h_hat = cross12 / norm(cross12);
    if strcmp(branch, 'retro')
        h_hat = -h_hat;
    end
    if h_hat(3) < 0 && strcmp(branch, 'pro')
        h_hat = -h_hat;
    end

    % Transfer angle
    cos_dnu = max(-1, min(1, dot(r1, r2) / (r1_mag * r2_mag)));
    dnu = acos(cos_dnu);
    if dot(cross(r1, r2), h_hat) < 0
        dnu = 2 * pi - dnu;
    end

    % Estimate semi-major axis for the short (direct) transfer arc.
    % Minimum-energy ellipse: a_min = s/2, where s is the semi-perimeter.
    chord   = norm(r2 - r1);
    s_semi  = (r1_mag + r2_mag + chord) / 2;
    a_min   = s_semi / 2;
    a_guess = a_min * 1.1;

    % Initial v1 direction: blend of transverse and chord directions
    r1_hat    = r1 / r1_mag;
    t1_hat    = cross(h_hat, r1_hat);
    t1_hat    = t1_hat / norm(t1_hat);
    chord_hat = (r2 - r1) / chord;

    v_dir = t1_hat + 0.3 * chord_hat;
    v_dir = v_dir / norm(v_dir);

    % Elliptic minimum-energy speed guess
    v_mag_ell = sqrt(mu_star * (2 / r1_mag - 1 / a_guess));
    if ~isfinite(v_mag_ell) || v_mag_ell <= 0
        v_mag_ell = sqrt(mu_star / r1_mag);
    end

    % Straight-line speed needed to cover the chord in dt (for fast/hyperbolic arcs)
    v_mag_chord = chord / dt;

    % Pick the larger speed and bias direction toward chord if chord speed dominates
    if v_mag_chord > v_mag_ell
        v_mag_guess = v_mag_chord;
        v_dir = chord_hat + 0.3 * t1_hat;
        v_dir = v_dir / norm(v_dir);
    else
        v_mag_guess = v_mag_ell;
    end

    v1 = v_mag_guess * v_dir;

    % --------------------------------------------------------------------
    % Newton iteration: find v1 such that propagate(r1, v1, dt) = r2
    % --------------------------------------------------------------------
    tol      = 1e-3;     % [km] position error tolerance
    max_iter = 100;
    dv       = 1e-3;     % [km/s] finite-difference step for Jacobian

    converged = false;

    for iter = 1:max_iter
        r_prop = propagate_pos(r1, v1, dt, mu_star);
        if any(~isfinite(r_prop))
            % Bad guess: nudge velocity toward chord speed
            v1 = 0.5 * v1 + 0.5 * (chord / dt) * chord_hat;
            continue;
        end

        err_vec = r_prop - r2;
        err_mag = norm(err_vec);

        if err_mag < tol
            converged = true;
            break;
        end

        % Numerical Jacobian J = d(r_prop)/d(v1) [3x3]
        J = zeros(3, 3);
        for j = 1:3
            v_pert    = v1;
            v_pert(j) = v_pert(j) + dv;
            r_pert    = propagate_pos(r1, v_pert, dt, mu_star);
            if any(~isfinite(r_pert))
                J(:, j) = 0;
            else
                J(:, j) = (r_pert - r_prop) / dv;
            end
        end

        % Newton step: solve J * delta_v = -err_vec
        if rcond(J) < 1e-15
            break;   % singular Jacobian
        end
        delta_v = -J \ err_vec;

        % Step damping: cap update to 30% of current speed for stability
        step_scale = 1.0;
        max_dv = 0.3 * norm(v1);
        if norm(delta_v) > max_dv
            step_scale = max_dv / norm(delta_v);
        end
        v1 = v1 + step_scale * delta_v;
    end

    if ~converged, return; end

    % --------------------------------------------------------------------
    % Compute arrival velocity v2 by propagating to dt
    % --------------------------------------------------------------------
    [~, v2] = propagate_state(r1, v1, dt, mu_star);

    exitflag = 1;
end


% ========================================================================
% LOCAL: propagate position only (faster for Jacobian evaluation)
% ========================================================================
function r_out = propagate_pos(r0, v0, dt, mu_star)
    [r_out, ~] = propagate_state(r0, v0, dt, mu_star);
end


% ========================================================================
% LOCAL: propagate full state, elliptic or hyperbolic (auto-detect)
% ========================================================================
function [r_out, v_out] = propagate_state(r0, v0, dt, mu_star)

    r_out = NaN(3, 1);
    v_out = NaN(3, 1);

    % Select propagator based on specific mechanical energy
    energy = norm(v0)^2 / 2 - mu_star / norm(r0);

    if energy > 0
        % Hyperbolic orbit
        [r_out, v_out] = hyperbolic_propagate(r0, v0, dt, mu_star);
        return;
    end

    % Elliptic orbit
    [a, e, i_deg, Om_deg, om_deg, M0_deg] = state_to_elements_local(r0, v0, mu_star);

    if a <= 0 || ~isfinite(a) || ~isfinite(M0_deg)
        return;
    end

    % Advance mean anomaly
    n  = sqrt(mu_star / a^3);
    M1 = mod(M0_deg + rad2deg(n * dt), 360);

    % Elements -> state
    [r_out, v_out] = elements_to_state_local(a, e, i_deg, Om_deg, om_deg, M1, mu_star);
end


% ========================================================================
% LOCAL: state to elements (self-contained copy)
% ========================================================================
function [a, e, i_deg, Omega_deg, omega_deg, M_deg] = state_to_elements_local(r, v, mu_star)

    r_mag = norm(r);
    v_mag = norm(v);

    h_vec = cross(r, v);
    h_mag = norm(h_vec);

    K     = [0; 0; 1];
    N_vec = cross(K, h_vec);
    N_mag = norm(N_vec);

    e_vec = (1 / mu_star) * ((v_mag^2 - mu_star / r_mag) * r - dot(r, v) * v);
    e_mag = norm(e_vec);

    E_mec = v_mag^2 / 2 - mu_star / r_mag;
    a     = -mu_star / (2 * E_mec);

    i_deg = acosd(h_vec(3) / h_mag);

    if N_mag < 1e-10
        Omega_deg = 0;
    else
        Omega_deg = mod(atan2d(N_vec(2), N_vec(1)), 360);
    end

    if e_mag < 1e-10
        omega_deg = 0;
    elseif N_mag < 1e-10
        omega_deg = mod(atan2d(e_vec(2), e_vec(1)), 360);
    else
        N_hat = N_vec / N_mag;
        e_hat = e_vec / e_mag;
        h_hat = h_vec / h_mag;
        cos_o = dot(N_hat, e_hat);
        sin_o = dot(cross(N_hat, e_hat), h_hat);
        omega_deg = mod(atan2d(sin_o, cos_o), 360);
    end

    if e_mag < 1e-10
        nu_deg = mod(atan2d(dot(cross(N_vec, r), h_vec / h_mag) / N_mag, dot(N_vec, r) / N_mag), 360);
    else
        nu = acosd(max(-1, min(1, dot(e_vec, r) / (e_mag * r_mag))));
        if dot(r, v) < 0, nu = 360 - nu; end
        nu_deg = nu;
    end

    nu_rad = deg2rad(nu_deg);
    if e_mag < 1
        E_rad = 2 * atan2(sqrt(1 - e_mag) * sin(nu_rad / 2), sqrt(1 + e_mag) * cos(nu_rad / 2));
        M_rad = E_rad - e_mag * sin(E_rad);
        M_deg = mod(rad2deg(M_rad), 360);
    else
        % Hyperbolic/parabolic: not supported here, return NaN to reject guess
        M_deg = NaN;
    end
    e = e_mag;
end


% ========================================================================
% LOCAL: elements to state (self-contained copy)
% ========================================================================
function [r, v] = elements_to_state_local(a, e, i_deg, Omega_deg, omega_deg, M0_deg, mu_star)

    M_deg = mod(M0_deg, 360);
    M     = deg2rad(M_deg);

    % Kepler solve
    E = M + e * sin(M);
    for it = 1:100
        f  = E - e * sin(E) - M;
        fp = 1 - e * cos(E);
        dE = -f / fp;
        E  = E + dE;
        if abs(dE) < 1e-13, break; end
    end

    nu = 2 * atan2(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2));

    p     = a * (1 - e^2);
    r_mag = p / (1 + e * cos(nu));
    h     = sqrt(mu_star * p);

    r_pqw = r_mag * [cos(nu); sin(nu); 0];
    v_pqw = (mu_star / h) * [-sin(nu); e + cos(nu); 0];

    Q = rot_z(Omega_deg) * rot_x(i_deg) * rot_z(omega_deg);

    r = Q * r_pqw;
    v = Q * v_pqw;
end

function Q = rot_x(ang)
    c = cosd(ang); s = sind(ang);
    Q = [1, 0,  0;
         0, c, -s;
         0, s,  c];
end

function Q = rot_z(ang)
    c = cosd(ang); s = sind(ang);
    Q = [c, -s, 0;
         s,  c, 0;
         0,  0, 1];
end