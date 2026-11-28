function [r0, v0, v_arr, vx0_sol, exitflag] = initial_arc(vx0_guess, t0, t_f1, target_body, bodies, mu_star)
% INITIAL_ARC Solves the initial hyperbolic arc from X = -200 AU to a target.
%
% The spacecraft starts at [-200 AU, Y0, Z0] with velocity [vx0, 0, 0]
% (incoming interstellar asymptote along +X). Solves for Y0, Z0, vx0 so
% that the trajectory reaches the target body at time t_f1.
%
% Input:
%   vx0_guess   - initial guess for X-velocity [km/s] (> 0)
%   t0          - initial time [s]
%   t_f1        - arrival time at target [s]
%   target_body - body struct (typically Xerion, the outermost)
%   bodies      - struct array from load_bodies
%   mu_star     - central star gravitational parameter [km^3/s^2]
%
% Output:
%   r0          - solved initial position [km], 3x1 ([-200 AU, Y0, Z0])
%   v0          - solved initial velocity [km/s], 3x1 ([vx0_sol, 0, 0])
%   v_arr       - spacecraft velocity at arrival [km/s], 3x1
%   vx0_sol     - solved X-velocity [km/s]
%   exitflag    - 1 converged, 0 failed

    AU = 149597870.691;

    r0 = NaN(3,1); v0 = NaN(3,1); v_arr = NaN(3,1); vx0_sol = NaN;
    exitflag = 0;

    dt = t_f1 - t0;
    if dt <= 0, return; end

    [r_target, ~] = body_state(target_body, t_f1, mu_star);

    X0 = -200 * AU;

    % --------------------------------------------------------------------
    % Newton solver on 3 unknowns: Y0, Z0, vx0
    % 3 equations: r_prop(dt) = r_target
    % --------------------------------------------------------------------
    Y0  = r_target(2);
    Z0  = r_target(3);
    vx0 = vx0_guess;

    tol      = 1.0;       % [km]
    max_iter = 100;
    dpos     = 1e4;       % [km] finite-difference step for Y0, Z0
    dvel     = 1e-3;      % [km/s] finite-difference step for vx0

    converged = false;

    for iter = 1:max_iter
        r0_try = [X0; Y0; Z0];
        v0_try = [vx0; 0; 0];

        r_prop = propagate_any(r0_try, v0_try, dt, mu_star);
        if any(~isfinite(r_prop))
            vx0 = vx0 * 1.1;  % increase speed if propagation failed
            continue;
        end

        err_vec = r_prop - r_target;
        if norm(err_vec) < tol
            converged = true;
            break;
        end

        % Numerical Jacobian J = d(r_prop)/d(Y0, Z0, vx0) [3x3]
        J = zeros(3,3);

        rY = propagate_any([X0; Y0 + dpos; Z0], v0_try, dt, mu_star);
        rZ = propagate_any([X0; Y0; Z0 + dpos], v0_try, dt, mu_star);
        rV = propagate_any(r0_try, [vx0 + dvel; 0; 0], dt, mu_star);

        if any(~isfinite(rY)) || any(~isfinite(rZ)) || any(~isfinite(rV))
            vx0 = vx0 * 1.1;
            continue;
        end

        J(:,1) = (rY - r_prop) / dpos;
        J(:,2) = (rZ - r_prop) / dpos;
        J(:,3) = (rV - r_prop) / dvel;

        if rcond(J) < 1e-15
            break;
        end

        delta = -J \ err_vec;

        % Step damping on each component
        max_pos_step = 30 * AU;
        max_vel_step = 2.0;   % [km/s]
        if abs(delta(1)) > max_pos_step, delta(1) = sign(delta(1)) * max_pos_step; end
        if abs(delta(2)) > max_pos_step, delta(2) = sign(delta(2)) * max_pos_step; end
        if abs(delta(3)) > max_vel_step, delta(3) = sign(delta(3)) * max_vel_step; end

        Y0  = Y0  + delta(1);
        Z0  = Z0  + delta(2);
        vx0 = vx0 + delta(3);

        % Keep vx0 positive
        if vx0 <= 0, vx0 = 0.1; end
    end

    if ~converged, return; end

    r0      = [X0; Y0; Z0];
    v0      = [vx0; 0; 0];
    vx0_sol = vx0;

    [~, v_arr] = propagate_any_state(r0, v0, dt, mu_star);

    exitflag = 1;
end


% ========================================================================
% LOCAL: propagate choosing elliptic or hyperbolic branch automatically
% ========================================================================
function r_out = propagate_any(r0, v0, dt, mu_star)
    [r_out, ~] = propagate_any_state(r0, v0, dt, mu_star);
end


function [r_out, v_out] = propagate_any_state(r0, v0, dt, mu_star)
    r_out = NaN(3,1);
    v_out = NaN(3,1);

    energy = norm(v0)^2 / 2 - mu_star / norm(r0);

    if energy > 0
        [r_out, v_out] = hyperbolic_propagate(r0, v0, dt, mu_star);
    else
        [a, e, i, Om, om, M0] = state_to_elements(r0, v0, mu_star);
        if a <= 0 || ~isfinite(a), return; end
        n  = sqrt(mu_star / a^3);
        M1 = mod(M0 + rad2deg(n * dt), 360);
        [r_out, v_out] = elements_to_state(a, e, i, Om, om, M1, 0, mu_star);
    end
end