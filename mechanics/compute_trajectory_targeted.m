function traj = compute_trajectory_targeted(t0_sec, vx0_guess, sequence, bodies, mu_star)
% COMPUTE_TRAJECTORY_TARGETED Builds a trajectory with Lambert-targeted arcs.
%
% Uses Lambert targeting to reach each body exactly, so positions at every
% flyby match the body positions by construction. The gravity assist at each
% encounter is set to match the required outgoing direction; the residual
% V_inf magnitude mismatch (discontinuity) is reported per flyby.
%
% Input:
%   t0_sec    - initial time [s]
%   vx0_guess - guess for interstellar X-velocity [km/s]
%   sequence  - flyby struct array; sequence(1) must be Xerion
%   bodies    - struct array from load_bodies
%   mu_star   - Mythara GM [km^3/s^2]
%
% Output:
%   traj - struct with fields:
%            .valid, .violations
%            .r0, .v0, .vx0
%            .flybys     : struct array, per flyby:
%                            .body_id, .t, .r_body, .r_unit
%                            .V_inf_in   (from incoming arc)
%                            .V_inf_out  (required by outgoing arc)
%                            .V_inf_disc (|out| - |in|, the discontinuity)
%                            .V_inf      (used for scoring = V_inf_in)
%                            .delta_req  required deflection [rad]
%                            .delta_max  max feasible deflection [rad]
%                            .h          pericenter altitude achieving delta [km]
%                            .feasible   true if deflection within limits
%                            .is_scientific
%            .arcs       : per arc, .r_start/.v_start/.r_end/.v_end/.t_start/.t_end
%            .total_disc : sum of |V_inf_disc| over all flybys [km/s]

    traj.valid      = true;
    traj.violations = {};
    traj.flybys     = struct();
    traj.arcs       = struct();
    traj.total_disc = 0;

    n = numel(sequence);

    % --------------------------------------------------------------------
    % Initial hyperbolic arc to first body (Xerion)
    % --------------------------------------------------------------------
    first_body = get_body(bodies, sequence(1).body_id);
    [r0, v0, v_arr_first, vx0_sol, flag] = initial_arc( ...
        vx0_guess, t0_sec, sequence(1).t_flyby_sec, first_body, bodies, mu_star);

    if ~flag
        traj.valid = false;
        traj.violations{end+1} = 'initial_arc failed';
        traj.r0 = NaN(3, 1);
        traj.v0 = NaN(3, 1);
        traj.vx0 = NaN;
        return;
    end

    traj.r0  = r0;
    traj.v0  = v0;
    traj.vx0 = vx0_sol;

    [r_b1, v_b1] = body_state(first_body, sequence(1).t_flyby_sec, mu_star);

    % First flyby state
    cur.t       = sequence(1).t_flyby_sec;
    cur.r       = r_b1;
    cur.v_sc_in = v_arr_first;        % heliocentric arrival velocity at Xerion
    cur.v_body  = v_b1;
    cur.bid     = sequence(1).body_id;
    V_inf_in_1  = norm(v_arr_first - v_b1);

    % Store first flyby (incoming only; outgoing set when targeting arc 2)
    traj.flybys(1).body_id       = sequence(1).body_id;
    traj.flybys(1).t             = cur.t;
    traj.flybys(1).r_body        = r_b1;
    traj.flybys(1).r_unit        = r_b1 / norm(r_b1);
    traj.flybys(1).V_inf_in      = V_inf_in_1;
    traj.flybys(1).V_inf         = V_inf_in_1;
    traj.flybys(1).is_scientific = sequence(1).is_scientific;

    % Initial arc record
    traj.arcs(1).t_start = t0_sec;
    traj.arcs(1).t_end   = cur.t;
    traj.arcs(1).r_start = r0;
    traj.arcs(1).v_start = v0;
    traj.arcs(1).r_end   = r_b1;
    traj.arcs(1).v_end   = v_arr_first;

    % --------------------------------------------------------------------
    % Target each subsequent body with Lambert
    % --------------------------------------------------------------------
    for i = 2:n
        body   = get_body(bodies, sequence(i).body_id);
        t_next = sequence(i).t_flyby_sec;
        dt     = t_next - cur.t;

        if dt <= 0
            traj.valid = false;
            traj.violations{end+1} = sprintf('Flyby %d: non-positive dt', i);
            return;
        end

        [r_b, v_b] = body_state(body, t_next, mu_star);

        % Lambert from current body position to next body position
        [v_dep, v_arr, lf] = lambert(cur.r, r_b, dt, mu_star, 'pro');
        if ~lf
            traj.valid = false;
            traj.violations{end+1} = sprintf('Flyby %d: Lambert failed', i);
            return;
        end

        % --- Gravity assist at the current flyby (body cur.bid) ---
        % Incoming and required outgoing V_inf relative to current body
        Vinf_in_vec  = cur.v_sc_in - cur.v_body;
        Vinf_out_vec = v_dep       - cur.v_body;
        Vin  = norm(Vinf_in_vec);
        Vout = norm(Vinf_out_vec);

        % Required deflection angle
        cosang    = max(-1, min(1, dot(Vinf_in_vec, Vinf_out_vec) / (Vin * Vout + 1e-12)));
        delta_req = acos(cosang);

        cur_body = get_body(bodies, cur.bid);

        % Max deflection and corresponding pericenter altitude
        if cur_body.mu == 0
            % Nyxar: massless, no deflection possible
            delta_max = 0;
            h_used    = NaN;
            feasible  = (delta_req < 1e-3);
        else
            r_p_min   = 1.1 * cur_body.radius;          % h = 0.1 R
            sh_max    = 1 / (1 + r_p_min * Vin^2 / cur_body.mu);
            delta_max = 2 * asin(sh_max);

            defl_tol = 1e-6;  % [rad] tolerance for boundary flybys
            if delta_req <= delta_max * (1 + defl_tol) && delta_req > 1e-9
                sh     = sin(min(delta_req, delta_max) / 2);  % clamp to max
                r_p    = (1 / sh - 1) * cur_body.mu / Vin^2;
                h_used = r_p - cur_body.radius;
                % Allow tiny numerical overshoot on altitude bounds
                feasible = (h_used >= 0.1 * cur_body.radius * (1 - defl_tol) && ...
                            h_used <= 100 * cur_body.radius * (1 + defl_tol));
            else
                h_used   = NaN;
                feasible = false;
            end
        end

        % Discontinuity in V_inf magnitude (closed later by fmincon)
        V_inf_disc = Vout - Vin;
        traj.total_disc = traj.total_disc + abs(V_inf_disc);

        % Fill outgoing info on the previous flyby record
        traj.flybys(i-1).V_inf_out  = Vout;
        traj.flybys(i-1).V_inf_disc = V_inf_disc;
        traj.flybys(i-1).delta_req  = delta_req;
        traj.flybys(i-1).delta_max  = delta_max;
        traj.flybys(i-1).h          = h_used;
        traj.flybys(i-1).feasible   = feasible;

        if ~feasible
            traj.violations{end+1} = sprintf( ...
                'Flyby %d (%s): deflection infeasible (req %.3f > max %.3f rad)', ...
                i - 1, cur_body.name, delta_req, delta_max);
            traj.valid = false;
        end

        % Record arc i
        traj.arcs(i).t_start = cur.t;
        traj.arcs(i).t_end   = t_next;
        traj.arcs(i).r_start = cur.r;
        traj.arcs(i).v_start = v_dep;
        traj.arcs(i).r_end   = r_b;
        traj.arcs(i).v_end   = v_arr;

        % Record flyby i (incoming)
        V_inf_in_i = norm(v_arr - v_b);
        traj.flybys(i).body_id       = sequence(i).body_id;
        traj.flybys(i).t             = t_next;
        traj.flybys(i).r_body        = r_b;
        traj.flybys(i).r_unit        = r_b / norm(r_b);
        traj.flybys(i).V_inf_in      = V_inf_in_i;
        traj.flybys(i).V_inf         = V_inf_in_i;
        traj.flybys(i).is_scientific = sequence(i).is_scientific;

        % Advance state
        cur.t       = t_next;
        cur.r       = r_b;
        cur.v_sc_in = v_arr;
        cur.v_body  = v_b;
        cur.bid     = sequence(i).body_id;
    end

    % Last flyby has no outgoing arc
    traj.flybys(n).V_inf_out  = NaN;
    traj.flybys(n).V_inf_disc = 0;
    traj.flybys(n).delta_req  = NaN;
    traj.flybys(n).delta_max  = NaN;
    traj.flybys(n).h          = NaN;
    traj.flybys(n).feasible   = true;
end


function body = get_body(bodies, body_id)
    idx = find([bodies.id] == body_id, 1);
    if isempty(idx), error('body ID %d not found', body_id); end
    body = bodies(idx);
end