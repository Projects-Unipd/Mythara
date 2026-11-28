function top_sequences = sequence_search(t0, vx0_guess, bodies, mu_star, opts)
% SEQUENCE_SEARCH Builds feasible flyby sequences via pruned tree search.
%
% Starts with a hyperbolic initial arc to Xerion (outermost body), then
% expands the tree of subsequent flybys. For each candidate next body and
% transfer time, uses Lambert targeting and checks gravity-assist
% feasibility (V_inf conservation + deflection limit + altitude bounds).
% Infeasible arcs are discarded automatically.
%
% Input:
%   t0          - initial time [s]
%   vx0_guess   - initial guess for interstellar X-velocity [km/s]
%   bodies      - struct array from load_bodies
%   mu_star     - Mythara GM [km^3/s^2]
%   opts        - options struct (all optional):
%                   .max_flybys   total flybys (default 12)
%                   .top_k        branches kept per level (default 12)
%                   .t_xerion     arrival time at Xerion [s] (default 50 yr)
%                   .dt_min_yr    min transfer time [yr] (default 1)
%                   .dt_max_yr    max transfer time [yr] (default 40)
%                   .n_time_scan  time samples per arc (default 60)
%                   .vinf_tol     V_inf match tolerance [km/s] (default 0.5)
%
% Output:
%   top_sequences - struct array of best sequences, each with:
%                     .sequence   flyby struct array
%                     .score_est  estimated score
%                     .t0, .vx0   initial conditions

    YEAR = 365.25 * 86400;

    if nargin < 5, opts = struct(); end
    if ~isfield(opts, 'max_flybys'),  opts.max_flybys  = 12;        end
    if ~isfield(opts, 'top_k'),       opts.top_k       = 12;        end
    if ~isfield(opts, 't_xerion'),    opts.t_xerion    = 50 * YEAR; end
    if ~isfield(opts, 'dt_min_yr'),   opts.dt_min_yr   = 1;         end
    if ~isfield(opts, 'dt_max_yr'),   opts.dt_max_yr   = 40;        end
    if ~isfield(opts, 'n_time_scan'), opts.n_time_scan = 60;        end
    if ~isfield(opts, 'vinf_tol'),    opts.vinf_tol    = 0.5;       end

    XERION_ID = 10;
    t_max     = 300 * YEAR;

    % --------------------------------------------------------------------
    % ROOT: initial hyperbolic arc to Xerion
    % --------------------------------------------------------------------
    xerion = get_body(bodies, XERION_ID);
    [~, ~, v_arr_xer, vx0_sol, flag] = initial_arc( ...
        vx0_guess, t0, opts.t_xerion, xerion, bodies, mu_star);

    if ~flag
        error('sequence_search: initial arc to Xerion failed.');
    end

    [r_xer, v_xer] = body_state(xerion, opts.t_xerion, mu_star);
    V_inf_xer = norm(v_arr_xer - v_xer);

    % First flyby event (Xerion)
    ev1.body_id       = XERION_ID;
    ev1.t_flyby_sec   = opts.t_xerion;
    ev1.h             = xerion.radius * 5;   % nominal, refined later
    ev1.phi           = 0;
    ev1.is_scientific = true;
    ev1.V_inf         = V_inf_xer;

    % Root node
    root.t_now       = opts.t_xerion;
    root.r_now       = r_xer;
    root.v_sc_in     = v_arr_xer;            % heliocentric velocity arriving at Xerion
    root.v_body      = v_xer;
    root.body_id     = XERION_ID;
    root.V_inf_in    = V_inf_xer;
    root.sequence    = ev1;
    root.score_est   = score_flyby(xerion, V_inf_xer);
    root.fcount      = containers.Map('KeyType', 'double', 'ValueType', 'double');
    root.fcount(XERION_ID) = 1;

    active = {root};

    dt_grid = linspace(opts.dt_min_yr, opts.dt_max_yr, opts.n_time_scan) * YEAR;
    all_ids = [bodies.id];

    fprintf('Sequence search: Xerion arrival at %.1f yr, V_inf=%.3f km/s\n', ...
        opts.t_xerion / YEAR, V_inf_xer);

    % --------------------------------------------------------------------
    % Expand tree level by level
    % --------------------------------------------------------------------
    for depth = 2:opts.max_flybys
        next_nodes = {};

        for ni = 1:numel(active)
            node = active{ni};

            for bid = all_ids
                body = get_body(bodies, bid);

                % N_k <= 13 cap
                if isKey(node.fcount, bid) && node.fcount(bid) >= 13
                    continue;
                end

                % Scan transfer times, detect V_inf conservation crossings
                prev_diff = NaN;
                prev_t    = NaN;

                for t_next = node.t_now + dt_grid
                    if t_next > t_max, break; end

                    % Same-body consecutive constraint
                    if bid == node.body_id
                        T_orb = 2 * pi * sqrt(body.a^3 / mu_star);
                        if (t_next - node.t_now) < T_orb / 3, continue; end
                    end

                    [r_b, ~] = body_state(body, t_next, mu_star);

                    [v_dep, ~, lflag] = lambert( ...
                        node.r_now, r_b, t_next - node.t_now, mu_star, 'pro');
                    if ~lflag, continue; end

                    % V_inf out of current flyby (relative to current body)
                    V_inf_out_cur = norm(v_dep - node.v_body);
                    diff = V_inf_out_cur - node.V_inf_in;

                    % Detect sign change -> V_inf conservation satisfied
                    if ~isnan(prev_diff) && diff * prev_diff < 0
                        % Refine with bisection between prev_t and t_next
                        t_sol = refine_vinf_time(node, body, prev_t, t_next, mu_star);
                        if isnan(t_sol)
                            prev_diff = diff;
                            prev_t    = t_next;
                            continue;
                        end

                        new_node = try_make_node(node, body, bid, t_sol, ...
                            bodies, mu_star, opts);
                        if ~isempty(new_node)
                            next_nodes{end+1} = new_node; %#ok<AGROW>
                        end
                    end

                    prev_diff = diff;
                    prev_t    = t_next;
                end
            end
        end

        if isempty(next_nodes), break; end

        % Prune: keep top-K by score
        scores = cellfun(@(n) n.score_est, next_nodes);
        [~, order] = sort(scores, 'descend');
        keep   = order(1:min(opts.top_k, numel(order)));
        active = next_nodes(keep);

        fprintf('  Depth %2d: %d feasible nodes (best score %.1f)\n', ...
            depth, numel(next_nodes), active{1}.score_est);
    end

    % --------------------------------------------------------------------
    % Collect results
    % --------------------------------------------------------------------
    scores = cellfun(@(n) n.score_est, active);
    [~, order] = sort(scores, 'descend');

    top_sequences = struct([]);
    for k = 1:numel(order)
        nd = active{order(k)};
        top_sequences(k).sequence  = nd.sequence;
        top_sequences(k).score_est = nd.score_est;
        top_sequences(k).t0        = t0;
        top_sequences(k).vx0       = vx0_sol;
    end
end


% ========================================================================
% Build a new node if the gravity-assist at the current flyby is feasible
% ========================================================================
function new_node = try_make_node(node, body, bid, t_next, bodies, mu_star, opts)

    new_node = [];

    [r_b, v_b] = body_state(body, t_next, mu_star);
    [v_dep, v_arr_lam, lflag] = lambert(node.r_now, r_b, ...
        t_next - node.t_now, mu_star, 'pro');
    if ~lflag, return; end

    % V_inf vectors at the current flyby body
    Vinf_in_vec  = node.v_sc_in - node.v_body;
    Vinf_out_vec = v_dep - node.v_body;

    Vin  = norm(Vinf_in_vec);
    Vout = norm(Vinf_out_vec);

    % Conservation check
    if abs(Vin - Vout) > opts.vinf_tol, return; end

    % Deflection angle required
    cosang    = dot(Vinf_in_vec, Vinf_out_vec) / (Vin * Vout);
    cosang    = max(-1, min(1, cosang));
    delta_req = acos(cosang);

    % Current flyby body (the one we are leaving): check deflection limit
    cur_body = get_body(bodies, node.body_id);
    if cur_body.mu == 0
        % Nyxar: massless, requires V_inf continuous in direction too
        if delta_req > 1e-3, return; end  % no deflection allowed
    else
        % Max deflection at min altitude (closest approach)
        r_p_min      = 1.1 * cur_body.radius;   % h = 0.1 R
        sin_half_max = 1 / (1 + r_p_min * Vin^2 / cur_body.mu);
        delta_max    = 2 * asin(sin_half_max);
        if delta_req > delta_max, return; end

        % Solve required r_p from deflection: sin(delta/2) = 1 / (1 + rp*V^2/mu)
        sin_half = sin(delta_req / 2);
        if sin_half < 1e-12, return; end
        r_p_req = (1 / sin_half - 1) * cur_body.mu / Vin^2;
        h_req   = r_p_req - cur_body.radius;
        if h_req < 0.1 * cur_body.radius || h_req > 100 * cur_body.radius
            return;
        end
    end

    % Feasible: build node
    V_inf_new = norm(v_arr_lam - v_b);   % V_inf arriving at next body

    ev.body_id       = bid;
    ev.t_flyby_sec   = t_next;
    ev.h             = body.radius * 5;  % nominal for next flyby
    ev.phi           = 0;
    ev.is_scientific = true;
    ev.V_inf         = V_inf_new;

    new_node                 = node;
    new_node.t_now           = t_next;
    new_node.r_now           = r_b;
    new_node.v_sc_in         = v_arr_lam;
    new_node.v_body          = v_b;
    new_node.body_id         = bid;
    new_node.V_inf_in        = V_inf_new;
    new_node.sequence(end+1) = ev;
    new_node.score_est       = node.score_est + score_flyby(body, V_inf_new);

    new_node.fcount = containers.Map(node.fcount.keys, node.fcount.values);
    if isKey(new_node.fcount, bid)
        new_node.fcount(bid) = new_node.fcount(bid) + 1;
    else
        new_node.fcount(bid) = 1;
    end
end


% ========================================================================
% Refine transfer time where V_inf conservation holds (bisection)
% ========================================================================
function t_sol = refine_vinf_time(node, body, t_lo, t_hi, mu_star)
    t_sol = NaN;

    d_lo = vinf_diff(node, body, t_lo, mu_star);
    for it = 1:40
        t_mid = (t_lo + t_hi) / 2;
        d_mid = vinf_diff(node, body, t_mid, mu_star);
        if ~isfinite(d_mid), return; end
        if abs(d_mid) < 1e-4
            t_sol = t_mid;
            return;
        end
        if d_mid * d_lo > 0
            t_lo = t_mid;
            d_lo = d_mid;
        else
            t_hi = t_mid;
        end
    end
    t_sol = (t_lo + t_hi) / 2;
end


function d = vinf_diff(node, body, t_next, mu_star)
    d = NaN;
    [r_b, ~] = body_state(body, t_next, mu_star);
    [v_dep, ~, lflag] = lambert(node.r_now, r_b, t_next - node.t_now, mu_star, 'pro');
    if ~lflag, return; end
    V_inf_out = norm(v_dep - node.v_body);
    d = V_inf_out - node.V_inf_in;
end


% ========================================================================
% Estimate score contribution of a single flyby (S = 1 assumption)
% ========================================================================
function sc = score_flyby(body, V_inf)
    F  = 0.2 + exp(-V_inf / 13) / (1 + exp(-5 * (V_inf - 1.5)));
    sc = body.weight * 1.0 * F;   % S = 1 estimate
end


function body = get_body(bodies, body_id)
    idx  = find([bodies.id] == body_id, 1);
    body = bodies(idx);
end