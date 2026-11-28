function [sol, J_opt, exitflag, traj_opt] = optimize_trajectory(candidate, bodies, mu_star)
% OPTIMIZE_TRAJECTORY Closes V_inf discontinuities to make a tour physical.
%
% Takes a candidate sequence (topology + nominal times) and finds the
% timing (t0, vx0, flyby times) that makes the trajectory physically exact:
% V_inf magnitude is continuous at every flyby (equality constraints) and
% every deflection is within limits (inequality constraints). The objective
% maximizes J. No artificial velocity corrections are introduced - infeasible
% timings are rejected by the constraints, not patched.
%
% Input:
%   candidate - struct with fields:
%                 .sequence  flyby struct array (sequence(1) = Xerion)
%                 .t0        initial time [s]
%                 .vx0       initial X-velocity guess [km/s]
%   bodies    - struct array from load_bodies
%   mu_star   - Mythara GM [km^3/s^2]
%
% Output:
%   sol       - struct: .t0, .vx0, .t_flyby [s] (optimized)
%   J_opt     - achieved objective J
%   exitflag  - fmincon exit flag
%   traj_opt  - targeted trajectory at the optimum

    YEAR = 365.25 * 86400;
    seq  = candidate.sequence;
    n    = numel(seq);

    % --------------------------------------------------------------------
    % Decision vector (scaled for conditioning):
    %   x = [vx0 (km/s), t0 (yr), t_1 (yr), ..., t_n (yr)]
    % Times are kept in years inside fmincon so all variables are O(1..300)
    % and converted to seconds only when building the trajectory.
    % --------------------------------------------------------------------
    t_flyby0_yr = [seq.t_flyby_sec] / YEAR;

    x0 = [candidate.vx0; candidate.t0 / YEAR; t_flyby0_yr(:)];

    % Variable bounds (times in years)
    lb = [0.1;  0;    zeros(n, 1)];
    ub = [60;   300;  300 * ones(n, 1)];

    % --------------------------------------------------------------------
    % Linear inequality: chronological ordering t0 < t_1 < ... < t_n
    % --------------------------------------------------------------------
    dt_min_yr = 0.1;
    A = [];
    b = [];
    row = zeros(1, 2 + n);
    row(2) = 1;
    row(3) = -1;
    A = [A; row];
    b = [b; -dt_min_yr];

    for k = 1:(n - 1)
        row = zeros(1, 2 + n);
        row(2 + k)     =  1;
        row(2 + k + 1) = -1;
        A = [A; row];         %#ok<AGROW>
        b = [b; -dt_min_yr];  %#ok<AGROW>
    end

    % --------------------------------------------------------------------
    % NLP optimization (fmincon)
    % --------------------------------------------------------------------
    objfun = @(x) obj_negJ(x, seq, bodies, mu_star);
    confun = @(x) constraints(x, seq, bodies, mu_star);

    fmopts = optimoptions('fmincon', ...
        'Algorithm',                'sqp', ...
        'Display',                  'iter', ...
        'MaxFunctionEvaluations',   20000, ...
        'MaxIterations',            400, ...
        'ConstraintTolerance',      1e-7, ...
        'OptimalityTolerance',      1e-8, ...
        'StepTolerance',            1e-12, ...
        'FiniteDifferenceStepSize', 1e-6, ...
        'FiniteDifferenceType',     'central');

    [x_opt, fval, exitflag] = fmincon(objfun, x0, A, b, [], [], lb, ub, ...
        confun, fmopts);

    J_opt = -fval;

    % Reconstruct solution (convert times back to seconds)
    sol.vx0     = x_opt(1);
    sol.t0      = x_opt(2) * YEAR;
    sol.t_flyby = x_opt(3:end) * YEAR;

    seq_opt = seq;
    for k = 1:n
        seq_opt(k).t_flyby_sec = x_opt(2 + k) * YEAR;
    end
    traj_opt = compute_trajectory_targeted(sol.t0, sol.vx0, seq_opt, bodies, mu_star);

    fprintf('\noptimize_trajectory: J=%.3f  exitflag=%d  total_disc=%.2e km/s\n', ...
        J_opt, exitflag, traj_opt.total_disc);
end


% ========================================================================
% Objective: -J
% ========================================================================
function negJ = obj_negJ(x, seq, bodies, mu_star)
    [J, ~, ok] = eval_traj(x, seq, bodies, mu_star);
    if ~ok
        negJ = 0;   % infeasible build -> zero score (constraints handle rejection)
    else
        negJ = -J;
    end
end


% ========================================================================
% Nonlinear constraints
%   ceq : V_inf discontinuity at each flyby = 0 (physical continuity)
%   c   : deflection_req - deflection_max <= 0 ; total time <= 300 yr
% ========================================================================
function [c, ceq] = constraints(x, seq, bodies, mu_star)
    [~, traj, ok] = eval_traj(x, seq, bodies, mu_star);

    n = numel(seq);

    if ~ok || ~isfield(traj, 'flybys') || numel(traj.flybys) < n
        % Build failed: return large violations to push fmincon away
        c   = 1e6 * ones(n, 1);
        ceq = 1e6 * ones(n - 1, 1);
        return;
    end

    % Equality: V_inf magnitude continuity at flybys 1..n-1
    ceq = zeros(n - 1, 1);
    for i = 1:(n - 1)
        ceq(i) = traj.flybys(i).V_inf_disc;   % |V_out| - |V_in| = 0
    end

    % Inequality: deflection feasibility at flybys 1..n-1
    c = zeros(n - 1, 1);
    for i = 1:(n - 1)
        dr = traj.flybys(i).delta_req;
        dm = traj.flybys(i).delta_max;
        if isnan(dr) || isnan(dm)
            c(i) = 1e3;       % infeasible
        else
            c(i) = dr - dm;   % <= 0 required
        end
    end

    % Total mission time <= 300 yr (x is in years)
    t_end_yr = x(2 + n);
    c(end + 1) = t_end_yr - 300;
end


% ========================================================================
% Build targeted trajectory from decision vector, return J and traj
% ========================================================================
function [J, traj, ok] = eval_traj(x, seq, bodies, mu_star)
    J = 0; traj = struct(); ok = false;
    YEAR = 365.25 * 86400;

    n   = numel(seq);
    vx0 = x(1);
    t0  = x(2) * YEAR;        % yr -> s

    seq_x = seq;
    for k = 1:n
        seq_x(k).t_flyby_sec = x(2 + k) * YEAR;   % yr -> s
    end

    try
        traj = compute_trajectory_targeted(t0, vx0, seq_x, bodies, mu_star);
    catch
        return;
    end

    if ~isfield(traj, 'flybys') || numel(traj.flybys) < n
        return;
    end

    J  = scoring_targeted(traj, bodies, mu_star);
    ok = true;
end


% ========================================================================
% Scoring on a targeted trajectory (uses V_inf_in for each flyby)
% ========================================================================
function J = scoring_targeted(traj, ~, ~)
    ids_ref = [4, 1000, 5, 6, 7, 8, 9, 10];
    w_ref   = [3,    5, 7, 10, 15, 20, 35, 50];

    fb_all = traj.flybys;
    sci = fb_all([fb_all.is_scientific]);
    if isempty(sci), J = 0; return; end

    visited = unique([sci.body_id]);
    req = [4, 5, 6, 7, 8, 9, 10, 1000];
    if all(ismember(req, visited)), b = 1.2; else, b = 1.0; end

    Jsum = 0;
    for k = unique([sci.body_id])
        w      = w_ref(ids_ref == k);
        fbk    = sci([sci.body_id] == k);
        Nk     = min(numel(fbk), 13);
        r_prev = [];
        bsum   = 0;

        for i = 1:Nk
            ru = fbk(i).r_unit;
            if isempty(r_prev)
                S = 1.0;
            else
                dots = max(-1, min(1, ru' * r_prev));
                ang  = acosd(dots);
                S    = 0.1 + 0.9 / (1 + 10 * sum(exp(-(ang.^2) / 50)));
            end
            V    = fbk(i).V_inf;
            F    = 0.2 + exp(-V / 13) / (1 + exp(-5 * (V - 1.5)));
            bsum = bsum + S * F;
            r_prev = [r_prev, ru]; %#ok<AGROW>
        end
        Jsum = Jsum + w * bsum;
    end
    J = b * Jsum;
end