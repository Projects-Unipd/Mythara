%% MYTHARA GRAND TOUR - MAIN
%
% Pipeline:
%   0. Load system ephemeris and physical parameters
%   1. Beam search over Xerion arrival windows to find candidate topologies
%   2. NLP optimization (fmincon) of top candidates to enforce V_inf continuity
%   3. Filter physically feasible tours (total_disc < DISC_TOL) and report best

clc; clear; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));

% Physical constants and tolerances
MU_STAR  = 139348062043.343;  % [km^3/s^2] central star gravitational parameter
AU       = 149597870.691;     % [km]
YEAR     = 365.25 * 86400;    % [s]
DISC_TOL = 1e-6;              % [km/s] max V_inf discontinuity for a physical tour

%% PHASE 0: Load system data
fprintf('=== PHASE 0: Loading system data ===\n');
bodies = load_bodies('data/MytharaSystemData.csv');
fprintf('Loaded %d bodies.\n', numel(bodies));

%% PHASE 1: Beam search over arrival windows
fprintf('\n=== PHASE 1: Beam search ===\n');

opts = struct();
opts.t_xer_min_yr  = 20;     % 15 
opts.t_xer_max_yr  = 50;     % 60 
opts.t_xer_step_yr = 5;
opts.vx0_guess     = 10;      % [km/s]
opts.max_flybys    = 80;
opts.top_k         = 60;
opts.n_time_scan   = 70;
opts.vinf_tol      = 1.0;     % [km/s]
opts.dt_max_yr     = 80;
opts.keep_total    = 40;

all_seq = search_all_windows(bodies, MU_STAR, opts);
if isempty(all_seq)
    error('No feasible sequences found.');
end

%% PHASE 2: Trajectory optimization
fprintf('\n=== PHASE 2: Optimization of top candidates ===\n');

n_try   = min(10, numel(all_seq));
results = struct([]);

for ic = 1:n_try
    cand = all_seq(ic);
    fprintf('\n-- Candidate %d/%d: %s --\n', ic, n_try, ...
        mat2str([cand.sequence.body_id]));

    try
        [sol, J_opt, flag, traj_opt] = optimize_trajectory(cand, bodies, MU_STAR);
    catch err
        fprintf('  Optimization crashed: %s\n', err.message);
        continue;
    end

    % Discard non-converged solutions (violated flyby/velocity constraints)
    if flag <= 0
        fprintf('  [!] fmincon failed to converge (exitflag = %d). Discarding.\n', flag);
        continue;
    end

    is_physical = (traj_opt.total_disc < DISC_TOL) && traj_opt.valid;
    fprintf('  J = %.2f | total_disc = %.3e km/s | physical = %d\n', ...
        J_opt, traj_opt.total_disc, is_physical);

    r.cand_idx   = ic;
    r.sol        = sol;
    r.J          = J_opt;
    r.traj       = traj_opt;
    r.sequence   = cand.sequence;
    r.physical   = is_physical;
    r.total_disc = traj_opt.total_disc;

    if isempty(results)
        results = r;
    else
        results(end+1) = r; 
    end
end

%% PHASE 3: Select and report best solution
fprintf('\n=== PHASE 3: Best physical solution ===\n');

if isempty(results)
    fprintf('\nNone of the %d tested sequences converged to a feasible orbit.\n', n_try);
    fprintf('Try increasing n_try (e.g. 30-50) in Phase 2 to explore more topologies.\n');
    return;
end

phys = results([results.physical]);

if isempty(phys)
    fprintf('No physically exact tour found among converged candidates.\n');
    fprintf('Showing closest solution (minimum V_inf discontinuity):\n');
    [~, ord] = sort([results.total_disc], 'ascend');
    best = results(ord(1));
else
    [~, ord] = sort([phys.J], 'descend');
    best = phys(ord(1));
end

traj = best.traj;
sol  = best.sol;

fprintf('\n--- BEST SOLUTION ---\n');
fprintf('J                = %.3f\n', best.J);
fprintf('Physical (exact) = %d  (total_disc = %.3e km/s)\n', ...
    best.physical, best.total_disc);
fprintf('Sequence (%d flybys): %s\n', numel(best.sequence), ...
    mat2str([best.sequence.body_id]));
fprintf('t0  = %.4f yr\n', sol.t0 / YEAR);
fprintf('vx0 = %.4f km/s\n', sol.vx0);
fprintf('r0  = [%.2f, %.2f, %.2f] AU\n', traj.r0 / AU);

fprintf('\nFlyby summary:\n');
fprintf('  %-4s %-10s %8s %8s %10s %6s\n', 'idx', 'body', 't[yr]', 'V_inf', 'h[R]', 'feas');
for k = 1:numel(traj.flybys)
    fb   = traj.flybys(k);
    body = bodies([bodies.id] == fb.body_id);
    hR   = fb.h / body.radius;
    if isnan(hR), hR = 0; end

    fprintf('  %-4d %-10s %8.2f %8.4f %10.2f %6d\n', ...
        k, body.name, fb.t / YEAR, fb.V_inf, hR, fb.feasible);
end

fprintf('\n=> Done. Export the solution if physical = 1.\n');