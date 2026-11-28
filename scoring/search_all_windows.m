function all_sequences = search_all_windows(bodies, mu_star, opts)
% SEARCH_ALL_WINDOWS Runs sequence_search over multiple Xerion arrival times.
%
% Sweeps the Xerion arrival time (hence the arrival V_inf), runs the tree
% search for each window, and collects all sequences found. Different V_inf
% values at Xerion open different feasible downstream arcs, increasing the
% diversity of candidate tours.
%
% Input:
%   bodies   - struct array from load_bodies
%   mu_star  - Mythara GM [km^3/s^2]
%   opts     - options struct (all optional):
%                .t_xer_min_yr  min Xerion arrival [yr] (default 15)
%                .t_xer_max_yr  max Xerion arrival [yr] (default 80)
%                .t_xer_step_yr step in Xerion arrival [yr] (default 5)
%                .vx0_guess     initial guess for vx0 [km/s] (default 15)
%                .max_flybys    passed to sequence_search (default 10)
%                .top_k         passed to sequence_search (default 15)
%                .n_time_scan   passed to sequence_search (default 60)
%                .vinf_tol      passed to sequence_search (default 1.0)
%                .dt_max_yr     passed to sequence_search (default 50)
%                .keep_total    total sequences to keep globally (default 30)
%
% Output:
%   all_sequences - struct array of best sequences across all windows,
%                   sorted by score_est descending

YEAR = 365.25 * 86400;

if nargin < 3, opts = struct(); end
if ~isfield(opts, 't_xer_min_yr'),  opts.t_xer_min_yr  = 15;  end
if ~isfield(opts, 't_xer_max_yr'),  opts.t_xer_max_yr  = 80;  end
if ~isfield(opts, 't_xer_step_yr'), opts.t_xer_step_yr = 5;   end
if ~isfield(opts, 'vx0_guess'),     opts.vx0_guess     = 15;  end
if ~isfield(opts, 'max_flybys'),    opts.max_flybys    = 10;  end
if ~isfield(opts, 'top_k'),         opts.top_k         = 15;  end
if ~isfield(opts, 'n_time_scan'),   opts.n_time_scan   = 60;  end
if ~isfield(opts, 'vinf_tol'),      opts.vinf_tol      = 1.0; end
if ~isfield(opts, 'dt_max_yr'),     opts.dt_max_yr     = 50;  end
if ~isfield(opts, 'keep_total'),    opts.keep_total    = 30;  end

t_xer_vec = (opts.t_xer_min_yr : opts.t_xer_step_yr : opts.t_xer_max_yr) * YEAR;

collected = struct([]);

for iw = 1:numel(t_xer_vec)
    t_xer = t_xer_vec(iw);

    % Options for this window's search
    sopts.max_flybys  = opts.max_flybys;
    sopts.top_k       = opts.top_k;
    sopts.t_xerion    = t_xer;
    sopts.n_time_scan = opts.n_time_scan;
    sopts.vinf_tol    = opts.vinf_tol;
    sopts.dt_max_yr   = opts.dt_max_yr;

    fprintf('\n=== Window %d/%d: Xerion arrival %.0f yr ===\n', ...
        iw, numel(t_xer_vec), t_xer / YEAR);

    try
        seqs = sequence_search(0, opts.vx0_guess, bodies, mu_star, sopts);
    catch err
        fprintf('  Window failed: %s\n', err.message);
        continue;
    end

    % Tag each sequence with its window and append
    for k = 1:numel(seqs)
        seqs(k).t_xerion = t_xer;
    end

    if isempty(collected)
        collected = seqs;
    else
        collected = [collected, seqs]; %#ok<AGROW>
    end
end

if isempty(collected)
    all_sequences = struct([]);
    fprintf('\nNo feasible sequences found in any window.\n');
    return;
end

% Sort all by estimated score and keep top keep_total
[~, order] = sort([collected.score_est], 'descend');
n_keep = min(opts.keep_total, numel(order));
all_sequences = collected(order(1:n_keep));

fprintf('\n=== Global best %d sequences ===\n', n_keep);
for k = 1:min(10, n_keep)
    ids = [all_sequences(k).sequence.body_id];
    fprintf('  %2d: score=%.1f  t_xer=%.0f yr  bodies=%s\n', ...
        k, all_sequences(k).score_est, ...
        all_sequences(k).t_xerion / YEAR, mat2str(ids));
end
end