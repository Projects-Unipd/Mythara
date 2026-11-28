function genera_csv_finale(soluzione, output_filename)
% GENERA_CSV_FINALE Standalone trajectory exporter for GTOC13 format.
% Reconstructs the conic arcs and writes the 12-column CSV using
% KM_solver.m, lambert.m, and data.m.
%
% Input:
%   soluzione       - solution struct (either hybrid format with .legs or
%                     fmincon format from main.m with .traj)
%   output_filename - path of the output CSV file

    fprintf('Extracting data from solution struct...\n');

    %% 1. Extract sequence and epochs from solution struct
    if isfield(soluzione, 'legs')
        % Hybrid format
        seq = soluzione.sequence;
        N   = length(seq);
        t0_sec = soluzione.legs{1}.t_depart_abs_days * 86400;
        t_flyby_sec   = zeros(1, N);
        paths_lambert = zeros(1, N - 1);

        for k = 1:N
            t_flyby_sec(k) = soluzione.legs{k}.t_arrival_abs_days * 86400;
            if k < N
                paths_lambert(k) = round(soluzione.legs{k + 1}.flyby.side);
            end
        end
        r0 = [-200 * 149597870.691; 0; 0];  % column vector [km]

    elseif isfield(soluzione, 'traj')
        % fmincon format (from main.m)
        seq = [soluzione.sequence.body_id];
        N   = length(seq);
        t0_sec      = soluzione.sol.t0;
        t_flyby_sec = [soluzione.traj.flybys.t];
        r0          = soluzione.traj.r0(:); % force column vector

        if isfield(soluzione.sol, 'Lambert_dir')
            paths_lambert = soluzione.sol.Lambert_dir;
        else
            paths_lambert = zeros(1, N - 1); % default: prograde
        end
    else
        error('Unrecognized solution struct format.');
    end

    %% 2. Load planetary data and compute ephemerides at flyby epochs
    planets = data();
    muSun   = planets(1).mu;

    r_p = zeros(3, N);
    v_p = zeros(3, N);

    for k = 1:N
        pid = seq(k);
        % Handle both 'id' and 'Id_code' field names in data.m
        idx = find([planets.id] == pid, 1);
        if isempty(idx)
            idx = find([planets.Id_code] == pid, 1);
        end

        st = KM_solver(t_flyby_sec(k), planets(idx));
        r_p(:, k) = st(1:3);  % [X; Y; Z]
        v_p(:, k) = st(4:6);  % [Vx; Vy; Vz]
    end

    %% 3. Solve Lambert arcs
    V_arr = zeros(3, N);  % heliocentric arrival velocities at each body
    V_dep = zeros(3, N);  % heliocentric departure velocities from each body

    % Leg 0: deep-space entry to first body
    dt0 = t_flyby_sec(1) - t0_sec;
    [v0_dep, v1_arr, ~] = lambert(r0(:), r_p(:, 1), dt0, muSun, 'pro');
    V_arr(:, 1) = v1_arr(:);

    % Intermediate legs: body-to-body transfers
    for k = 1:(N - 1)
        dt = t_flyby_sec(k + 1) - t_flyby_sec(k);

        branch = 'pro';
        if paths_lambert(k) == 1
            branch = 'retro';
        end

        [vd, va, ~] = lambert(r_p(:, k), r_p(:, k + 1), dt, muSun, branch);
        V_dep(:, k)     = vd(:);
        V_arr(:, k + 1) = va(:);
    end

    %% 4. Write GTOC13 CSV file
    fid = fopen(output_filename, 'w');
    if fid == -1
        error('Could not create output file: %s', output_filename);
    end

    fprintf(fid, '# GTOC13 Trajectory Solution\n');
    fprintf(fid, '# Sequence: [%s]\n', num2str(seq));
    fprintf(fid, '# body_id, flag, epoch_sec, px, py, pz, vx, vy, vz, cx, cy, cz\n');

    % Arc 0: deep-space departure and arrival at first body
    write_row(fid, 0, 0, t0_sec,         r0,        v0_dep,      [0; 0; 0]);
    write_row(fid, 0, 0, t_flyby_sec(1), r_p(:, 1), V_arr(:, 1), [0; 0; 0]);

    for k = 1:N
        % Flyby incoming asymptote (SOI entry)
        vinf_in = V_arr(:, k) - v_p(:, k);
        write_row(fid, seq(k), 1, t_flyby_sec(k), r_p(:, k), V_arr(:, k), vinf_in);

        if k < N
            % Flyby outgoing asymptote (SOI exit)
            vinf_out = V_dep(:, k) - v_p(:, k);
            write_row(fid, seq(k), 1, t_flyby_sec(k), r_p(:, k), V_dep(:, k), vinf_out);

            % Conic arc k: departure toward next body
            write_row(fid, 0, 0, t_flyby_sec(k),     r_p(:, k),     V_dep(:, k),     [0; 0; 0]);
            % Conic arc k: arrival at next body
            write_row(fid, 0, 0, t_flyby_sec(k + 1), r_p(:, k + 1), V_arr(:, k + 1), [0; 0; 0]);
        end
    end

    fclose(fid);
    fprintf('\n=> Done. CSV exported to: %s\n', output_filename);
end


% Helper to write a formatted 12-column row
function write_row(fid, id, flag, t, r, v, c)
    fprintf(fid, '%d, %d, %.15e, %.15e, %.15e, %.15e, %.15e, %.15e, %.15e, %.15e, %.15e, %.15e\n', ...
        id, flag, t, r(1), r(2), r(3), v(1), v(2), v(3), c(1), c(2), c(3));
end