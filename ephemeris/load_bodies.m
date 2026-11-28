function bodies = load_bodies(csv_path)
% LOAD_BODIES Reads the Mythara system ephemeris CSV and returns a struct array.
%
% Input:
%   csv_path - path to MytharaSystemData.csv (string/char)
%
% Output:
%   bodies   - 1xN struct array, one element per body, with fields:
%                .id        - body ID (integer)
%                .name      - body name (char)
%                .mu        - gravitational parameter [km^3/s^2]
%                .radius    - body radius [km]
%                .a         - semi-major axis [km]
%                .e         - eccentricity [-]
%                .i         - inclination [deg]
%                .Omega     - longitude of ascending node [deg]
%                .omega     - argument of periapsis [deg]
%                .M0        - mean anomaly at t = 0 [deg]
%                .weight    - scientific weight w_k [-]
%                .massless  - true if body has no gravity (Nyxar)
%
% Example:
%   bodies = load_bodies('data/MytharaSystemData.csv');
%   disp(bodies(1).name)     % 'Cindrel'
%   disp(bodies(8).name)     % 'Xerion'

% --------------------------------------------------------------------
% Read the CSV (separator ';', header line starts with '#')
% --------------------------------------------------------------------
opts = detectImportOptions(csv_path, ...
    'Delimiter',     ';', ...
    'CommentStyle',  '#', ...
    'EmptyLineRule', 'skip');

% Read all columns as char first to avoid type-guessing issues
opts = setvartype(opts, opts.VariableNames, 'char');

raw = readtable(csv_path, opts);

% Remove completely empty rows (artifact of comment-skipping)
raw = rmmissing(raw, 'MinNumMissing', width(raw));

% --------------------------------------------------------------------
% Map table columns to struct fields
% Expected CSV column order:
%   1  Planet ID
%   2  Name
%   3  GM (km3/s2)
%   4  Radius (km)
%   5  Semi-Major Axis (km)
%   6  Eccentricity
%   7  Inclination (deg)
%   8  Longitude of the Ascending Node (deg)
%   9  Argument of Periapsis (deg)
%  10  Mean Anomaly at t=0 (deg)
%  11  Weight
% --------------------------------------------------------------------
n_bodies = height(raw);
bodies(n_bodies) = struct();   % preallocate struct array

for k = 1:n_bodies
    row = raw(k, :);

    bodies(k).id       = str2double(row{1, 1}{1});
    bodies(k).name     = strtrim(row{1, 2}{1});
    bodies(k).mu       = str2double(row{1, 3}{1});
    bodies(k).radius   = str2double(row{1, 4}{1});
    bodies(k).a        = str2double(row{1, 5}{1});
    bodies(k).e        = str2double(row{1, 6}{1});
    bodies(k).i        = str2double(row{1, 7}{1});
    bodies(k).Omega    = str2double(row{1, 8}{1});
    bodies(k).omega    = str2double(row{1, 9}{1});
    bodies(k).M0       = str2double(row{1, 10}{1});
    bodies(k).weight   = str2double(row{1, 11}{1});

    % Nyxar (ID 1000) has GM = 0 -> massless body
    bodies(k).massless = (bodies(k).mu == 0);
end

end