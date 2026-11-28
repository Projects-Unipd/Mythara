function [a, e, i_deg, Omega_deg, omega_deg, M_deg] = state_to_elements(r, v, mu_star)
% STATE_TO_ELEMENTS Converts Cartesian state [r, v] to orbital elements.
%
% Inverse of elements_to_state. Computes classical orbital elements
% from heliocentric position and velocity vectors.
%
% Input:
%   r         - heliocentric position vector [km], 3x1
%   v         - heliocentric velocity vector [km/s], 3x1
%   mu_star   - gravitational parameter of Mythara [km^3/s^2]
%
% Output:
%   a         - semi-major axis [km]
%   e         - eccentricity [-]
%   i_deg     - inclination [deg]
%   Omega_deg - longitude of ascending node [deg]
%   omega_deg - argument of periapsis [deg]
%   M_deg     - mean anomaly at current time [deg]

    % --------------------------------------------------------------------
    % Step 1: Ancillary vectors and scalars
    % --------------------------------------------------------------------
    r_mag = norm(r);
    v_mag = norm(v);

    % Angular momentum vector (perpendicular to orbital plane)
    h_vec = cross(r, v);          % [km^2/s]
    h_mag = norm(h_vec);

    % Node vector (points toward ascending node)
    K     = [0; 0; 1];            % Z-axis (ecliptic normal)
    N_vec = cross(K, h_vec);      % node vector
    N_mag = norm(N_vec);

    % Eccentricity vector (points toward periapsis)
    e_vec = (1 / mu_star) * ((v_mag^2 - mu_star / r_mag) * r - dot(r, v) * v);
    e_mag = norm(e_vec);          % eccentricity scalar

    % --------------------------------------------------------------------
    % Step 2: Semi-major axis from vis-viva
    %   E_mec = v^2/2 - mu/r = -mu/(2a)  ->  a = -mu/(2*E_mec)
    % --------------------------------------------------------------------
    E_mec = v_mag^2 / 2 - mu_star / r_mag;   % specific mechanical energy [km^2/s^2]
    a     = -mu_star / (2 * E_mec);

    % --------------------------------------------------------------------
    % Step 3: Inclination
    %   cos(i) = h_z / |h|
    % --------------------------------------------------------------------
    i_deg = acosd(h_vec(3) / h_mag);

    % --------------------------------------------------------------------
    % Step 4: Longitude of ascending node Omega
    %   cos(Omega) = N_x / |N|
    %   Quadrant: if N_y < 0 then Omega > 180 deg
    % --------------------------------------------------------------------
    if N_mag < 1e-10
        % Equatorial orbit: Omega undefined, set to 0 by convention
        Omega_deg = 0;
    else
        Omega_deg = mod(atan2d(N_vec(2), N_vec(1)), 360);
    end

    % --------------------------------------------------------------------
    % Step 5: Argument of periapsis omega
    %   cos(omega) = dot(N, e) / (|N|*|e|)
    %   Quadrant: if e_z < 0 then omega > 180 deg
    % --------------------------------------------------------------------
    if e_mag < 1e-10
        % Circular orbit: omega undefined, set to 0 by convention
        omega_deg = 0;
    elseif N_mag < 1e-10
        % Equatorial orbit: use ecliptic X-axis as reference
        omega_deg = acosd(e_vec(1) / e_mag);
        if e_vec(2) < 0
            omega_deg = 360 - omega_deg;
        end
    else
        omega_deg = acosd(dot(N_vec, e_vec) / (N_mag * e_mag));
        if e_vec(3) < 0
            omega_deg = 360 - omega_deg;
        end
    end

    % --------------------------------------------------------------------
    % Step 6: True anomaly nu, then eccentric anomaly E, then M
    %   cos(nu) = dot(e, r) / (|e|*|r|)
    %   Quadrant: if dot(r,v) < 0 then nu > 180 deg (approaching periapsis)
    % --------------------------------------------------------------------
    if e_mag < 1e-10
        % Circular orbit: measure nu from ascending node
        nu_deg = acosd(dot(N_vec, r) / (N_mag * r_mag));
        if dot(N_vec, v) > 0
            nu_deg = 360 - nu_deg;
        end
    else
        nu_deg = acosd(dot(e_vec, r) / (e_mag * r_mag));
        if dot(r, v) < 0
            nu_deg = 360 - nu_deg;
        end
    end

    % True anomaly -> eccentric anomaly
    nu_rad = deg2rad(nu_deg);
    E_rad  = 2 * atan2(sqrt(1 - e_mag) * sin(nu_rad / 2), ...
                       sqrt(1 + e_mag) * cos(nu_rad / 2));

    % Eccentric anomaly -> mean anomaly
    M_rad = E_rad - e_mag * sin(E_rad);
    M_deg = mod(rad2deg(M_rad), 360);

    % Return eccentricity scalar
    e = e_mag;

end