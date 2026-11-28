function Q = rot_matrix(angle_deg, axis)
% ROT_MATRIX Rotation matrix around a coordinate axis.
%
% Input:
%   angle_deg - rotation angle [deg]
%   axis      - rotation axis: 1 (X-axis) or 3 (Z-axis)
%
% Output:
%   Q         - 3x3 rotation matrix

switch axis
    case 1
        Q = R1(angle_deg);
    case 3
        Q = R3(angle_deg);
    otherwise
        error('rot_matrix: axis must be 1 or 3. Got %d.', axis);
end

end

% ---- local functions (visible only inside this file) --------------------

function Q = R1(angle_deg)
% Rotation matrix around X-axis by angle_deg degrees.
c = cosd(angle_deg);   % cosd/sind work in degrees natively -> no deg2rad needed
s = sind(angle_deg);
Q = [1,  0,  0;
    0,  c, -s;
    0,  s,  c];
end

function Q = R3(angle_deg)
% Rotation matrix around Z-axis by angle_deg degrees.
c = cosd(angle_deg);
s = sind(angle_deg);
Q = [ c, -s,  0;
    s,  c,  0;
    0,  0,  1];
end