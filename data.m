function planets = data()
% DATA Organizes the Mythara system parameters into a struct array.
%
% Output:
%   planets - 1x9 struct array with fields:
%     .id     [-]        Body ID code
%     .name   [string]   Body name
%     .mu     [km^3/s^2] Gravitational parameter
%     .radius [km]       Body radius
%     .a      [km]       Semi-major axis
%     .e      [-]        Eccentricity
%     .i      [deg]      Inclination
%     .Omega  [deg]      Longitude of the ascending node
%     .omega  [deg]      Argument of periapsis
%     .M0     [deg]      Mean anomaly at t = 0
%     .weight [-]        Scientific weight

%% =========================================================
%  SYSTEM DATA TABLE
% ==========================================================
Data = { ...
    0,    "Mythara",  139348062043.343, 0,          0,                0,     0,      0,       0,       0,       0;
    4,    "Cindrel",  284441.708,       5498.8,     439627001.911,    0.05,  12,     95.497,  18.923,  121.720, 3;
    1000, "Nyxar",    0,                0,          596325410.852,    0.077, 10.591, 80.301,  73.809,  154.607, 5;
    5,    "Aurelios", 49322760.294,     63476.200,  1119105767.218,   0.07,  0,      220.319, 116.863, 64.820,  7;
    6,    "Tharos",   120377125.895,    63661.400,  2138564173.385,   0.119, 0.400,  173.526, 333.322, 310.972, 10;
    7,    "Glacior",  6341816.256,      23865.300,  2622318885.763,   0.150, 5,      209.17,  16.367,  199.109, 15;
    8,    "Ashkara",  6598433.391,      13531.400,  5115499188.587,   0.095, 15,     33.723,  107.462, 158.153, 20;
    9,    "Varuun",   66346648.135,     109471.200, 10048973262.572,  0.100, 175,    161.693, 318,     280.461, 35;
    10,   "Xerion",   3411912.397,      12993.800,  15955016885.357,  0.345, 40,     341.693, 30,      133.427, 50};

%% =========================================================
%  1. STRUCT CONSTRUCTION
% ==========================================================
% Preallocate struct array for memory efficiency
planets(9) = struct();

for k = 1:9
    planets(k).id     = Data{k, 1};
    planets(k).name   = Data{k, 2};
    planets(k).mu     = Data{k, 3};
    planets(k).radius = Data{k, 4};
    planets(k).a      = Data{k, 5};
    planets(k).e      = Data{k, 6};
    planets(k).i      = Data{k, 7};
    planets(k).Omega  = Data{k, 8};
    planets(k).omega  = Data{k, 9};
    planets(k).M0     = Data{k, 10};
    planets(k).weight = Data{k, 11};
end

end