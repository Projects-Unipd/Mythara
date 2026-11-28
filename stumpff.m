function [C, S] = stumpff(z)
    % Calculate Stumpff functions C(z) e S(z)
    if z > 1e-6
        C = (1 - cos(sqrt(z))) / z;
        S = (sqrt(z) - sin(sqrt(z))) / (sqrt(z)^3);
    elseif z < -1e-6
        C = (cosh(sqrt(-z)) - 1) / (-z);
        S = (sinh(sqrt(-z)) - sqrt(-z)) / (sqrt(-z)^3);
    else
        C = 1/2;
        S = 1/6;
    end
end