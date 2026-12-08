function [rs, theta] = sun_state(t, P)
%SUN_STATE  Sun position in the Earth-Moon rotating frame (canonical units).
%   Fixed-Sun model ('sun_fixed'): the Sun stays at angle theta0.
%   Bicircular model ('bcr4bp')  : theta = theta0 + omega_s * t.
if has_pert(P, 'bcr4bp')
    theta = P.sun.theta0 + P.sun.omega * t;
else
    theta = P.sun.theta0;
end
rs = P.sun.a * [cos(theta); sin(theta); 0];
end
