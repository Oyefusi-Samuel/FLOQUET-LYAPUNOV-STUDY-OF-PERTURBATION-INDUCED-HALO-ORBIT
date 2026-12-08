function [xL, gam] = libration_points(mu)
%LIBRATION_POINTS  Exact collinear points of the CR3BP (barycentric x).
%   xL(i) : x-coordinate of Li, i = 1..3
%   gam(i): distance from the nearest primary (Moon for L1, L2; Earth for L3)
%   Roots of the quintic equations of Szebehely (1967); L4,5 are at
%   (1/2 - mu, +-sqrt(3)/2, 0) and are not used here.
p1 = [1, -(3-mu),  3-2*mu, -mu,  2*mu, -mu];          % L1
p2 = [1,  (3-mu),  3-2*mu, -mu, -2*mu, -mu];          % L2
p3 = [1,  (2+mu),  1+2*mu, -(1-mu), -2*(1-mu), -(1-mu)]; % L3
gam = [realroot(p1), realroot(p2), realroot(p3)];
xL  = [1-mu-gam(1), 1-mu+gam(2), -mu-gam(3)];
end

function g = realroot(p)
r = roots(p);
r = real(r(abs(imag(r)) < 1e-10 & real(r) > 0));
g = r(1);
% polish with Newton
for k = 1:5
    g = g - polyval(p, g)/polyval(polyder(p), g);
end
end
