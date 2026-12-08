function [u, R] = richardson_halo(L, Az_km, P, branch)
%RICHARDSON_HALO  Richardson (1980) third-order halo approximation.
%
%   [u, R] = richardson_halo(L, Az_km, P, branch)
%   L      : 1 or 2 (collinear point)
%   Az_km  : out-of-plane amplitude in km (Richardson's A_z convention:
%            amplitude of the first-order z-oscillation, scaled by gamma_L)
%   branch : +1 northern (class I), -1 southern (class II)
%   u      : [x0, z0, vy0, Th] at the perpendicular xz-crossing (tau1 = 0),
%            ready for CORRECT_SYMMETRIC
%   R      : struct with all coefficients (c2..c4, lambda, k, a21..d32,
%            s1, s2, l1, l2, Ax, omega) -- reported in the paper's appendix
%
%   Coefficients and amplitude constraint follow Richardson (1980),
%   Celest. Mech. 22, 241-253, in the notation of Koon, Lo, Marsden &
%   Ross (2011), Ch. 6. The local frame is centred at L, scaled by gamma_L,
%   with x pointing from the Moon towards L for L2 and from L towards the
%   Moon for L1 (hence the sign s below).
if nargin < 4, branch = 1; end
mu = P.mu;
[xL, gam] = libration_points(mu);
g = gam(L);
if L == 1
    c = @(n) (mu + (-1)^n*(1-mu)*g^(n+1)/(1-g)^(n+1))/g^3;
else
    c = @(n) ((-1)^n*mu + (-1)^n*(1-mu)*g^(n+1)/(1+g)^(n+1))/g^3;
end
c2 = c(2); c3 = c(3); c4 = c(4);
lam = sqrt((2 - c2 + sqrt(9*c2^2 - 8*c2))/2);      % in-plane frequency
k   = (lam^2 + 1 + 2*c2)/(2*lam);
d1  = 3*lam^2/k*(k*(6*lam^2 - 1) - 2*lam);
d2  = 8*lam^2/k*(k*(11*lam^2 - 1) - 2*lam);
a21 = 3*c3*(k^2 - 2)/(4*(1 + 2*c2));
a22 = 3*c3/(4*(1 + 2*c2));
a23 = -3*c3*lam/(4*k*d1)*(3*k^3*lam - 6*k*(k - lam) + 4);
a24 = -3*c3*lam/(4*k*d1)*(2 + 3*k*lam);
b21 = -3*c3*lam/(2*d1)*(3*k*lam - 4);
b22 = 3*c3*lam/d1;
d21 = -c3/(2*lam^2);
a31 = -9*lam/(4*d2)*(4*c3*(k*a23 - b21) + k*c4*(4 + k^2)) ...
      + (9*lam^2 + 1 - c2)/(2*d2)*(3*c3*(2*a23 - k*b21) + c4*(2 + 3*k^2));
a32 = -1/d2*(9*lam/4*(4*c3*(k*a24 - b22) + k*c4) ...
      + 3/2*(9*lam^2 + 1 - c2)*(c3*(k*b22 + d21 - 2*a24) - c4));
b31 = 3/(8*d2)*(8*lam*(3*c3*(k*b21 - 2*a23) - c4*(2 + 3*k^2)) ...
      + (9*lam^2 + 1 + 2*c2)*(4*c3*(k*a23 - b21) + k*c4*(4 + k^2)));
b32 = 1/d2*(9*lam*(c3*(k*b22 + d21 - 2*a24) - c4) ...
      + 3/8*(9*lam^2 + 1 + 2*c2)*(4*c3*(k*a24 - b22) + k*c4));
d31 = 3/(64*lam^2)*(4*c3*a24 + c4);
d32 = 3/(64*lam^2)*(4*c3*(a23 - d21) + c4*(4 + k^2));
s1  = 1/(2*lam*(lam*(1 + k^2) - 2*k))*(3/2*c3*(2*a21*(k^2 - 2) ...
      - a23*(k^2 + 2) - 2*k*b21) - 3/8*c4*(3*k^4 - 8*k^2 + 8));
s2  = 1/(2*lam*(lam*(1 + k^2) - 2*k))*(3/2*c3*(2*a22*(k^2 - 2) ...
      + a24*(k^2 + 2) + 2*k*b22 + 5*d21) + 3/8*c4*(12 - k^2));
a1  = -3/2*c3*(2*a21 + a23 + 5*d21) - 3/8*c4*(12 - k^2);
a2  = 3/2*c3*(a24 - 2*a22) + 9/8*c4;
l1  = a1 + 2*lam^2*s1;
l2  = a2 + 2*lam^2*s2;
Dl  = lam^2 - c2;

Az = Az_km/P.LU/g;                        % normalised by gamma_L
Ax2 = -(l2*Az^2 + Dl)/l1;
if Ax2 <= 0
    error('richardson_halo: Az too small, no halo at this amplitude (Ax^2 < 0)');
end
Ax = sqrt(Ax2);
om = 1 + s1*Ax^2 + s2*Az^2;
dm = branch;                              % delta_m = 2 - m  -> +-1
tau1 = 0;                                 % xz-plane crossing
x  = a21*Ax^2 + a22*Az^2 - Ax*cos(tau1) + (a23*Ax^2 - a24*Az^2)*cos(2*tau1) ...
     + (a31*Ax^3 - a32*Ax*Az^2)*cos(3*tau1);
z  = dm*Az*cos(tau1) + dm*d21*Ax*Az*(cos(2*tau1) - 3) ...
     + dm*(d32*Az*Ax^2 - d31*Az^3)*cos(3*tau1);
% dy/dtau1 at tau1 = 0, then d/dt = lam*om d/dtau1
dy = k*Ax*cos(tau1) + 2*(b21*Ax^2 - b22*Az^2)*cos(2*tau1) ...
     + 3*(b31*Ax^3 - b32*Ax*Az^2)*cos(3*tau1);
vy = lam*om*dy;
% local (scaled) -> barycentric synodic
s = (L == 1)*(-1) + (L == 2)*(+1);  %#ok<NASGU> kept for documentation
x0  = xL(L) + g*x;  z0 = g*z;  vy0 = g*vy;
Th  = pi/(lam*om);
u   = [x0; z0; vy0; Th];
R = struct('gamma',g,'c2',c2,'c3',c3,'c4',c4,'lambda',lam,'k',k, ...
    'a21',a21,'a22',a22,'a23',a23,'a24',a24,'a31',a31,'a32',a32, ...
    'b21',b21,'b22',b22,'b31',b31,'b32',b32,'d21',d21,'d31',d31,'d32',d32, ...
    's1',s1,'s2',s2,'l1',l1,'l2',l2,'Ax',Ax,'Az',Az,'omega',om, ...
    'Ax_km',Ax*g*P.LU);
end
