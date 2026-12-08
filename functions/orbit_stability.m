function S = orbit_stability(u, P)
%ORBIT_STABILITY  Monodromy matrix and stability measures of a symmetric
%   periodic orbit u = [x0, z0, vy0, Th] (period T = 2 Th).
%
%   S.M       monodromy matrix Phi(T,0) (full-period integration)
%   S.lam     Floquet multipliers, sorted by modulus
%   S.lmax    largest multiplier modulus
%   S.nu1     in-plane stability index (lmax + 1/lmax)/2
%   S.nu2     second index from the trace: tr M = 2 + 2 nu1 + 2 nu2
%   S.Lexp    largest Lyapunov exponent of the periodic orbit, ln(lmax)/T
%   S.tdbl    e-folding time 1/Lexp (TU) and doubling time ln2/Lexp
%   S.trace_check  |tr M - sum(lam)|   (Reviewer 1, comment 4)
%   S.det_check    |det M - 1|          (symplectic check)
%   S.closure      |X(T) - X(0)|
X0 = [u(1); 0; u(2); 0; u(3); 0];
T  = 2*u(4);
[XT, M] = propagate(X0, 0, T, P, true);
lam = eig(M);
[~, k] = sort(abs(lam), 'descend'); lam = lam(k);
S.X0 = X0; S.T = T; S.M = M; S.lam = lam;
S.lmax = abs(lam(1));
S.nu1  = (S.lmax + 1/S.lmax)/2;
S.nu2  = real(trace(M))/2 - 1 - S.nu1;
S.Lexp = log(S.lmax)/T;
S.tefold = 1/S.Lexp;
S.tdbl   = log(2)/S.Lexp;
S.trace_check = abs(trace(M) - sum(lam));
S.det_check   = abs(det(M) - 1);
S.closure     = norm(XT - X0);
end
