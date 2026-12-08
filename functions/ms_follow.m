function out = ms_follow(S, P1, tau, npr)
%MS_FOLLOW  Trajectory of a (non-periodic) model that stays close to a
%   CR3BP periodic orbit over a fixed physical time tau, by multiple
%   shooting with continuity constraints only (minimum-norm Newton).
%   Used where no periodic orbit of the model exists (moving Sun,
%   non-resonant orbits, L3), so the result is a FINITE-TIME measure,
%   not a Floquet multiplier.
%
%   S    : ORBIT_STABILITY output of the CR3BP orbit (X0, T)
%   P1   : model (e.g. 'bcr4bp', theta0 set by the caller)
%   tau  : time span (TU), e.g. one synodic period
%   npr  : patch points per revolution (default 8)
%
%   out.ftle      finite-time Lyapunov exponent (1/tau) ln sigma_max(Phi(tau,0))
%   out.ftle_cr3bp same quantity along the CR3BP orbit over the same tau
%   out.dev_km    max position distance between the two trajectories
%   out.ok, out.res  convergence flag and final continuity residual
if nargin < 4, npr = 8; end
P0 = model_params();
T  = S.T;
n  = max(2, ceil(tau/T*npr));               % number of segments
tk = linspace(0, tau, n+1);
% patch points from the CR3BP orbit
[~,~,ts,Xs] = propagate(S.X0, 0, tau, P0, false);
Z = interp1(ts, Xs, tk(1:n), 'spline')';     % 6 x n
z = Z(:);
ok = false;
for it = 1:15
    [F, DF] = defects(z, tk, P1, n);
    if norm(F) < 1e-10, ok = true; break; end
    dz = -pinv(DF) * F;                       % minimum-norm update
    if norm(dz) > 0.05, dz = dz*0.05/norm(dz); end
    z = z + dz;
end
% STM over tau along the converged chain
Phi = eye(6);
for k = 1:n
    [~, Pk] = propagate(z(6*k-5:6*k), tk(k), tk(k+1), P1, true);
    Phi = Pk*Phi;
end
[~, Phc] = propagate(S.X0, 0, tau, P0, true);
out.ok   = ok;  out.res = norm(F);
out.ftle = log(max(svd(Phi)))/tau;
out.ftle_cr3bp = log(max(svd(Phc)))/tau;
% deviation from the CR3BP orbit
dev = 0;
for k = 1:n
    [~,~,~,Xk] = propagate(z(6*k-5:6*k), tk(k), tk(k+1), P1, false);
    Xr = interp1(ts, Xs, linspace(tk(k), tk(k+1), size(Xk,1)), 'spline');
    dev = max(dev, max(sqrt(sum((Xk(:,1:3) - Xr(:,1:3)).^2, 2))));
end
out.dev_km = dev*P0.LU;
out.z = reshape(z, 6, n); out.tk = tk;
end

function [F, DF] = defects(z, tk, P, n)
F  = zeros(6*(n-1), 1);
DF = zeros(6*(n-1), 6*n);
for k = 1:n-1
    [Xf, Pk] = propagate(z(6*k-5:6*k), tk(k), tk(k+1), P, true);
    F(6*k-5:6*k) = Xf - z(6*k+1:6*k+6);
    DF(6*k-5:6*k, 6*k-5:6*k)   = Pk;
    DF(6*k-5:6*k, 6*k+1:6*k+6) = -eye(6);
end
end
