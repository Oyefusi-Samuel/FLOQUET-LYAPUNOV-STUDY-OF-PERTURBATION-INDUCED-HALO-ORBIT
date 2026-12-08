function out = bcr4bp_ms_continue(uc, p, q, theta0, Pextra, nseg, Zstart)
%BCR4BP_MS_CONTINUE  Resonant symmetric orbit of the bicircular model by
%   multiple shooting and pseudo-arclength continuation in the Sun's mass.
%
%   uc     : CR3BP resonant orbit [x0 z0 vy0 Tres/2] (period Tres = q*Tsyn/p)
%   theta0 : 0 or pi (keeps the xz-mirror symmetry)
%   Pextra : extra perturbations on top of 'bcr4bp' (e.g. {'srp'})
%   nseg   : shooting segments over the half period q*Tsyn/2 (default 4 per rev)
%   Zstart : optional converged unknown vector at eps = 1 (warm start, e.g.
%            for adding SRP to a gravity-only solution)
%
%   Unknowns  Z = [x0, z0, vy0, X_1, ..., X_{n-1}]  (X_k full 6-states at
%             t_k = k*Th/n), plus the Sun-mass fraction eps.
%   Equations continuity X(t_{k+1}; X_k) = X_{k+1}, and y = vx = vz = 0 at Th.
%   Pseudo-arclength continuation on (Z, eps) from eps = 0 (the CR3BP orbit)
%   follows the branch through folds. Outcome:
%     out.ok = true   the orbit persists up to the full Sun mass (eps = 1)
%     out.ok = false  out.fold_eps gives the largest eps reached before the
%                     branch turned back (the resonant orbit does not persist
%                     for this Sun phase along this branch)
%   The monodromy matrix over the full period 2*Th is assembled from the
%   segment STMs and the mirror symmetry, M = R A^{-1} R A, A = Phi(Th,0),
%   which is far more accurate than one long integration.
P0 = model_params();
Tsyn = P0.sun.Tsyn;
Th = q*Tsyn/2;
if nargin < 5 || isempty(Pextra), Pextra = {}; end
if nargin < 6 || isempty(nseg), nseg = max(4, round(4*p/2)); end
if nargin < 7, Zstart = []; end
P1 = model_params([{'bcr4bp'}, Pextra]);
P1.sun.theta0 = theta0;
tk = linspace(0, Th, nseg+1);

% ---- initial guess: patch points along the CR3BP orbit -----------------
if isempty(Zstart)
    X0 = [uc(1); 0; uc(2); 0; uc(3); 0];
    Z = [uc(1); uc(2); uc(3)];
    Xk = X0;
    for k = 1:nseg-1
        Xk = propagate(Xk, tk(k), tk(k+1), P0, false);
        Z = [Z; Xk]; %#ok<AGROW>
    end
    e = 0;
else
    Z = Zstart; e = 1;
end

out = struct('ok', false, 'p', p, 'q', q, 'theta0', theta0, 'extra', {Pextra}, ...
             'eps_reached', e, 'fold_eps', NaN, 'nsteps', 0);

% ---- correct at the starting eps ------------------------------------------
[Z, okc] = newton_fixed_eps(Z, e, P1, tk, nseg);
if ~okc, out.msg = 'initial correction failed'; return; end
if e == 1
    out = finish(out, Z, P1, tk, nseg, uc, p, q, P0); return
end

% ---- pseudo-arclength continuation in (Z, eps) -------------------------------
ds = 0.02; tprev = []; emax = 0; turned = false;
for step = 1:400
    [F, DZ, De] = system(Z, e, P1, tk, nseg); %#ok<ASGLU>
    t = null([DZ De]); t = t(:,1);
    if isempty(tprev), t = t*sign(t(end)); elseif dot(t, tprev) < 0, t = -t; end
    if ~isempty(tprev) && t(end) < 0 && tprev(end) >= 0, turned = true; end
    conv = false;
    while ~conv
        Zp = Z + ds*t(1:end-1);  ep = e + ds*t(end);
        [Zc, ec, conv] = newton_arclength(Zp, ep, t, P1, tk, nseg);
        if ~conv
            ds = ds/2;
            if ds < 1e-6, out.fold_eps = emax; out.msg = 'step too small'; out.nsteps = step; return; end
        end
    end
    Z = Zc; e = ec; tprev = t; emax = max(emax, e);
    out.nsteps = step;
    if e >= 1
        % land exactly on eps = 1
        [Z, okc] = newton_fixed_eps(Z, 1, P1, tk, nseg);
        if okc, out = finish(out, Z, P1, tk, nseg, uc, p, q, P0); out.turned = turned; end
        return
    end
    if e < 0 || (turned && e < 0.5*emax)
        out.fold_eps = emax; out.msg = 'branch turned back (fold in Sun mass)'; return
    end
    ds = min(ds*1.5, 0.2);
end
out.fold_eps = emax; out.msg = 'step limit';
end

% =========================================================================
function [F, DZ, De, Phis] = system(Z, e, P, tk, n)
% residual and Jacobian of the multiple-shooting equations
m = 3 + 6*(n-1);
F = zeros(m,1); DZ = zeros(m,m); De = zeros(m,1); Phis = cell(n,1);
h = 1e-7;
for k = 1:n
    if k == 1, Xk = [Z(1); 0; Z(2); 0; Z(3); 0]; else, Xk = Z(3+6*(k-2)+(1:6)); end
    P.sun.eps = e;
    [Xf, Phi] = propagate(Xk, tk(k), tk(k+1), P, true);
    Pp = P; Pp.sun.eps = e + h;
    Xfp = propagate(Xk, tk(k), tk(k+1), Pp, false);
    dXde = (Xfp - Xf)/h;
    Phis{k} = Phi;
    if k == 1, cols = 1:3; Jk = Phi(:,[1 3 5]); else, cols = 3+6*(k-2)+(1:6); Jk = Phi; end
    if k < n
        r = 6*(k-1)+(1:6);
        F(r) = Xf - Z(3+6*(k-1)+(1:6));
        DZ(r, cols) = Jk;
        DZ(r, 3+6*(k-1)+(1:6)) = -eye(6);
        De(r) = dXde;
    else
        r = 6*(n-1)+(1:3);
        F(r) = Xf([2 4 6]);
        DZ(r, cols) = Jk([2 4 6], :);
        De(r) = dXde([2 4 6]);
    end
end
end

function [Z, ok] = newton_fixed_eps(Z, e, P, tk, n)
ok = false;
for it = 1:20
    [F, DZ] = system(Z, e, P, tk, n);
    if norm(F) < 1e-10, ok = true; return; end
    Z = Z - DZ\F;
end
[F] = system(Z, e, P, tk, n); ok = norm(F) < 1e-9;
end

function [Z, e, ok] = newton_arclength(Z, e, t, P, tk, n)
Zp = Z; ep = e; ok = false;
for it = 1:10
    [F, DZ, De] = system(Z, e, P, tk, n);
    g = t' * [Z - Zp; e - ep];
    R = [F; g];
    if norm(R) < 1e-10, ok = true; return; end
    d = -[DZ De; t'] \ R;
    if any(~isfinite(d)) || norm(d) > 0.2, return; end
    Z = Z + d(1:end-1); e = e + d(end);
end
end

function out = finish(out, Z, P1, tk, n, uc, p, q, P0)
% monodromy over the full period from the segment STMs and the symmetry
P1.sun.eps = 1;
[F, ~, ~, Phis] = system(Z, 1, P1, tk, n); %#ok<ASGLU>
A = eye(6);
for k = 1:n, A = Phis{k}*A; end
R = diag([1 -1 1 -1 1 -1]);
M = R*(A\R)*A;
lam = eig(M); [~, ix] = sort(abs(lam), 'descend'); lam = lam(ix);
Tfull = 2*tk(end);
Sc = orbit_stability(uc, P0);
Tres = q*P0.sun.Tsyn/p;
out.ok = true; out.eps_reached = 1;
out.u = [Z(1); Z(2); Z(3); tk(end)];
out.Z = Z;
out.S = struct('X0', [Z(1);0;Z(2);0;Z(3);0], 'T', Tfull, 'M', M, 'lam', lam, ...
    'lmax', abs(lam(1)), 'Lexp', log(abs(lam(1)))/Tfull, ...
    'trace_check', abs(trace(M) - sum(lam)), 'det_check', abs(det(M) - 1), ...
    'closure', norm(F));
out.S_cr3bp = Sc;
out.Lexp_cr3bp = Sc.Lexp;
out.Lexp = out.S.Lexp;
out.drel_rate = (out.Lexp - Sc.Lexp)/Sc.Lexp;
out.lmax_per_rev = exp(out.Lexp*Tres);
[~,~,~,Xt] = propagate(out.S.X0, 0, Tfull, P1, false);
[~,~,~,Xc] = propagate(Sc.X0, 0, Sc.T, P0, false);
out.Xt = Xt; out.Xc = Xc;
rM = [1 - P0.mu, 0, 0];
out.rp_km = min(sqrt(sum((Xt(:,1:3) - rM).^2, 2)))*P0.LU;
out.rp_cr3bp_km = min(sqrt(sum((Xc(:,1:3) - rM).^2, 2)))*P0.LU;
end
