function out = bcr4bp_resonant(F, p, q, theta0, Pextra, ustart)
%BCR4BP_RESONANT  Periodic orbit of the bicircular model in p:q resonance
%   with the synodic month (p revolutions in q synodic periods).
%
%   F      : a CR3BP family (struct array from CONTINUE_FAMILY)
%   p, q   : resonance; CR3BP period T_res = q*Tsyn/p
%   theta0 : Sun angle at t = 0, 0 or pi (keeps the xz-mirror symmetry)
%   Pextra : extra perturbations on top of 'bcr4bp' (e.g. {'srp'}), or {}
%   ustart : optional converged bicircular orbit (e.g. without SRP) to start
%            from; the homotopy is then skipped
%
%   Method
%   1. Pick the CR3BP family member with period T_res (secant on the
%      family, then corrector with the half period fixed).
%   2. In the bicircular model the vector field has period Tsyn. A symmetric
%      orbit with perpendicular xz-crossings at t = 0 and t = q*Tsyn/2 has
%      period q*Tsyn (mirror symmetry with theta0 = 0 or pi). The unknowns
%      are (x0, z0, vy0) with the half period fixed at q*Tsyn/2.
%   3. The Sun mass is switched on by homotopy eps = 0 -> 1.
%   The monodromy matrix over q*Tsyn then gives true Floquet multipliers.
if nargin < 5, Pextra = {}; end
if nargin < 6, ustart = []; end
P0 = model_params();
Tsyn = P0.sun.Tsyn;
Tres = q*Tsyn/p;

% ---- 1. resonant member of the CR3BP family -----------------------------
T = arrayfun(@(m) m.S.T, F);
k = find((T(1:end-1) - Tres).*(T(2:end) - Tres) <= 0, 1);
if isempty(k)
    out = struct('ok', false, 'msg', sprintf('no %d:%d member in family', p, q), ...
        'p', p, 'q', q, 'theta0', theta0, 'extra', {Pextra}, 'eps_reached', 0);
    return
end
w = (Tres - T(k))/(T(k+1) - T(k));
u = F(k).u + w*(F(k+1).u - F(k).u);
u(4) = Tres/2;
[uc, ok] = correct_symmetric(u, P0, struct('free',[1 2 3]));
if ~ok
    out = struct('ok', false, 'msg', 'CR3BP resonant correction failed', ...
        'p', p, 'q', q, 'theta0', theta0, 'extra', {Pextra}, 'eps_reached', 0);
    return
end
Sc = orbit_stability(uc, P0);

% ---- 2-3. bicircular orbit by homotopy on the Sun mass ------------------
P1 = model_params([{'bcr4bp'}, Pextra]);
P1.sun.theta0 = theta0;
ub = uc;  ub(4) = q*Tsyn/2;
% adaptive homotopy on the Sun mass with a secant predictor: grow the
% step after a success, halve it after a failure
if ~isempty(ustart)
    P1.sun.eps = 1;
    [ub, okb] = correct_symmetric(ustart, P1, struct('free',[1 2 3], 'maxit', 30));
    e = 1; nstep = 0;
else
    e = 0; de = 0.01; nstep = 0;
    P1.sun.eps = 0;
    [ub, okb] = correct_symmetric(ub, P1, struct('free',[1 2 3], 'maxit', 30));
    uprev = []; eprev = [];
    while okb && e < 1 && nstep < 300
        nstep = nstep + 1;
        et = min(1, e + de);
        if isempty(uprev), up = ub;
        else, up = ub + (ub - uprev)*(et - e)/(e - eprev); end   % secant predictor
        P1.sun.eps = et;
        [ut, okt] = correct_symmetric(up, P1, struct('free',[1 2 3], 'maxit', 15));
        if okt
            uprev = ub; eprev = e; ub = ut; e = et; de = min(0.2, de*1.6);
        else
            de = de/2;
            if de < 1e-4, okb = false; end
        end
    end
end
fprintf('    %d:%d theta0=%3.0f deg %-4s %s  (eps reached %.3f, %d steps)\n', p, q, ...
    theta0*180/pi, strjoin(Pextra,'+'), tex_if(okb && e == 1, 'converged', 'FAILED'), e, nstep);
okb = okb && e == 1;
epsList = e; hist = okb;
out.ok = okb; out.p = p; out.q = q; out.theta0 = theta0; out.extra = Pextra;
out.u_cr3bp = uc; out.S_cr3bp = Sc;
out.eps_reached = e;
out.u = ub;
if okb
    out.S = orbit_stability(ub, P1);          % period 2*ub(4) = q*Tsyn
    % compare per unit time: CR3BP exponent ln(lmax)/T_res
    out.Lexp_cr3bp = Sc.Lexp;
    out.Lexp       = out.S.Lexp;
    out.drel_rate  = (out.Lexp - Sc.Lexp)/Sc.Lexp;
    % equivalent per-revolution multiplier, to compare with rho_max(CR3BP)
    out.lmax_per_rev = exp(out.S.Lexp * Tres);
    [~,~,~,Xt] = propagate(out.S.X0, 0, out.S.T, P1, false);
    [~,~,~,Xc] = propagate(Sc.X0, 0, Sc.T, P0, false);
    out.Xt = Xt; out.Xc = Xc;
    rM = [1 - P0.mu, 0, 0];
    out.rp_km = min(sqrt(sum((Xt(:,1:3) - rM).^2, 2)))*P0.LU;
    out.rp_cr3bp_km = min(sqrt(sum((Xc(:,1:3) - rM).^2, 2)))*P0.LU;
end
end

