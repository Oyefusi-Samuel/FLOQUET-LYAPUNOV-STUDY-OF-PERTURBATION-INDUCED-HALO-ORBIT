function [dvYear, isLost, nBurn] = sk_sample(ref, P, opt, s)
%SK_SAMPLE  One Monte-Carlo sample of x-axis-crossing station keeping
%   (Howell & Pernicka 1993; Guzzetti et al. 2017), event based:
%   - manoeuvres are made when the spacecraft itself crosses the xz-plane
%     (y = 0), every crossing (per_rev = 2) or every other one (per_rev = 1);
%   - each manoeuvre is the minimum-norm dv that makes vx at the crossing
%     ntgt manoeuvre-intervals ahead equal the reference vx at that crossing;
%     the Jacobian includes the shift of the crossing time:
%        d vx_c / d v0 = Phi(4,4:6) - (f4/f2) Phi(2,4:6);
%   - the orbit is lost if the spacecraft is farther than opt.lost_km from
%     the reference PATH (closest point), so a pure timing drift along the
%     orbit is not counted as a loss.
%   ref.Xr, ref.tr : dense reference over one period;  ref.vxc : reference
%   vx at its successive y = 0 crossings over one period (cyclic).
rng(opt.seed*100000 + s, 'twister');
LU = P.LU; TU = P.TU;
sr = opt.sig_r_km/LU;  sv = opt.sig_v_cms*1e-5/(LU/TU);
skip = 3 - opt.per_rev;                     % crossings between manoeuvres
nAhead = opt.ntgt;                          % crossings to the target
if isfield(opt,'nAhead'), nAhead = opt.nAhead; end
tEnd = opt.years*365.25*86400/TU;
nC = numel(ref.vxc);
X = ref.X0 + [opt.ins_km/LU*randn(3,1); zeros(3,1)];
t = 0; c = 0; dv = 0; isLost = false; nBurn = 0;
while t < tEnd
    % ---- manoeuvre at the current crossing --------------------------------
    Xe = X + [sr*randn(3,1); sv*randn(3,1)];
    vxRef = ref.vxc(mod(c + nAhead, nC) + 1);
    dV = zeros(3,1);
    for it = 1:4
        [Xc, tc, Phi] = to_crossing(Xe + [0;0;0;dV], t, nAhead, P, true);
        e = Xc(4) - vxRef;
        if abs(e) < 1e-10, break; end
        f = dyn_rhs(tc, Xc, P);
        J = Phi(4,4:6) - f(4)/f(2)*Phi(2,4:6);
        dV = dV - J'*(e/(J*J'));
    end
    dVx = dV*(1 + opt.sig_exec*randn);
    dv = dv + norm(dVx);  nBurn = nBurn + 1;
    % ---- truth to the next manoeuvre crossing ------------------------------
    [X, t] = to_crossing(X + [0;0;0;dVx], t, skip, P, false);
    c = c + skip;
    d = min(sqrt(sum((ref.Xr(:,1:3) - X(1:3)').^2, 2)))*LU;   % distance to the path
    if d > opt.lost_km || ~all(isfinite(X)), isLost = true; break; end
end
dvYear = dv*LU/TU*1e3 / (max(t, 1e-9)*TU/(365.25*86400));
end

function [X, t, Phi] = to_crossing(X0, t0, n, P, withSTM)
% propagate to the n-th crossing of y = 0 after t0
X = X0; t = t0; Phi = eye(6);
for k = 1:n
    % short step first so that the crossing we start on is not detected
    h = 1e-3;
    if withSTM
        [X, Ph] = propagate(X, t, t + h, P, true); Phi = Ph*Phi;
        [X, Ph, t] = prop_event(X, t + h, P, true); Phi = Ph*Phi;
    else
        X = propagate(X, t, t + h, P, false);
        [X, ~, t] = prop_event(X, t + h, P, false);
    end
end
end

function [Xf, Phi, tf] = prop_event(X0, t0, P, withSTM)
if withSTM, Y0 = [X0; reshape(eye(6),36,1)]; else, Y0 = X0; end
opts = odeset('RelTol', P.ode.RelTol, 'AbsTol', P.ode.AbsTol, 'Events', @(t,y) ev(t,y));
if exist('ode113', 'file') || exist('ode113', 'builtin')
    [tt, Y] = ode113(@(tt,yy) dyn_rhs(tt, yy, P), [t0 t0 + 20], Y0, opts);
else
    [tt, Y] = ode45(@(tt,yy) dyn_rhs(tt, yy, P), [t0 t0 + 20], Y0, opts);
end
tf = tt(end); Xf = Y(end,1:6)';
if withSTM, Phi = reshape(Y(end,7:42), 6, 6); else, Phi = []; end
end

function [v, term, dir] = ev(~, y)
v = y(2); term = 1; dir = 0;
end
