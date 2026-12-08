function R = sk_montecarlo(ref, P, opt)
%SK_MONTECARLO  Station-keeping cost of a periodic reference orbit by
%   x-axis-crossing control (Howell & Pernicka 1993; as applied to NRHOs
%   by Guzzetti et al. 2017 and Davis et al. 2017), Monte Carlo over
%   navigation and manoeuvre-execution errors.
%
%   ref.X0, ref.T  : periodic reference (state at an xz-crossing, period)
%   ref.Trev       : one revolution of the reference orbit
%   ref.per_rev    : optional, overrides opt.per_rev for this orbit
%   P              : dynamical model of BOTH reference and truth
%   opt.N          : Monte Carlo samples              (default 50)
%   opt.years      : duration                         (default 1)
%   opt.per_rev    : manoeuvres per revolution (default 2: at every
%                    xz-plane crossing; 1 for weakly unstable NRHOs)
%   opt.ntgt       : target the crossing ntgt manoeuvre intervals ahead (2)
%   opt.sig_r_km   : 1-sigma navigation position error per axis (1 km)
%   opt.sig_v_cms  : 1-sigma navigation velocity error per axis (1 cm/s)
%   opt.sig_exec   : 1-sigma manoeuvre magnitude error (fraction, 0.015)
%   opt.ins_km     : 1-sigma insertion error per axis (1 km)
%   opt.seed       : RNG seed (default 1)              (Reviewer 1, minor 9)
%   opt.lost_km    : declare loss of orbit above this deviation (5000 km)
%
%   Control law at each manoeuvre time t_k = k*Trev/per_rev:
%     estimated state = truth + navigation error;
%     choose the minimum-norm dv so that vx at t_k + ntgt*Trev equals the
%     reference vx there (Newton, STM-based, up to 4 iterations);
%     executed dv = dv*(1 + exec error).
%   Output: R.dv_year (m/s per year, one value per sample), R.lost, R.opt
def = struct('N',50,'years',1,'ntgt',2,'per_rev',2,'sig_r_km',1,'sig_v_cms',1, ...
             'sig_exec',0.015,'ins_km',1,'seed',1,'lost_km',5000);
fn = fieldnames(def);
for i = 1:numel(fn)
    if ~isfield(opt, fn{i}), opt.(fn{i}) = def.(fn{i}); end
end
if isfield(ref, 'per_rev'), opt.per_rev = ref.per_rev; end   % per-orbit choice
rng(opt.seed);
LU = P.LU; TU = P.TU;
sr = opt.sig_r_km/LU;  sv = opt.sig_v_cms*1e-5/(LU/TU);   % canonical
dt   = ref.Trev/opt.per_rev;                 % time between manoeuvres
nrev = floor(opt.years*365.25*86400/TU / dt);

% dense reference over one period (spline, periodic)
[~,~,tr,Xr] = propagate(ref.X0, 0, ref.T, P, false);
refAt = @(t) interp1(tr, Xr, mod(t, ref.T), 'spline')';

dvTot = zeros(opt.N,1); lost = false(opt.N,1); nman = zeros(opt.N,1);
for s = 1:opt.N
    X = ref.X0 + [opt.ins_km/LU*randn(3,1); zeros(3,1)];
    t = 0; dv = 0;
    for k = 1:nrev
        % --- navigation estimate and targeting ---------------------------
        Xe = X + [sr*randn(3,1); sv*randn(3,1)];
        tt = t + opt.ntgt*dt;
        vxRef = refAt(tt); vxRef = vxRef(4);
        dV = zeros(3,1);
        for it = 1:4
            [Xf, Phi] = propagate(Xe + [0;0;0;dV], t, tt, P, true);
            e = Xf(4) - vxRef;
            if abs(e) < 1e-9, break; end
            J = Phi(4, 4:6);
            dV = dV - J'*(e/(J*J'));
        end
        dVx = dV*(1 + opt.sig_exec*randn);
        dv  = dv + norm(dVx);
        % --- truth propagation to the next manoeuvre -----------------------
        X = propagate(X + [0;0;0;dVx], t, t + dt, P, false);
        t = t + dt;
        Xn = refAt(t);
        if norm(X(1:3) - Xn(1:3))*LU > opt.lost_km
            lost(s) = true; break
        end
    end
    nman(s) = k;
    dvTot(s) = dv * LU/TU*1e3 / (k*dt*TU/(365.25*86400));   % m/s per year
end
R.dv_year = dvTot; R.lost = lost; R.nman = nman; R.opt = opt;
R.mean = mean(dvTot(~lost)); R.p95 = prctile_(dvTot(~lost), 95);
end

function q = prctile_(x, p)
% percentile without the Statistics Toolbox
x = sort(x(:)); if isempty(x), q = NaN; return; end
q = interp1(linspace(0,100,numel(x)), x, p);
end
