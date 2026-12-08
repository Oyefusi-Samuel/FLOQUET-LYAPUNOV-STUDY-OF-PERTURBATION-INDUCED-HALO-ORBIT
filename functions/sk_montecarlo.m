function R = sk_montecarlo(ref, P, opt)
%SK_MONTECARLO  Station-keeping cost of a periodic reference orbit by
%   event-based x-axis-crossing control (Howell & Pernicka 1993; as applied
%   to NRHOs by Guzzetti et al. 2017 and Davis et al. 2017), Monte Carlo
%   over navigation, manoeuvre-execution and insertion errors.
%   One sample is simulated by SK_SAMPLE (see there for the control law).
%
%   ref.X0, ref.T  : periodic reference (state at an xz-crossing, period)
%   ref.Trev       : one revolution of the reference orbit
%   ref.per_rev    : manoeuvres per revolution (2: every xz-crossing;
%                    1: every other crossing, for weakly unstable orbits)
%   ref.tr, ref.Xr : optional dense reference (else integrated here)
%   opt.N          : samples (default 50);  opt.samples: subset to run
%   opt.years      : duration (1);  opt.ntgt: aim at the crossing this many
%                    crossings ahead (1: the next one, perilune for NRHOs)
%   opt.sig_r_km, opt.sig_v_cms : 1-sigma navigation errors per axis (1 km, 1 cm/s)
%   opt.sig_exec   : 1-sigma manoeuvre magnitude error (0.015)
%   opt.ins_km     : 1-sigma insertion error per axis (1 km)
%   opt.lost_km    : lost if farther than this from the reference path (5000 km)
%   opt.seed       : each sample s uses seed*100000 + s, so results do not
%                    depend on how samples are split over MATLAB copies
def = struct('N',50,'years',1,'ntgt',1,'per_rev',2,'sig_r_km',1,'sig_v_cms',1, ...
             'sig_exec',0.015,'ins_km',1,'seed',1,'lost_km',5000);
fn = fieldnames(def);
for i = 1:numel(fn)
    if ~isfield(opt, fn{i}), opt.(fn{i}) = def.(fn{i}); end
end
if isfield(ref, 'per_rev'), opt.per_rev = ref.per_rev; end
if ~isfield(opt, 'samples'), opt.samples = 1:opt.N; end
if ~isfield(ref, 'tr') || isempty(ref.tr)
    [~,~,ref.tr,ref.Xr] = propagate(ref.X0, 0, ref.T, P, false);
end
ref.vxc = ref_crossings(ref.tr, ref.Xr);

samples = opt.samples; ns = numel(samples);
dvTot = zeros(ns,1); lost = false(ns,1); nman = zeros(ns,1);
start_pool();
parfor j = 1:ns
    [dvTot(j), lost(j), nman(j)] = sk_sample(ref, P, opt, samples(j));
end
R.samples = samples(:); R.dv_year = dvTot; R.lost = lost; R.nman = nman; R.opt = opt;
R.mean = mean(dvTot(~lost)); R.p95 = prctile_(dvTot(~lost), 95);
end

function q = prctile_(x, p)
% percentile without the Statistics Toolbox (NaN if no sample)
x = sort(x(:));
if isempty(x), q = NaN; elseif numel(x) == 1, q = x; else
    q = interp1(linspace(0,100,numel(x)), x, p);
end
end

function start_pool()
% Open a parallel pool once, if the Parallel Computing Toolbox is installed.
try
    if license('test', 'Distrib_Computing_Toolbox') && isempty(gcp('nocreate'))
        parpool('local');
    end
catch
end
end
