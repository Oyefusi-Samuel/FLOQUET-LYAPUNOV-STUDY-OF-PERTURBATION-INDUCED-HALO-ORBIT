%% MAIN_04_STATION_KEEPING  Station-keeping cost (m/s per year)
%
%  Answers Reviewer 1 (main 6) and Reviewer 3 (main 1): mission statements
%  ("fewer corrections", Gateway) need a control and navigation-error study,
%  not a smaller eigenvalue. This script computes the yearly dv of
%  x-axis-crossing control (see SK_MONTECARLO) with stated error levels and
%  a fixed random seed, for:
%    - CR3BP orbits: L1/L2 halos (Az ~ 10,000 km), L1 5:2, L2 2:1 and the
%      L2 9:2 NRHO, the L3 vertical orbit of the first submission and an L3 halo
%    - the same resonant orbits as periodic orbits of the bicircular
%      model + SRP (Sun at theta0 = 0 and pi), with the truth model equal to
%      the reference model.
%  External check: published NRHO costs are of order 0.1-1 m/s/yr for this
%  kind of controller and error level (Guzzetti et al. 2017; Davis et al. 2017).
%
%  Input : data/families.mat, data/bicircular.mat
%  Output: data/station_keeping.mat, figure fig_station_keeping
clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
load(fullfile('data','families.mat'), 'fam');
load(fullfile('data','bicircular.mat'), 'resA');
P0 = model_params();
opt = struct('N', 50, 'years', 1, 'ntgt', 2, 'seed', 1);   % edit N for more samples

pick = @(F, Az_km) F(find(abs(arrayfun(@(m) m.Az, F)*P0.LU - Az_km) == ...
                          min(abs(arrayfun(@(m) m.Az, F)*P0.LU - Az_km)), 1));
refs = {};
% one burn per revolution at the far xz-crossing (apolune for NRHOs, as in
% Guzzetti et al. 2017) for weakly unstable orbits; two (every crossing) for
% strongly unstable ones, whose error grows by ~1e3 per revolution
nper = @(S, Trev) 1 + (exp(S.Lexp*Trev) > 20);
add = @(name, S, P, Trev) struct('name', name, 'X0', S.X0, 'T', S.T, 'Trev', Trev, ...
                                 'P', P, 'per_rev', nper(S, Trev));
m = pick(fam.L1.halo, 10000);  refs{end+1} = add('L1 halo Az~10,000 km (CR3BP)', m.S, P0, m.S.T);
m = pick(fam.L2.halo, 10000);  refs{end+1} = add('L2 halo Az~10,000 km (CR3BP)', m.S, P0, m.S.T);
refs{end+1} = add('L3 vertical, submitted (CR3BP)', fam.L3.submitted.S, P0, fam.L3.submitted.S.T);
m = fam.L3.halo(min(3, numel(fam.L3.halo)));  refs{end+1} = add('L3 halo (CR3BP)', m.S, P0, m.S.T);
for k = 1:numel(resA)
    o = resA{k};
    if ~o.ok, continue; end
    Trev = o.q*P0.sun.Tsyn/o.p;
    if o.theta0 == 0 && isempty(o.extra)
        refs{end+1} = add([o.tag ' (CR3BP)'], o.S_cr3bp, P0, Trev); %#ok<SAGROW>
    end
    if ~isempty(o.extra)                                     % BCR4BP + SRP
        P1 = model_params({'bcr4bp','srp'}); P1.sun.theta0 = o.theta0;
        refs{end+1} = add(sprintf('%s (BCR4BP+SRP, theta0=%.0f deg)', o.tag, o.theta0*180/pi), ...
                          o.S, P1, Trev); %#ok<SAGROW>
    end
end

sk = struct('name',{},'R',{});
t0 = tic;
for i = 1:numel(refs)
    r = refs{i};
    R = sk_montecarlo(r, r.P, opt);
    sk(end+1) = struct('name', r.name, 'R', R); %#ok<SAGROW>
    fprintf('%-48s dv = %8.3f m/s/yr (95%%: %8.3f)  lost %d/%d   [%.1f min]\n', ...
        r.name, R.mean, R.p95, sum(R.lost), numel(R.lost), toc(t0)/60);
end
save(fullfile('data','station_keeping.mat'), 'sk', 'opt');
fprintf('Saved data/station_keeping.mat\n');

f = figure('Position', [50 50 900 420]); hold on; grid on; box on;
mu_ = arrayfun(@(s) s.R.mean, sk); p95 = arrayfun(@(s) s.R.p95, sk);
barh(mu_); errorbar(mu_, 1:numel(sk), zeros(size(mu_)), p95 - mu_, 'horizontal', 'k.');
set(gca, 'YTick', 1:numel(sk), 'YTickLabel', {sk.name}, 'XScale', 'log', ...
    'TickLabelInterpreter', 'none');
xlabel('station-keeping $\Delta v$ (m/s per year), mean and 95th percentile');
save_fig(f, 'fig_station_keeping');
