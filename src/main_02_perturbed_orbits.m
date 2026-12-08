%% MAIN_02_PERTURBED_ORBITS  Periodic orbits re-solved in each perturbed model
%
%  Answers Reviewer 3 (main comment 4) and Reviewer 1 (main comment 3):
%  Floquet multipliers are only defined for a periodic orbit OF THE MODEL
%  IN USE. Every orbit is therefore re-corrected inside each perturbed
%  model before its monodromy matrix is computed.
%
%  Autonomous models (Sun fixed in the rotating frame, on the x-axis):
%    sun0     Sun tidal gravity, Sun at theta0 = 0   (manuscript placement)
%    sunpi    Sun tidal gravity, Sun at theta0 = pi  (opposite side)
%    srp      solar radiation pressure, A/m = 0.01 m^2/kg, Cr = 1.3
%    j2       lunar J2
%    albedo   Earth albedo (Lambert sphere) + Earth IR
%    all      sun0 + srp + j2 + albedo
%  With the Sun on the x-axis every model keeps the xz-mirror symmetry, so
%  the same symmetric corrector applies. The moving Sun is in main_03.
%
%  For comparison only, the quantity of the submitted manuscript (STM of
%  the perturbed model along the UNPERTURBED initial state) is recomputed
%  ("artefact") together with how far that trajectory drifts in one period.
%
%  Input : data/families.mat (main_01)
%  Output: data/perturbed.mat, figures in results/figures/

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
load(fullfile('data','families.mat'), 'fam');
P0 = model_params();

models = struct( ...
  'key',   {'sun0', 'sunpi', 'srp', 'j2', 'albedo', 'all'}, ...
  'list',  {{'sun_fixed'}, {'sun_fixed'}, {'srp'}, {'j2'}, {'albedo'}, ...
            {'sun_fixed','srp','j2','albedo'}}, ...
  'theta0',{0, pi, 0, 0, 0, 0}, ...
  'label', {'Sun gravity ($\theta_0=0$)', 'Sun gravity ($\theta_0=\pi$)', ...
            'SRP', 'Lunar $J_2$', 'Albedo + IR', 'All combined'});

% ---- orbits to study: a spread of members of each family ----------------
sets = {};
% For each family member, the coordinate held fixed during re-correction is
% the one (x0 or z0) that changes fastest along the family at that member,
% so that it picks out ONE orbit (no fold in that coordinate nearby).
pick = @(F, n) pick_members(F, n);
sets{end+1} = struct('name','L1 halo',     'orbits', pick(fam.L1.halo, 12));  %#ok<*SAGROW>
sets{end+1} = struct('name','L2 halo',     'orbits', pick(fam.L2.halo, 12));
sets{end+1} = struct('name','L3 halo',     'orbits', pick(fam.L3.halo, 6));
sets{end+1} = struct('name','L1 vertical', 'orbits', pick(fam.L1.vertical, 4));
sets{end+1} = struct('name','L3 vertical', 'orbits', pick(fam.L3.vertical, 4));
% the three orbits of the first submission (re-solved), to compare with
% the reviewers' independent numbers
subm = struct('u', {fam.L1.submitted.u, fam.L2.halo(1).u, fam.L3.submitted.u}, 'free', {[1 3 4], [1 3 4], [1 3 4]});
subm(2).u = correct_symmetric([1.180503092628; 0.02; -0.158134333287; 3.412257/2], ...
                              P0, struct('free',[1 3 4]));
sets{end+1} = struct('name','Submitted orbits', 'orbits', subm);

res = struct('name',{},'u0',{},'S0',{},'out',{});
t0 = tic;
for s = 1:numel(sets)
    fprintf('\n===== %s =====\n', sets{s}.name);
    O = sets{s}.orbits;
    for i = 1:numel(O)
        u0 = O(i).u;
        S0 = orbit_stability(u0, P0);
        out = struct('key',{},'ok',{},'u',{},'S',{},'drel',{},'dx_km',{},'dT_min',{}, ...
                     'art',{},'art_rel',{},'homotopy',{});
        for m = 1:numel(models)
            P1 = model_params(models(m).list);
            P1.sun.theta0 = models(m).theta0;
            [u1, ok, info] = recorrect(u0, P1, O(i).free);
            r.key = models(m).key; r.ok = ok; r.u = u1; r.homotopy = info.homotopy;
            if ok
                r.S      = orbit_stability(u1, P1);
                r.drel   = (r.S.lmax - S0.lmax)/S0.lmax;
                r.dx_km  = abs(u1(1) - u0(1)) * P0.LU;           % shift of the x0 crossing
                r.dT_min = (2*u1(4) - 2*u0(4)) * P0.TU/60;
            else
                r.S = []; r.drel = NaN; r.dx_km = NaN; r.dT_min = NaN;
            end
            r.art     = artefact_matrix(u0, P1);
            r.art_rel = (r.art.lmax - S0.lmax)/S0.lmax;
            out(end+1) = r; %#ok<SAGROW>
        end
        res(end+1) = struct('name', sets{s}.name, 'u0', u0, 'S0', S0, 'out', out); %#ok<SAGROW>
        fprintf(' #%2d lmax0 = %.4f   (models: %s)\n', i, S0.lmax, strjoin({out.key}, ', '));
        fprintf('     re-corrected rel. change: %s\n', ...
            sprintf('%+9.2e ', [out.drel]));
        fprintf('     submitted-method change : %s\n', ...
            sprintf('%+9.2e ', [out.art_rel]));
        fprintf('     drift of unperturbed IC (km): %s\n', ...
            sprintf('%9.0f ', arrayfun(@(o) o.art.drift_km, out)));
    end
end
fprintf('\nTotal time %.1f min\n', toc(t0)/60);
save(fullfile('data','perturbed.mat'), 'res', 'models');
fprintf('Saved data/perturbed.mat\n');

plot_perturbed(res, models, P0);

function O = pick_members(F, n)
% n members spread along family F, each with the free-variable choice
idx = unique(round(linspace(1, numel(F), min(n, numel(F)))));
U = [F.u];
O = struct('u', {}, 'free', {});
for k = idx
    a = max(1, k-1); b = min(numel(F), k+1);
    d = U(:,b) - U(:,a);
    if abs(d(1)) >= abs(d(2)), free = [2 3 4];      % x0 changes faster: fix x0
    else,                      free = [1 3 4]; end  % z0 changes faster: fix z0
    O(end+1) = struct('u', F(k).u, 'free', free); %#ok<AGROW>
end
end
