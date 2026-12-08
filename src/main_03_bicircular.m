%% MAIN_03_BICIRCULAR  Moving Sun: bicircular restricted four-body problem
%
%  Answers Reviewer 1 (main 3) and Reviewer 3 (main 1, 3): the Sun turns once
%  per synodic month in the Earth-Moon rotating frame (147-331 deg during
%  one orbit period of the first submission), so a fixed Sun is not an
%  adequate model.
%
%  Part A - true periodic orbits of the bicircular model (Floquet analysis
%           is valid): resonant halos p:q with the synodic month, with the
%           Sun at theta0 = 0 and pi, with and without SRP.
%  Part B - solar-phase study with finite-time measures over the SAME
%           physical time (one synodic month) for every orbit, including
%           L3 (no low-order resonance) - clearly labelled as finite-time.
%
%  Input : data/families.mat     Output: data/bicircular.mat + figures

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
load(fullfile('data','families.mat'), 'fam');
P0 = model_params();
Tsyn = P0.sun.Tsyn;
fprintf('Synodic period %.6f TU = %.3f d\n', Tsyn, Tsyn*P0.TU/86400);

%% ---- Part A: resonant periodic orbits -----------------------------------
cases = struct('L', {1, 1, 2, 2, 2}, 'p', {5, 3, 2, 5, 9}, 'q', {2, 1, 1, 2, 2}, ...
               'tag', {'L1 halo 5:2', 'L1 halo 3:1', 'L2 halo 2:1', 'L2 halo 5:2', 'L2 NRHO 9:2'});
% Symmetric resonant orbits: the Sun on the x-axis (theta0 = 0 or pi) when
% the spacecraft is at either of its two perpendicular xz-crossings
% (crossing A: the family's x0 crossing; crossing B: half a revolution later).
% Some combinations are the same orbit shifted in time; they are flagged by
% make_tables. Method: multiple shooting + pseudo-arclength continuation in
% the Sun's mass (BCR4BP_MS_CONTINUE), which follows folds and reports when
% a resonant orbit stops existing before the full Sun mass is reached.
resA = {};
t0 = tic;
for c = 1:numel(cases)
    F = fam.(sprintf('L%d', cases(c).L)).halo;
    p = cases(c).p;  q = cases(c).q;  Tres = q*Tsyn/p;
    % CR3BP member with period Tres (crossing A)
    T = arrayfun(@(m) m.S.T, F);
    k = find((T(1:end-1) - Tres).*(T(2:end) - Tres) <= 0, 1);
    if isempty(k), fprintf('%s: no member with this period\n', cases(c).tag); continue; end
    w = (Tres - T(k))/(T(k+1) - T(k));
    u = F(k).u + w*(F(k+1).u - F(k).u);  u(4) = Tres/2;
    ucA = correct_symmetric(u, P0, struct('free',[1 2 3]));
    % the same orbit started at its other xz-crossing (crossing B)
    XB  = propagate([ucA(1);0;ucA(2);0;ucA(3);0], 0, Tres/2, P0, false);
    ucB = correct_symmetric([XB(1); XB(3); XB(5); Tres/2], P0, struct('free',[1 2 3]));
    starts = {ucA, ucB};  names = {'A', 'B'};
    for cr = 1:2
        for th = [0 pi]
            % gravity only (homotopy on the Sun mass), then SRP added on top
            og = bcr4bp_ms_continue(starts{cr}, p, q, th, {});
            os = og;
            if og.ok
                os = bcr4bp_ms_continue(starts{cr}, p, q, th, {'srp'}, [], og.Z);
            end
            for o = {og, os}
                oo = o{1};
                oo.tag = cases(c).tag; oo.L = cases(c).L; oo.cross = names{cr};
                resA{end+1} = oo; %#ok<SAGROW>
                if oo.ok
                    fprintf('%-12s cr %s th0=%4.0f %-4s | rho/rev CR3BP %10.4f  BCR4BP %10.4f  rate %+7.2f%%  rp %6.0f -> %6.0f km | closure %.0e trace(rel) %.0e\n', ...
                        oo.tag, oo.cross, th*180/pi, strjoin(oo.extra, '+'), oo.S_cr3bp.lmax, oo.lmax_per_rev, ...
                        100*oo.drel_rate, oo.rp_cr3bp_km, oo.rp_km, oo.S.closure, oo.S.trace_check/abs(trace(oo.S.M)));
                else
                    fprintf('%-12s cr %s th0=%4.0f %-4s | does not persist: branch turns back at eps = %.3f (%s)\n', ...
                        oo.tag, oo.cross, th*180/pi, strjoin(oo.extra, '+'), oo.fold_eps, oo.msg);
                end
                if ~og.ok, break; end      % no SRP case without a gravity solution
            end
        end
    end
end
fprintf('Part A time %.1f min\n', toc(t0)/60);

%% ---- Part B: solar-phase sweep, finite-time exponent over one synodic month
phases = (0:30:330)*pi/180;
pick = @(F, Az_km) F(find(abs(arrayfun(@(m) m.Az, F)*P0.LU - Az_km) == ...
                          min(abs(arrayfun(@(m) m.Az, F)*P0.LU - Az_km)), 1));
orbB = {
  'L1 halo (Az~10,000 km)',  pick(fam.L1.halo, 10000)
  'L1 halo (Az~40,000 km)',  pick(fam.L1.halo, 40000)
  'L2 halo (Az~10,000 km)',  pick(fam.L2.halo, 10000)
  'L2 halo (Az~40,000 km)',  pick(fam.L2.halo, 40000)
  'L3 vertical (submitted)', struct('u', fam.L3.submitted.u, 'S', fam.L3.submitted.S)
  'L3 halo (near bifurcation)', fam.L3.halo(min(3, numel(fam.L3.halo)))
  };
resB = struct('name',{},'S',{},'phase',{},'ftle',{},'ftle_cr3bp',{},'dev_km',{},'ok',{});
t0 = tic;
for b = 1:size(orbB,1)
    S = orbB{b,2}.S;
    ft = nan(size(phases)); dv = ft; okv = false(size(phases)); fc = NaN;
    for j = 1:numel(phases)
        P1 = model_params({'bcr4bp','srp'});
        P1.sun.theta0 = phases(j);
        o = ms_follow(S, P1, Tsyn, 8);
        ft(j) = o.ftle; dv(j) = o.dev_km; okv(j) = o.ok; fc = o.ftle_cr3bp;
    end
    resB(end+1) = struct('name', orbB{b,1}, 'S', S, 'phase', phases, 'ftle', ft, ...
        'ftle_cr3bp', fc, 'dev_km', dv, 'ok', okv); %#ok<SAGROW>
    fprintf('%-28s FTLE(1 month) CR3BP %.4f | BCR4BP+SRP min %.4f max %.4f (%+.1f%% .. %+.1f%%) | max dev %.0f km | converged %d/%d\n', ...
        orbB{b,1}, fc, min(ft), max(ft), 100*(min(ft)-fc)/fc, 100*(max(ft)-fc)/fc, max(dv), sum(okv), numel(okv));
end
fprintf('Part B time %.1f min\n', toc(t0)/60);

save(fullfile('data','bicircular.mat'), 'resA', 'resB', 'cases');
fprintf('Saved data/bicircular.mat\n');
plot_bicircular(resA, resB, P0);

