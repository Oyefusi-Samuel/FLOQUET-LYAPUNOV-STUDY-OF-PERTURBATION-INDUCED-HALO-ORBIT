%% MAIN_05_NUMERICAL_CHECKS  External and numerical validation
%
%  1. JPL benchmark (independent of this code and of the authors):
%     downloads Earth-Moon halo / vertical orbits from the JPL Three-Body
%     Periodic Orbits catalogue (ssd.jpl.nasa.gov/tools/periodic_orbits.html),
%     propagates each catalogue initial state with OUR equations for the
%     catalogue period, and compares closure and stability index.
%  2. Tolerance study: rho_max of representative orbits for RelTol =
%     AbsTol = 1e-10, 1e-11, 1e-12, 1e-13 -> number of reliable digits
%     (Reviewer 1, comment 4: "report numerical accuracy").
%  3. Trace / determinant / closure checks of every monodromy matrix saved
%     by main_01-03.
%
%  Output: data/checks.mat and a printed summary.
clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
P = model_params();
chk = struct();

%% 1. JPL catalogue -------------------------------------------------------
url = 'https://ssd-api.jpl.nasa.gov/periodic_orbits.api';
q = {
  'L1 halo N',  {'sys','earth-moon','family','halo','libr','1','branch','N'}
  'L2 halo N',  {'sys','earth-moon','family','halo','libr','2','branch','N'}
  'L2 halo S',  {'sys','earth-moon','family','halo','libr','2','branch','S'}
  'L3 halo N',  {'sys','earth-moon','family','halo','libr','3','branch','N'}
  'L1 vertical',{'sys','earth-moon','family','vertical','libr','1'}
  'L3 vertical',{'sys','earth-moon','family','vertical','libr','3'}
  };
chk.jpl = struct('name',{},'n',{},'closure_max',{},'nu_relerr_max',{},'mu_jpl',{},'rows',{});
for i = 1:size(q,1)
    try
        J = webread(url, q{i,2}{:}, weboptions('Timeout', 60));
    catch err
        fprintf('JPL %s: download failed (%s)\n', q{i,1}, err.message); continue
    end
    D = jpl_rows(J.data);
    fld = cellstr(string(J.fields));             % column names from the API
    col = @(n) find(strcmpi(fld, n), 1);
    D = D(:, [col('x') col('y') col('z') col('vx') col('vy') col('vz') ...
              col('jacobi') col('period') col('stability')]);   % x y z vx vy vz C T stab
    if i == 1                                    % show what was received
        fprintf('JPL fields: %s\n', strjoin(fld', ', '));
        fprintf('JPL first row parsed: %s\n', mat2str(D(1,:), 8));
    end
    mu_jpl = str2double(J.system.mass_ratio);
    Pj = P; Pj.mu = mu_jpl;
    idx = unique(round(linspace(1, size(D,1), min(15, size(D,1)))));
    clo = zeros(numel(idx),1); nuerr = clo; rows = zeros(numel(idx), 5);
    for k = 1:numel(idx)
        r  = D(idx(k), :);
        X0 = r(1:6)'; T = r(8);
        [XT, M] = propagate(X0, 0, T, Pj, true);
        lam = eig(M); lmax = max(abs(lam));
        nu_ours = (lmax + 1/lmax)/2;
        clo(k) = norm(XT - X0);
        % JPL 'stability' index: (|lambda_max| + 1/|lambda_max|)/2
        nuerr(k) = abs(nu_ours - r(9))/abs(r(9));
        rows(k,:) = [T, r(9), nu_ours, clo(k), max(abs(X0(3)))];
    end
    chk.jpl(end+1) = struct('name', q{i,1}, 'n', numel(idx), 'closure_max', max(clo), ...
        'nu_relerr_max', max(nuerr, [], 'omitnan'), 'mu_jpl', mu_jpl, 'rows', rows); %#ok<SAGROW>
    fprintf('JPL %-12s: %2d orbits, max closure %.1e, max rel. diff in stability index %.1e (mu_JPL = %.15f)\n', ...
        q{i,1}, numel(idx), max(clo), max(nuerr, [], 'omitnan'), mu_jpl);
end

%% 2. Tolerance study ----------------------------------------------------
load(fullfile('data','families.mat'), 'fam');
reps = {fam.L1.submitted.u, 'L1 vertical (submitted)';
        fam.L2.halo(min(3,numel(fam.L2.halo))).u, 'L2 halo';
        fam.L3.submitted.u, 'L3 vertical (submitted)'};
tols = [1e-10 1e-11 1e-12 1e-13];
chk.tol = zeros(size(reps,1), numel(tols));
for i = 1:size(reps,1)
    for j = 1:numel(tols)
        Pt = P; Pt.ode.RelTol = tols(j); Pt.ode.AbsTol = tols(j);
        u  = correct_symmetric(reps{i,1}, Pt, struct('free',[1 3 4]));
        S  = orbit_stability(u, Pt);
        chk.tol(i,j) = S.lmax;
    end
    fprintf('%-24s rho_max at tol 1e-10..1e-13: %s  (spread %.1e rel.)\n', reps{i,2}, ...
        sprintf('%.8f ', chk.tol(i,:)), (max(chk.tol(i,:)) - min(chk.tol(i,:)))/chk.tol(i,end));
end

%% 3. Matrix checks on everything saved -----------------------------------
allS = {};
for L = 1:3
    nm = sprintf('L%d', L);
    allS = [allS, arrayfun(@(m) m.S, fam.(nm).halo, 'UniformOutput', false)]; %#ok<AGROW>
end
if exist(fullfile('data','perturbed.mat'), 'file')
    load(fullfile('data','perturbed.mat'), 'res');
    for r = res
        for o = r.out
            if o.ok, allS{end+1} = o.S; end %#ok<AGROW>
        end
    end
end
tr = cellfun(@(S) S.trace_check/abs(trace(S.M)), allS);
dt = cellfun(@(S) S.det_check, allS);
cl = cellfun(@(S) S.closure, allS);
chk.matrix = struct('n', numel(allS), 'trace_rel_max', max(tr), 'det_max', max(dt), 'closure_max', max(cl));
fprintf('%d monodromy matrices: max |tr M - sum(lam)|/|tr M| = %.1e, max |det M - 1| = %.1e, max closure = %.1e\n', ...
    numel(allS), max(tr), max(dt), max(cl));

save(fullfile('data','checks.mat'), 'chk');
fprintf('Saved data/checks.mat\n');

