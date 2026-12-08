%% MAIN_01_ORBIT_FAMILIES  Periodic-orbit families of the Earth-Moon CR3BP
%
%  Replaces the submitted main_01_halo_orbit_design.m (kept in legacy/).
%  What it does, in order:
%   1. Exact L1-L3 locations (quintic equations).
%   2. Planar Lyapunov families at L1, L2, L3 from linear seeds, continued
%      by pseudo-arclength until the out-of-plane index nu2 crosses +1.
%   3. Halo bifurcation located to 1e-9 in nu2 (benchmark: L1 x0 = 0.8234,
%      Reviewer 3; L3 in-plane amplitude ~3e5 km).
%   4. Halo families continued from each bifurcation; L1 and L2 down to
%      near-rectilinear halo orbits (NRHOs, perilune < 2500 km).
%   5. Vertical Lyapunov families at L1 and L3, to show that the orbits of
%      the submitted manuscript belong to these families (Reviewers 1, 3).
%   6. Richardson (1980) third-order seeds corrected and compared with the
%      continued families (consistency check of the analytic seed).
%
%  Output: data/families.mat, figures in results/figures/
%  Run:  >> run('src/main_01_orbit_families.m')   (from anywhere)

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
P  = model_params();
[xL, gam] = libration_points(P.mu);
fprintf('Exact collinear points: L1 %.10f  L2 %.10f  L3 %.10f\n', xL);

planarSpec = struct('free',[1 3 4], 'cons',[1 2]);
haloStop   = @(m) m.rp*P.LU < 2500;          % stop at NRHO, perilune < 2500 km
fam = struct();
t0 = tic;

%% ---- Planar Lyapunov -> halo bifurcation -> halo family ---------------
for L = 1:3
    name = sprintf('L%d', L);
    fprintf('\n===== %s planar Lyapunov family =====\n', name);
    u = lyapunov_seed(xL(L), P, 1e-3, 'planar');
    u = correct_symmetric(u, P, struct('free',[3 4], 'cons',[1 2]));
    switch L
        case 1, sp = struct('ds',5e-3,'dsmax',2e-2,'dir',-1,'N',40);
        case 2, sp = struct('ds',5e-3,'dsmax',2e-2,'dir',+1,'N',40);
        case 3, sp = struct('ds',2e-2,'dsmax',0.15,'dir',+1,'N',40);
    end
    sp.free = planarSpec.free; sp.cons = planarSpec.cons;
    sp.stop = @(m) m.S.nu2 > 1 + 1e-5 && m.u(1) > -0.6;   % L3: skip early near-1 values
    if L < 3, sp.stop = @(m) m.S.nu2 > 1.02; end
    fam.(name).planar = continue_family(u, P, sp);

    fprintf('\n----- %s halo bifurcation -----\n', name);
    [ub, nub] = locate_bifurcation(fam.(name).planar, P);
    Sb = orbit_stability(ub, P);
    [~,~,~,Xb] = propagate(Sb.X0, 0, Sb.T, P, false);
    fam.(name).bif = struct('u', ub, 'nu2', nub, 'T', Sb.T, ...
        'Ax_km', (max(Xb(:,1)) - min(Xb(:,1)))/2*P.LU, ...
        'Ay_km', max(abs(Xb(:,2)))*P.LU);
    fprintf('  x0 = %.8f, T = %.6f, Ax = %.0f km, Ay = %.0f km\n', ...
        ub(1), Sb.T, fam.(name).bif.Ax_km, fam.(name).bif.Ay_km);

    fprintf('\n===== %s halo family =====\n', name);
    uh = ub; uh(2) = 2e-3;
    uh = correct_symmetric(uh, P, struct('free',[1 3 4]));
    hs = struct('free',[1 2 3 4], 'cons',[1 2 3], 'dir', +1, 'dircomp', 2);  % z0 grows
    switch L
        case {1,2}, hs.ds = 1e-2; hs.dsmax = 3e-2; hs.N = 80; hs.stop = haloStop;
        case 3,     hs.ds = 2e-2; hs.dsmax = 8e-2; hs.N = 30;
    end
    fam.(name).halo = continue_family(uh, P, hs);
end

%% ---- Vertical Lyapunov families at L1 and L3 ---------------------------
%  The submitted orbits (Table 1 of the first submission) are re-solved
%  here with z0 fixed and shown to sit on these families.
sub = [0.837117979768, 0.01, -0.000150361374, 2.771112/2;      % L1 (submitted)
       -1.004610466903, 0.03, -0.000450977848, 6.249866/2];    % L3 (submitted)
for k = 1:2
    L = 2*k - 1;  name = sprintf('L%d', L);
    fprintf('\n===== %s vertical Lyapunov family =====\n', name);
    u = lyapunov_seed(xL(L), P, 2e-3, 'vertical');
    u = correct_symmetric(u, P, struct('free',[1 3 4]));
    fam.(name).vertical = continue_family(u, P, struct('free',[1 2 3 4], ...
        'cons',[1 2 3], 'ds',5e-3, 'dsmax',2e-2, 'dir',+1, 'dircomp',2, 'N',12));
    us = correct_symmetric(sub(k,:)', P, struct('free',[1 3 4]));
    Ss = orbit_stability(us, P);
    % distance of the submitted orbit from the vertical family (in u-space)
    U  = cell2mat(arrayfun(@(m) m.u, fam.(name).vertical, 'UniformOutput', false));
    zz = U(2,:);  ii = find(zz(1:end-1) <= us(2) & zz(2:end) >= us(2), 1);
    if isempty(ii), dfam = NaN;
    else
        w  = (us(2) - zz(ii))/(zz(ii+1) - zz(ii));
        dfam = norm(us - (U(:,ii) + w*(U(:,ii+1) - U(:,ii))));
    end
    fam.(name).submitted = struct('u', us, 'S', Ss, 'dist_to_vertical_family', dfam, ...
        'T_linear_vertical', 2*pi/sqrt((1-P.mu)/abs(xL(L)+P.mu)^3 + P.mu/abs(xL(L)-1+P.mu)^3));
    fprintf('  submitted %s orbit: lmax = %.5f, T = %.6f (linear vertical period %.6f)\n', ...
        name, Ss.lmax, Ss.T, fam.(name).submitted.T_linear_vertical);
    fprintf('  distance to the vertical family (interpolated): %.2e\n', dfam);
end

%% ---- Richardson third-order seeds vs continued families ---------------
fprintf('\n===== Richardson (1980) seeds =====\n');
rich = struct('L',{},'Az_km',{},'seed',{},'corr',{},'R',{},'iter',{});
for L = 1:2
    for Az_km = [8000 15000 25000]
        [us, R] = richardson_halo(L, Az_km, P, +1);
        [uc, ok, info] = correct_symmetric(us, P, struct('free',[1 3 4]));
        rich(end+1) = struct('L',L,'Az_km',Az_km,'seed',us,'corr',uc,'R',R,'iter',info.iter); %#ok<SAGROW>
        fprintf('  L%d Az=%5d km: Newton iters %d, |seed-corrected| = %.2e, Ax = %.0f km\n', ...
            L, Az_km, info.iter, norm(uc - us), R.Ax_km);
    end
end

fprintf('\nTotal time %.1f min\n', toc(t0)/60);
save(fullfile('data','families.mat'), 'fam', 'rich', 'P', 'xL', 'gam');
fprintf('Saved data/families.mat\n');

%% ---- Figures -----------------------------------------------------------
plot_families(fam, P);
