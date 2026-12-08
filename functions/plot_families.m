function plot_families(fam, P)
%PLOT_FAMILIES  Figures for Section 3 of the revised manuscript.
%   fig_families_3d          halo families at L1, L2, L3 (every few members)
%   fig_family_stability     largest multiplier and nu2 along the halo families
%   fig_submitted_orbits     submitted L1/L3 orbits on the vertical families
LU = P.LU;
rM = [1 - P.mu, 0, 0]*LU;  rE = [-P.mu, 0, 0]*LU;
col = lines(3);

% ---- 1. 3-D families ----------------------------------------------------
f = figure('Position', [50 50 1200 380]);
for L = 1:3
    name = sprintf('L%d', L);
    H = fam.(name).halo;
    subplot(1,3,L); hold on; grid on; box on;
    idx = unique(round(linspace(1, numel(H), min(10, numel(H)))));
    for i = idx
        [~,~,~,Xt] = propagate(H(i).S.X0, 0, H(i).S.T, P, false);
        plot3(Xt(:,1)*LU, Xt(:,2)*LU, Xt(:,3)*LU, 'Color', col(L,:), 'LineWidth', 0.8);
    end
    if L < 3, plot3(rM(1), rM(2), rM(3), 'k.', 'MarkerSize', 14);
    else,     plot3(rE(1), rE(2), rE(3), 'b.', 'MarkerSize', 14); end
    xlabel('$x$ (km)'); ylabel('$y$ (km)'); zlabel('$z$ (km)');
    title(sprintf('%s halo family', name)); axis equal; view(35, 20);
end
save_fig(f, 'fig_families_3d');

% ---- 2. stability along the halo families ------------------------------
f = figure('Position', [50 50 1100 400]);
subplot(1,2,1); hold on; grid on; box on;
for L = 1:3
    H = fam.(sprintf('L%d', L)).halo;
    Az = arrayfun(@(m) m.Az, H)*LU;
    le = arrayfun(@(m) m.S.Lexp, H);
    plot(Az, le, '.-', 'Color', col(L,:), 'DisplayName', sprintf('L%d halo', L));
end
set(gca, 'XScale', 'log');
xlabel('out-of-plane amplitude $A_z$ (km)');
ylabel('$\ln|\rho_{\max}|/T$ (TU$^{-1}$)'); legend('Location', 'best');
title('Instability rate per unit time');
subplot(1,2,2); hold on; grid on; box on;
for L = 1:2
    H = fam.(sprintf('L%d', L)).halo;
    rp = arrayfun(@(m) m.rp, H)*LU;
    n1 = arrayfun(@(m) m.S.nu1, H); n2 = arrayfun(@(m) m.S.nu2, H);
    semilogx(rp, n1, '-',  'Color', col(L,:), 'DisplayName', sprintf('L%d $\\nu_1$', L));
    semilogx(rp, n2, '--', 'Color', col(L,:), 'DisplayName', sprintf('L%d $\\nu_2$', L));
end
set(gca, 'XScale', 'log', 'XDir', 'reverse');
yline(1, 'k:', 'HandleVisibility', 'off'); yline(-1, 'k:', 'HandleVisibility', 'off');
ylim([-6 10]);
xlabel('perilune radius $r_p$ (km)'); ylabel('stability index');
legend('Location', 'best'); title('Stability indices towards the NRHOs');
save_fig(f, 'fig_family_stability');

% ---- 3. submitted orbits on the vertical families ----------------------
f = figure('Position', [50 50 1000 400]);
k = 0;
for L = [1 3]
    k = k + 1; name = sprintf('L%d', L);
    subplot(1,2,k); hold on; grid on; box on;
    V = fam.(name).vertical;
    for i = 1:2:numel(V)
        [~,~,~,Xt] = propagate(V(i).S.X0, 0, V(i).S.T, P, false);
        plot(Xt(:,2)*LU, Xt(:,3)*LU, 'Color', [0.6 0.6 0.6]);
    end
    Ss = fam.(name).submitted.S;
    [~,~,~,Xs] = propagate(Ss.X0, 0, Ss.T, P, false);
    plot(Xs(:,2)*LU, Xs(:,3)*LU, 'r', 'LineWidth', 1.8);
    xlabel('$y$ (km)'); ylabel('$z$ (km)');
    title(sprintf('%s: submitted orbit (red) on the vertical Lyapunov family', name));
end
save_fig(f, 'fig_submitted_orbits');
end
