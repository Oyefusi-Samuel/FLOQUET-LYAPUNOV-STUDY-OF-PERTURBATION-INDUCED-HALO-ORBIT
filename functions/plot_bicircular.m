function plot_bicircular(resA, resB, P)
%PLOT_BICIRCULAR  Figures for the moving-Sun section.
%   fig_bcr4bp_orbits : resonant orbits, CR3BP (grey) vs bicircular (colour)
%   fig_solar_phase   : one-month finite-time exponent vs initial Sun angle
LU = P.LU;
ok = cellfun(@(o) o.ok && ~bcr_jumped(o), resA);
A  = resA(ok);
% keep the gravity-only cases with theta0 = 0 for the orbit figure
sel = A(cellfun(@(o) isempty(o.extra) && o.theta0 == 0 && strcmp(o.cross, 'A'), A));
if ~isempty(sel)
    f = figure('Position', [50 50 300*numel(sel) 320]);
    for k = 1:numel(sel)
        o = sel{k};
        subplot(1, numel(sel), k); hold on; grid on; box on;
        plot3(o.Xc(:,1)*LU, o.Xc(:,2)*LU, o.Xc(:,3)*LU, 'Color', [0.6 0.6 0.6]);
        P1 = model_params([{'bcr4bp'}, o.extra]);  P1.sun.theta0 = o.theta0;
        [~, Xt] = ms_reference(o, P1);            % rebuilt from the patch points
        plot3(Xt(:,1)*LU, Xt(:,2)*LU, Xt(:,3)*LU, 'LineWidth', 1);
        plot3((1-P.mu)*LU, 0, 0, 'k.', 'MarkerSize', 12);
        title(o.tag); xlabel('$x$ (km)'); ylabel('$y$ (km)'); zlabel('$z$ (km)');
        axis equal; view(35, 20);
    end
    save_fig(f, 'fig_bcr4bp_orbits');
end

if isempty(resB), return; end
f = figure('Position', [50 50 1000 380]); hold on; grid on; box on;
col = lines(numel(resB));
for b = 1:numel(resB)
    r = resB(b);
    rel = 100*(r.ftle - r.ftle_cr3bp)/r.ftle_cr3bp;
    plot(r.phase*180/pi, rel, 'o-', 'Color', col(b,:), 'DisplayName', r.name);
end
yline(0, 'k:', 'HandleVisibility', 'off');
xlabel('Sun angle at $t=0$, $\theta_0$ (deg)');
ylabel('change in one-month FTLE vs CR3BP (\%)');
legend('Location', 'bestoutside'); xlim([0 330]);
title('Bicircular model + SRP: finite-time exponent over one synodic month');
save_fig(f, 'fig_solar_phase');
end
