function plot_perturbed(res, models, P)
%PLOT_PERTURBED  Figures for the autonomous-perturbation section.
%   fig_perturbed_families : |relative change of rho_max| after re-correction,
%                            along each halo family, one curve per model
%                            (filled marker = increase, open = decrease)
%   fig_artefact           : submitted method vs re-corrected orbits for the
%                            three orbits of the first submission
names = {'L1 halo', 'L2 halo', 'L3 halo'};
col = lines(numel(models));
f = figure('Position', [50 50 1250 380]);
for k = 1:3
    R = res(strcmp({res.name}, names{k}));
    subplot(1,3,k); hold on; grid on; box on;
    if isempty(R), continue; end
    Az = arrayfun(@(r) max(abs(r.u0(2))), R) * P.LU;   % z0 at the crossing
    for m = 1:numel(models)
        d = arrayfun(@(r) r.out(m).drel, R);
        h = semilogy(Az, abs(d), '-', 'Color', col(m,:), 'DisplayName', models(m).label);
        up = d > 0;
        semilogy(Az(up),  abs(d(up)),  'o', 'Color', col(m,:), 'MarkerFaceColor', col(m,:), 'HandleVisibility','off');
        semilogy(Az(~up), abs(d(~up)), 'o', 'Color', col(m,:), 'HandleVisibility','off');
    end
    set(gca, 'YScale', 'log');
    xlabel('$|z_0|$ at the $xz$-crossing (km)');
    ylabel('$|\Delta\rho_{\max}|/\rho_{\max}$');
    title(names{k});
    if k == 1, legend('Location', 'best'); end
end
save_fig(f, 'fig_perturbed_families');

% ---- submitted-method vs re-corrected (first-submission orbits) --------
R = res(strcmp({res.name}, 'Submitted orbits'));
if isempty(R), return; end
f = figure('Position', [50 50 1100 360]);
lab = {'L1 (vertical)', 'L2 (halo)', 'L3 (vertical)'};
for k = 1:numel(R)
    subplot(1, numel(R), k); hold on; grid on; box on;
    a = 100*[R(k).out.art_rel];  b = 100*[R(k).out.drel];
    bar([a; b]');
    set(gca, 'XTick', 1:numel(models), 'XTickLabel', {models.key});
    ylabel('change in $\rho_{\max}$ (\%)');
    title(lab{k});
    if k == 1, legend({'submitted method', 're-corrected orbit'}, 'Location', 'best'); end
end
save_fig(f, 'fig_artefact');
end
