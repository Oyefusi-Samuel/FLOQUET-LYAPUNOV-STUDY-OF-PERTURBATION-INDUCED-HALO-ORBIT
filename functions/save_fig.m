function save_fig(fig, name)
%SAVE_FIG  Save a figure as PDF (300 dpi, for LaTeX) and PNG (for quick look)
%   into results/figures/. Fonts are LaTeX-interpreted so symbols such as
%   \dot{x} render correctly (Reviewer 1, minor 15).
outdir = fullfile('results', 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end
% journal style: white background whatever the MATLAB desktop theme
try, theme(fig, 'light'); catch, end
set(fig, 'Color', 'w');
ax = findall(fig, 'Type', 'axes');
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', 'GridColor', [0.15 0.15 0.15]);
set(findall(fig, 'Type', 'legend'), 'Color', 'w', 'TextColor', 'k', 'EdgeColor', 'k');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 10);
if exist('exportgraphics', 'file')
    exportgraphics(fig, fullfile(outdir, [name '.pdf']), 'ContentType', 'image', 'Resolution', 300);
    exportgraphics(fig, fullfile(outdir, [name '.png']), 'Resolution', 200);
else
    print(fig, fullfile(outdir, [name '.pdf']), '-dpdf');
    print(fig, fullfile(outdir, [name '.png']), '-dpng', '-r200');
end
close(fig);
end
