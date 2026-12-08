function save_fig(fig, name)
%SAVE_FIG  Save a figure as vector PDF (for LaTeX) and PNG (for quick look)
%   into results/figures/. Fonts are LaTeX-interpreted so symbols such as
%   \dot{x} render correctly (Reviewer 1, minor 15).
outdir = fullfile('results', 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end
set(findall(fig, '-property', 'FontSize'), 'FontSize', 10);
if exist('exportgraphics', 'file')
    exportgraphics(fig, fullfile(outdir, [name '.pdf']), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(outdir, [name '.png']), 'Resolution', 200);
else
    print(fig, fullfile(outdir, [name '.pdf']), '-dpdf');
    print(fig, fullfile(outdir, [name '.png']), '-dpng', '-r200');
end
close(fig);
end
