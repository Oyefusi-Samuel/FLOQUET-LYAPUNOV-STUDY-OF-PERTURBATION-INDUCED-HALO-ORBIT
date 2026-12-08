%RUN_ALL_ANALYSIS  Reproduce every result of the revised paper.
%   >> run_all_analysis
%   Runs the stages in order; each stage saves its data in data/ and its
%   figures in results/figures/. make_tables writes results/tables/, which
%   the LaTeX manuscript reads. Typical run time on a laptop (MATLAB,
%   ode113): stage 1 ~5 min, 2 ~15 min, 3 ~1-2 h, 4 ~1-3 h, 5 ~5 min.
%   Each stage can also be run on its own, e.g. run('src/main_03_bicircular.m').
root = fileparts(mfilename('fullpath'));
stages = {'main_01_orbit_families', 'main_02_perturbed_orbits', 'main_03_bicircular', ...
          'main_04_station_keeping', 'main_05_numerical_checks', 'make_tables'};
if ~exist(fullfile(root,'results'),'dir'), mkdir(fullfile(root,'results')); end
diary(fullfile(root, 'results', 'run_log.txt'));
for k = 1:numel(stages)
    fprintf('\n\n######## %s ########\n', stages{k});
    t = tic;
    run(fullfile(root, 'src', [stages{k} '.m']));
    fprintf('######## %s done in %.1f min ########\n', stages{k}, toc(t)/60);
end
diary off
