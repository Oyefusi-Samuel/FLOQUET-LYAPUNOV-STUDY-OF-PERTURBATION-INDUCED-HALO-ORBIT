function run_all_analysis(first, last)
%RUN_ALL_ANALYSIS  Reproduce every result of the revised paper.
%   >> run_all_analysis        % all stages, in order
%   >> run_all_analysis(3)     % restart from stage 3 (earlier data reused)
%   >> run_all_analysis(2, 3)  % only stages 2 to 3
%   Stage 4 runs automatically in several background MATLAB copies (one per
%   spare CPU core, up to 6) and is merged when they finish; see src/sk_part.m
%   Each stage saves its data in data/ and figures in results/figures/;
%   make_tables writes results/tables/ for the LaTeX manuscript.
%   Typical times (MATLAB, ode113): stage 1 <1 min, 2 ~5-15 min,
%   3 ~0.5-2 h, 4 ~1-3 h, 5 ~5 min.
if nargin < 1, first = 1; end
if nargin < 2, last = 6; end
root = fileparts(mfilename('fullpath'));
stages = {'main_01_orbit_families', 'main_02_perturbed_orbits', 'main_03_bicircular', ...
          'main_04_station_keeping', 'main_05_numerical_checks', 'make_tables'};
if ~exist(fullfile(root,'results'),'dir'), mkdir(fullfile(root,'results')); end
diary(fullfile(root, 'results', 'run_log.txt'));
for k = first:min(last, numel(stages))
    fprintf('\n\n######## %s ########\n', stages{k});
    t = tic;
    if strcmp(stages{k}, 'main_04_station_keeping')
        run_stage4_parallel(root);                         % several MATLAB copies
    else
        run_stage(fullfile(root, 'src', [stages{k} '.m']));   % own workspace
    end
    fprintf('######## %s done in %.1f min ########\n', stages{k}, toc(t)/60);
end
diary off
end

function run_stage(file)
% Each stage script starts with "clear"; running it inside this function
% keeps that from wiping the loop variables above.
run(file);
end

function run_stage4_parallel(root)
% Launch n background MATLAB copies, each running one share of the
% station-keeping Monte Carlo (sk_part), wait for all, then merge.
% Falls back to a single run if the copies cannot be started.
n = max(1, min(6, feature('numcores') - 2));
dataDir = fullfile(root, 'data');  logDir = fullfile(root, 'results', 'sk_logs');
if ~exist(logDir, 'dir'), mkdir(logDir); end
for k = 1:n                                   % remove results of earlier runs
    f = fullfile(dataDir, sprintf('sk_part_%d_of_%d.mat', k, n));
    if exist(f, 'file'), delete(f); end
end
exe = fullfile(matlabroot, 'bin', 'matlab.exe');
if n == 1 || ~exist(exe, 'file')
    fprintf('Running stage 4 in this window.\n');
    addpath(fullfile(root, 'src')); sk_part(1, 1); sk_merge(1); return
end
fprintf('Starting %d background MATLAB copies for stage 4 (logs in results/sk_logs).\n', n);
for k = 1:n
    cmd = sprintf('cd(''%s''); addpath(''src''); sk_part(%d,%d)', root, k, n);
    lg  = fullfile(logDir, sprintf('part_%d_of_%d.log', k, n));
    system(sprintf('start "stage4 part %d" /min "%s" -batch "%s" -logfile "%s"', k, exe, cmd, lg));
end
t0 = tic;
while true
    pause(60);
    done = arrayfun(@(k) exist(fullfile(dataDir, sprintf('sk_part_%d_of_%d.mat', k, n)), 'file') == 2, 1:n);
    failed = false;
    for k = find(~done)
        lg = fullfile(logDir, sprintf('part_%d_of_%d.log', k, n));
        if exist(lg, 'file') && contains(fileread(lg), 'Error'), failed = true; end
    end
    fprintf('  stage 4: %d/%d parts finished  [%.0f min]\n', sum(done), n, toc(t0)/60);
    if all(done), break; end
    if failed
        error('A stage-4 copy stopped with an error; see results/sk_logs. Rerun with run_all_analysis(4).');
    end
end
addpath(fullfile(root, 'src'));
sk_merge(n);
end
