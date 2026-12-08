function sk_part(k, n)
%SK_PART  Run share k of n of the station-keeping Monte Carlo (stage 4).
%   To use several cores without the Parallel Computing Toolbox, open n
%   MATLAB windows and type in window k:   sk_part(k, n)
%   e.g. four windows: sk_part(1,4), sk_part(2,4), sk_part(3,4), sk_part(4,4).
%   When all have finished, in any window:  sk_merge(n)
%   Each Monte-Carlo sample keeps its own random seed, so the merged result
%   is identical to a single run.
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
S1 = load(fullfile('data','families.mat'), 'fam');
S3 = load(fullfile('data','bicircular.mat'), 'resA');
refs = sk_build_refs(S1.fam, S3.resA);
opt = sk_options();
opt.samples = k:n:opt.N;
part = struct('name',{},'R',{});
t0 = tic;
for i = 1:numel(refs)
    r = refs{i};
    R = sk_montecarlo(r, r.P, opt);
    part(end+1) = struct('name', r.name, 'R', R); %#ok<AGROW>
    fprintf('[part %d/%d] %-48s %d samples done  [%.1f min]\n', k, n, r.name, numel(opt.samples), toc(t0)/60);
end
save(fullfile('data', sprintf('sk_part_%d_of_%d.mat', k, n)), 'part', 'opt');
fprintf('Saved data/sk_part_%d_of_%d.mat\n', k, n);
end
