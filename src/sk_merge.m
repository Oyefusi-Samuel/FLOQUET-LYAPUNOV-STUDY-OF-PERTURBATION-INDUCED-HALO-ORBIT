function sk_merge(n)
%SK_MERGE  Combine the n parts written by SK_PART into data/station_keeping.mat
%   and draw the station-keeping figure.
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
opt = sk_options();
for k = 1:n
    Q = load(fullfile('data', sprintf('sk_part_%d_of_%d.mat', k, n)), 'part');
    if k == 1
        sk = Q.part;
        for i = 1:numel(sk)
            sk(i).R.dv_year = nan(opt.N,1); sk(i).R.lost = false(opt.N,1); sk(i).R.nman = zeros(opt.N,1);
        end
    end
    for i = 1:numel(sk)
        idx = Q.part(i).R.samples;
        sk(i).R.dv_year(idx) = Q.part(i).R.dv_year;
        sk(i).R.lost(idx)    = Q.part(i).R.lost;
        sk(i).R.nman(idx)    = Q.part(i).R.nman;
    end
end
for i = 1:numel(sk)
    R = sk(i).R; ok = ~R.lost & ~isnan(R.dv_year);
    v = sort(R.dv_year(ok));
    sk(i).R.mean = mean(v);
    if isempty(v), sk(i).R.p95 = NaN; elseif numel(v) == 1, sk(i).R.p95 = v;
    else, sk(i).R.p95 = interp1(linspace(0,100,numel(v)), v, 95); end
    sk(i).R.opt = opt;
    fprintf('%-48s dv = %8.3f m/s/yr (95%%: %8.3f)  lost %d/%d\n', sk(i).name, sk(i).R.mean, ...
        sk(i).R.p95, sum(R.lost), opt.N);
end
save(fullfile('data','station_keeping.mat'), 'sk', 'opt');
fprintf('Saved data/station_keeping.mat\n');
plot_station_keeping(sk);
end
