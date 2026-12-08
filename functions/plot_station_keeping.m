function plot_station_keeping(sk)
%PLOT_STATION_KEEPING  Yearly dv, mean and 95th percentile.
f = figure('Position', [50 50 900 420]); hold on; grid on; box on;
mu_ = arrayfun(@(s) s.R.mean, sk); p95 = arrayfun(@(s) s.R.p95, sk);
barh(mu_); errorbar(mu_, 1:numel(sk), zeros(size(mu_)), p95 - mu_, 'horizontal', 'k.');
set(gca, 'YTick', 1:numel(sk), 'YTickLabel', {sk.name}, 'XScale', 'log', ...
    'TickLabelInterpreter', 'none');
xlabel('station-keeping $\Delta v$ (m/s per year), mean and 95th percentile');
save_fig(f, 'fig_station_keeping');
end
