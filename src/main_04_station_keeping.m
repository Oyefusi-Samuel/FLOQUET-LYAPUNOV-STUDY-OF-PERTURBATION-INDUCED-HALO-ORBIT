%% MAIN_04_STATION_KEEPING  Station-keeping cost (m/s per year)
%
%  Answers Reviewer 1 (main 6) and Reviewer 3 (main 1): mission statements
%  ("fewer corrections", Gateway) need a control and navigation-error study,
%  not a smaller eigenvalue. This script computes the yearly dv of
%  x-axis-crossing control (see SK_MONTECARLO) with stated error levels and
%  a fixed random seed, for:
%    - CR3BP orbits: L1/L2 halos (Az ~ 10,000 km), L1 5:2, L2 2:1 and the
%      L2 9:2 NRHO, the L3 vertical orbit of the first submission and an L3 halo
%    - the same resonant orbits as periodic orbits of the bicircular
%      model + SRP (Sun at theta0 = 0 and pi), with the truth model equal to
%      the reference model.
%  External check: published NRHO costs are of order 0.1-1 m/s/yr for this
%  kind of controller and error level (Guzzetti et al. 2017; Davis et al. 2017).
%
%  Input : data/families.mat, data/bicircular.mat
%  Output: data/station_keeping.mat, figure fig_station_keeping
clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root, 'setup_paths.m'));  cd(root);
% Single-window run. For several MATLAB windows at once see SK_PART.
sk_part(1, 1);
sk_merge(1);
