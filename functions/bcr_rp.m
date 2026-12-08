function rp = bcr_rp(o)
%BCR_RP  Perilune radius (km) of a resonant bicircular orbit, measured on the
%   trajectory rebuilt from its converged patch points (MS_REFERENCE), not on
%   one long integration that drifts off a strongly unstable orbit.
P0 = model_params();
P1 = model_params([{'bcr4bp'}, o.extra]);  P1.sun.theta0 = o.theta0;
[~, Xr] = ms_reference(o, P1);
rp = min(sqrt(sum((Xr(:,1:3) - [1 - P0.mu, 0, 0]).^2, 2)))*P0.LU;
end
