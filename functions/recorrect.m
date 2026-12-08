function [u1, ok, info] = recorrect(u0, P1, free)
%RECORRECT  Re-solve a periodic orbit inside a perturbed model.
%
%   u0   : converged orbit [x0, z0, vy0, Th] of the reference model
%   P1   : perturbed model (see MODEL_PARAMS)
%   free : unknowns the corrector may change (default [1 3 4]: z0 fixed,
%          so the perturbed orbit is compared at the same out-of-plane
%          crossing coordinate as the unperturbed one)
%
%   The Sun's tidal term is large near L3, so when the Sun is active and
%   a direct correction fails, the Sun mass is switched on gradually
%   (homotopy eps = 0 -> 1, Gao et al. 2022; Jorba-Cusco et al. 2021).
if nargin < 3, free = [1 3 4]; end
spec = struct('free', free, 'tol', 1e-11, 'maxit', 30);
[u1, ok, info] = correct_symmetric(u0, P1, spec);
info.homotopy = 0;
sunOn = has_pert(P1,'sun_fixed') || has_pert(P1,'bcr4bp');
if ok || ~sunOn, return; end
% ---- homotopy on the Sun mass ------------------------------------------
u1 = u0; Ph = P1;
for e = [0.1 0.2 0.35 0.5 0.65 0.8 0.9 1.0]
    Ph.sun.eps = e;
    [u1, ok, info] = correct_symmetric(u1, Ph, spec);
    if ~ok, break; end
end
info.homotopy = 1;
end
