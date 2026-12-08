function [u, ok, info] = correct_symmetric(u, P, spec)
%CORRECT_SYMMETRIC  Newton corrector for orbits symmetric about the xz-plane.
%
%   Initial state  X0 = [x0, 0, z0, 0, vy0, 0]   (perpendicular xz-crossing)
%   Unknown vector u  = [x0, z0, vy0, Th]          (Th = half period)
%   Residual       F  = [y, vx, vz] at t = Th      (second perpendicular crossing)
%
%   By the mirror symmetry (x,y,z,t) -> (x,-y,z,-t) of the CR3BP, F = 0
%   implies X(2Th) = X(0): the orbit is periodic with period T = 2 Th.
%   The same symmetry holds for the fixed-Sun models with the Sun on the
%   x-axis (theta0 = 0 or pi), and for the bicircular model when
%   theta0 = 0 or pi and Th is a multiple of half the synodic period.
%
%   spec.free : indices of u that Newton may change, e.g. [1 3 4]
%               (fixed z0)  or [2 3 4] (fixed x0) or [1 3] (fixed Th)
%   spec.cons : residual components to enforce, subset of {1,2,3}
%               (planar orbits use [1 2])
%   spec.tol  : default 1e-11;  spec.maxit : default 25
%   spec.tol_floor : default 1e-9. Over long arcs the integration error is
%               amplified by the orbit's instability, so the residual can
%               stall above tol. The orbit is accepted when the residual
%               is below tol_floor AND Newton has stopped improving it.
%
%   Jacobian dF/du comes from the STM (columns x0, z0, vy0 of Phi(Th,0))
%   and the vector field at Th (column Th). No finite differences.
if ~isfield(spec,'tol'),   spec.tol = 1e-11; end
if ~isfield(spec,'maxit'), spec.maxit = 25;  end
if ~isfield(spec,'cons'),  spec.cons = [1 2 3]; end
if ~isfield(spec,'tol_floor'), spec.tol_floor = 1e-9; end
rows = [2 4 6]; rows = rows(spec.cons);
u = u(:); ok = false; hist = [];
for it = 1:spec.maxit
    X0 = [u(1); 0; u(2); 0; u(3); 0];
    [Xh, Phi] = propagate(X0, 0, u(4), P, true);
    F  = Xh(rows);
    hist(end+1) = norm(F); %#ok<AGROW>
    if norm(F) < spec.tol, ok = true; break; end
    if it > 2 && hist(end) < spec.tol_floor && hist(end) > 0.5*hist(end-1)
        ok = true; break;                       % stalled at the numerical floor
    end
    if it > 4 && hist(end) > 10*min(hist), break; end   % diverging
    f  = dyn_rhs(u(4), Xh, P);
    DF = [Phi(rows, [1 3 5]), f(rows)];
    D  = DF(:, spec.free);
    if size(D,1) == size(D,2)
        du = -D \ F;
    else
        du = -pinv(D) * F;           % minimum-norm step
    end
    % simple step limiter for robustness far from convergence
    s = 1; mx = max(abs(du));
    if mx > 0.05, s = 0.05/mx; end
    u(spec.free) = u(spec.free) + s*du;
end
info.iter = numel(hist); info.res = hist;
end
