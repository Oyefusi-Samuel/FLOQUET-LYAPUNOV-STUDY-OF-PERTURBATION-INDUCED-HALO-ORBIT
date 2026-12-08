function fam = continue_family(u0, P, spec)
%CONTINUE_FAMILY  Pseudo-arclength continuation of symmetric periodic orbits.
%
%   u0   : a converged orbit [x0, z0, vy0, Th]
%   spec.free  : continued unknowns (e.g. [1 3 4] planar, [1 2 3 4] spatial)
%   spec.cons  : residual components (see CORRECT_SYMMETRIC)
%   spec.ds    : initial arclength step
%   spec.dir   : +1 / -1, initial direction along the tangent
%   spec.N     : maximum number of members
%   spec.stop  : optional handle stop(member) -> true to stop
%   spec.dsmax : maximum step (default 10*ds)
%   spec.dircomp : which component of the free vector sets the direction
%                  of the first step (default 1); its sign = spec.dir
%
%   Every member is a converged periodic orbit; its monodromy matrix is
%   computed by a separate full-period integration (ORBIT_STABILITY).
if ~isfield(spec,'dsmax'), spec.dsmax = 10*spec.ds; end
if ~isfield(spec,'stop'),  spec.stop = @(m) false;  end
if ~isfield(spec,'verbose'), spec.verbose = true;   end
if ~isfield(spec,'dircomp'), spec.dircomp = 1;      end
free = spec.free;  rows = [2 4 6]; rows = rows(spec.cons);
ds = spec.ds;
u  = u0(:);
tprev = [];
fam = struct('u',{},'S',{},'Ax',{},'Az',{},'rp',{});
for n = 1:spec.N
    % ---- tangent from the null space of the constraint Jacobian -------
    D  = jac(u, P, rows, free);
    tn = null(D);  tn = tn(:,1);
    if isempty(tprev)
        c  = tn(spec.dircomp);
        tn = spec.dir * tn * sign(c + (c==0));
    elseif dot(tn, tprev) < 0
        tn = -tn;
    end
    % ---- predictor / corrector ----------------------------------------
    conv = false;
    while ~conv
        up = u;  up(free) = u(free) + ds*tn;
        [uc, conv] = corrector(up, u, tn, P, rows, free);
        if ~conv
            ds = ds/2;
            if ds < spec.ds/64
                warning('continue_family: step too small, stopping at member %d', n-1);
                return
            end
        end
    end
    u = uc; tprev = tn;
    m = describe(u, P);
    fam(end+1) = m; %#ok<AGROW>
    if spec.verbose
        fprintf('  %3d  x0=%.8f z0=%+.8f vy0=%+.8f T=%.6f  lmax=%.4e nu2=%+.5f rp=%.0f km\n', ...
            n, u(1), u(2), u(3), 2*u(4), m.S.lmax, m.S.nu2, m.rp*P.LU);
    end
    if spec.stop(m), break; end
    ds = min(ds*1.3, spec.dsmax);
end
end

% -------------------------------------------------------------------------
function D = jac(u, P, rows, free)
X0 = [u(1); 0; u(2); 0; u(3); 0];
[Xh, Phi] = propagate(X0, 0, u(4), P, true);
f  = dyn_rhs(u(4), Xh, P);
DF = [Phi(rows,[1 3 5]), f(rows)];
D  = DF(:, free);
end

function [u, ok] = corrector(u, ua, tn, P, rows, free)
% Newton on [F(u); tn'(u - up) ] = 0  (pseudo-arclength)
up = u; ok = false;
for it = 1:12
    X0 = [u(1); 0; u(2); 0; u(3); 0];
    [Xh, Phi] = propagate(X0, 0, u(4), P, true);
    F  = Xh(rows);
    g  = tn' * (u(free) - up(free));
    R  = [F; g];
    if norm(R) < 1e-11, ok = true; return; end
    f  = dyn_rhs(u(4), Xh, P);
    DF = [Phi(rows,[1 3 5]), f(rows)];
    J  = [DF(:,free); tn'];
    du = -J \ R;
    if any(~isfinite(du)) || norm(du) > 0.1, return; end
    u(free) = u(free) + du;
end
end

function m = describe(u, P)
m.u = u;
m.S = orbit_stability(u, P);
[~, ~, ~, Xt] = propagate(m.S.X0, 0, m.S.T, P, false);
m.Ax = (max(Xt(:,1)) - min(Xt(:,1)))/2;
m.Az = max(abs(Xt(:,3)));
rM = [1-P.mu, 0, 0];
m.rp = min(sqrt(sum((Xt(:,1:3) - rM).^2, 2)));   % closest approach to Moon
end
