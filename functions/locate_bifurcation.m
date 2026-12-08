function [ub, nub] = locate_bifurcation(fam, P)
%LOCATE_BIFURCATION  Planar orbit where the out-of-plane index nu2 crosses +1
%   (the halo bifurcation). Brackets the crossing in FAM, then refines by
%   secant iterations on x0 with the planar corrector (x0 fixed).
nu = arrayfun(@(m) m.S.nu2, fam) - 1;
k  = find(nu(1:end-1).*nu(2:end) < 0, 1);
if isempty(k), error('no nu2 = 1 crossing in this family segment'); end
a = fam(k).u;  b = fam(k+1).u;  fa = nu(k);  fb = nu(k+1);
spec = struct('free',[3 4],'cons',[1 2]);
for it = 1:30
    uc = a + (b - a) * fa/(fa - fb);            % secant/regula falsi in u
    [uc, ok] = correct_symmetric(uc, P, spec);
    if ~ok, error('planar corrector failed during bifurcation search'); end
    S  = orbit_stability(uc, P);  fc = S.nu2 - 1;
    if abs(fc) < 1e-9 || abs(b(1)-a(1)) < 1e-12, break; end
    if sign(fc) == sign(fa), a = uc; fa = fc; else, b = uc; fb = fc; end
end
ub = uc; nub = fc + 1;
end
