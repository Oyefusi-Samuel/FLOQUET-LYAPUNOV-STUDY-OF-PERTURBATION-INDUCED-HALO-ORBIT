function [tr, Xr] = ms_reference(o, P1)
%MS_REFERENCE  Dense reference trajectory of a resonant bicircular orbit over
%   its full period, built from the converged multiple-shooting patch points
%   (first half) and the mirror symmetry X(2Th - t) = R X(t) (second half).
%   One long integration would drift off a strongly unstable orbit.
Z  = o.Z;  Th = o.u(4);
n  = (numel(Z) - 3)/6 + 1;
tk = linspace(0, Th, n+1);
P1.sun.eps = 1;
tr = []; Xr = [];
for k = 1:n
    if k == 1, Xk = [Z(1); 0; Z(2); 0; Z(3); 0]; else, Xk = Z(3+6*(k-2)+(1:6)); end
    [~,~,t,X] = propagate(Xk, tk(k), tk(k+1), P1, false);
    if k > 1, t = t(2:end); X = X(2:end,:); end
    tr = [tr; t]; Xr = [Xr; X]; %#ok<AGROW>
end
R  = [1 -1 1 -1 1 -1];
t2 = 2*Th - flipud(tr(1:end-1));
X2 = flipud(Xr(1:end-1,:)) .* R;
tr = [tr; t2]; Xr = [Xr; X2];
end
