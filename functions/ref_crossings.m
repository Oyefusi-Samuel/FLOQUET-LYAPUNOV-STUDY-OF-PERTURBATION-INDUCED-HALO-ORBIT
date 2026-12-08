function vxc = ref_crossings(tr, Xr)
%REF_CROSSINGS  vx of a periodic reference at its successive y = 0 crossings
%   over one period, starting with the crossing at t = 0 (the crossing at
%   t = T, which repeats it, is not counted).
y = Xr(:,2);  T = tr(end);
k = find(y(1:end-1).*y(2:end) < 0 & tr(2:end) < T - 1e-6);
vx = zeros(numel(k),1);
for i = 1:numel(k)
    j = k(i); w = y(j)/(y(j) - y(j+1));
    vx(i) = Xr(j,4) + w*(Xr(j+1,4) - Xr(j,4));
end
vxc = [Xr(1,4); vx];
end
