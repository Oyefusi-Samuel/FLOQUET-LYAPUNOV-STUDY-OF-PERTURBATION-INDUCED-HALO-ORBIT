function refs = sk_build_refs(fam, resA)
%SK_BUILD_REFS  Reference orbits for the station-keeping study (stage 4).
P0 = model_params();
pick = @(F, Az_km) F(find(abs(arrayfun(@(m) m.Az, F)*P0.LU - Az_km) == ...
                          min(abs(arrayfun(@(m) m.Az, F)*P0.LU - Az_km)), 1));
refs = {};
% one burn per revolution at the far xz-crossing (apolune for NRHOs), aimed
% at the next crossing (perilune), as in Guzzetti et al. 2017, for weakly
% unstable orbits (error growth < 5x per revolution); a burn at every
% crossing for the more unstable ones
nper = @(S, Trev) 1 + (exp(S.Lexp*Trev) > 5);   % >5x growth per rev: burn at every crossing
add = @(name, S, P, Trev) struct('name', name, 'X0', S.X0, 'T', S.T, 'Trev', Trev, ...
                                 'P', P, 'per_rev', nper(S, Trev));
m = pick(fam.L1.halo, 10000);  refs{end+1} = add('L1 halo Az~10,000 km (CR3BP)', m.S, P0, m.S.T);
m = pick(fam.L2.halo, 10000);  refs{end+1} = add('L2 halo Az~10,000 km (CR3BP)', m.S, P0, m.S.T);
% (the L3 vertical orbit is not included: its y-extent is only ~90 km, so
%  control at xz-plane crossings is not defined for it)
m = fam.L3.halo(min(3, numel(fam.L3.halo)));  refs{end+1} = add('L3 halo (CR3BP)', m.S, P0, m.S.T);
for k = 1:numel(resA)
    o = resA{k};
    if ~o.ok || bcr_jumped(o) || ~strcmp(o.cross, 'A'), continue; end
    Trev = o.q*P0.sun.Tsyn/o.p;
    if o.theta0 == 0 && isempty(o.extra)
        refs{end+1} = add([o.tag ' (CR3BP)'], o.S_cr3bp, P0, Trev); %#ok<SAGROW>
    end
    if ~isempty(o.extra) && o.theta0 == 0                    % BCR4BP + SRP
        P1 = model_params({'bcr4bp','srp'}); P1.sun.theta0 = o.theta0;
        r = add(sprintf('%s (BCR4BP+SRP, theta0=%.0f deg)', o.tag, o.theta0*180/pi), o.S, P1, Trev);
        [r.tr, r.Xr] = ms_reference(o, P1);
        refs{end+1} = r; %#ok<SAGROW>
    end
end

end
