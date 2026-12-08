function a = pert_accel(t, r, P)
%PERT_ACCEL  Sum of the active perturbing accelerations (canonical units).
%   r : 3x1 position in the Earth-Moon rotating frame (origin: barycentre).
%   Every term is written with explicit vector origins (Reviewer 1, minor 7):
%     rE = (-mu,0,0) Earth,  rM = (1-mu,0,0) Moon,  rs = Sun (sun_state).
a = zeros(3,1);
if isempty(P.model), return; end
mu = P.mu;
rE = [-mu; 0; 0];
rM = [1-mu; 0; 0];
sunOn = has_pert(P,'sun_fixed') || has_pert(P,'bcr4bp');
needSun = sunOn || has_pert(P,'srp') || has_pert(P,'albedo');
if needSun, rs = sun_state(t, P); end

% --- Sun tidal gravity (indirect term included), Simo et al. 1995 -------
%     a = -m_s (r - r_s)/|r - r_s|^3  -  m_s r_s / a_s^3
if sunOn
    ms = P.sun.eps * P.sun.m;
    d  = r - rs;
    a  = a - ms * d / norm(d)^3 - ms * rs / P.sun.a^3;
end

% Radiation-pressure acceleration at 1 AU, canonical units
k1AU = P.sc.Cr * P.rad.P0 * P.sc.AoM / P.AU_ms2;

% --- Solar radiation pressure (cannonball, no eclipses) ------------------
%     a = k_1AU * a_s^2 * (r - r_s)/|r - r_s|^3   (directed away from the Sun)
if has_pert(P,'srp')
    d = r - rs;
    a = a + k1AU * P.sun.a^2 * d / norm(d)^3;
end

% --- Lunar J2 (Moon spin axis along z) -----------------------------------
%     a = -(3/2) mu J2 R^2 / rho^5 [x(1-5z^2/rho^2), y(1-5z^2/rho^2), z(3-5z^2/rho^2)]
if has_pert(P,'j2')
    d   = r - rM;  rho = norm(d);
    R   = P.j2.RM_km / P.LU;
    q   = 5*d(3)^2/rho^2;
    a   = a - 1.5*mu*P.j2.J2*R^2/rho^5 * [d(1)*(1-q); d(2)*(1-q); d(3)*(3-q)];
end

% --- Earth albedo (Lambert sphere) + Earth infrared ----------------------
%  Reflected flux at the spacecraft: (2/3) A S (R/rho)^2 Phi(alpha),
%      Phi(alpha) = (sin(alpha) + (pi-alpha) cos(alpha)) / pi
%  Emitted (IR) flux, Earth in radiative balance: (1-A)/4 S (R/rho)^2
%  alpha = Sun-Earth-spacecraft phase angle. Both act along the Earth->sc
%  direction (point-source approximation; cf. Knocke et al. 1988).
if has_pert(P,'albedo')
    d   = r - rE;  rho = norm(d);  dh = d/rho;
    sh  = (rs - rE)/norm(rs - rE);
    al  = acos(max(-1,min(1, dot(sh, dh))));
    Phi = (sin(al) + (pi - al)*cos(al))/pi;
    RE  = P.rad.RE_km / P.LU;
    A   = P.rad.albedo;
    a   = a + k1AU * (RE/rho)^2 * ((2/3)*A*Phi + (1-A)/4) * dh;
end
end
