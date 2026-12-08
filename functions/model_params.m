function P = model_params(model)
%MODEL_PARAMS  All physical and numerical constants in one place.
%
%   P = model_params()           -> pure CR3BP
%   P = model_params('srp')      -> CR3BP + one perturbation
%   P = model_params({'sun_fixed','srp'}) -> several perturbations
%
%   Perturbation names:
%     'sun_fixed'  Sun's tidal gravity, Sun FIXED in the rotating frame
%                  at angle P.sun.theta0 (the submitted-manuscript model)
%     'bcr4bp'     Sun's tidal gravity, Sun ROTATING with the synodic
%                  period (bicircular restricted four-body problem)
%     'srp'        solar radiation pressure (cannonball); the Sun
%                  direction follows the Sun model in use (fixed or rotating)
%     'j2'         lunar oblateness J2
%     'albedo'     Earth-reflected (Lambert sphere) + Earth infrared
%
%   Units: canonical Earth-Moon units. LU = Earth-Moon distance,
%   TU = 1/mean motion, masses in units of (M_E + M_M).

if nargin < 1 || isempty(model), model = {}; end
if ischar(model), model = {model}; end

% ---- CR3BP ---------------------------------------------------------
P.mu  = 0.0121505856;          % Moon/(Earth+Moon)
P.LU  = 384400;                % km
P.TU  = 375200;                % s   (1/n, rounded as in the manuscript)
P.AU_ms2 = P.LU*1e3 / P.TU^2;  % 1 canonical acceleration in m/s^2

% ---- Sun (bicircular model constants, Jorba et al. 2020) -------------
P.sun.m      = 328900.5614;          % Sun mass / (M_E+M_M)
P.sun.a      = 388.811143;           % Sun distance from E-M barycentre, LU
P.sun.omega  = -0.925195985520347;   % Sun angular rate in rotating frame, 1/TU
P.sun.theta0 = 0;                    % Sun angle at t = 0 (0: Sun on +x axis,
                                     % the placement used in the submitted manuscript)
P.sun.Tsyn   = 2*pi/abs(P.sun.omega);% synodic period, TU (~29.5 d)
P.sun.eps    = 1;                    % homotopy factor on Sun mass (0..1)

% ---- Spacecraft (stated explicitly, as Reviewer 1 asked) -------------
P.sc.AoM = 0.01;     % area-to-mass ratio, m^2/kg (Gateway-class value)
P.sc.Cr  = 1.3;      % radiation-pressure coefficient (1 + specular refl.)

% ---- Radiation -------------------------------------------------------
P.rad.P0     = 4.56e-6;   % solar radiation pressure at 1 AU, N/m^2
P.rad.albedo = 0.30;      % Earth Bond albedo (Knocke et al. 1988 mean)
P.rad.RE_km  = 6378.137;  % Earth radius, km

% ---- Moon J2 ----------------------------------------------------------
P.j2.J2    = 2.0323e-4;   % lunar J2 (GRAIL, unnormalised)
P.j2.RM_km = 1737.4;      % lunar reference radius, km

% ---- Integration -------------------------------------------------------
P.ode.RelTol = 1e-12;
P.ode.AbsTol = 1e-12;

% ---- Active perturbations ---------------------------------------------
P.model = model;          % query with has_pert(P, 'name')
end
