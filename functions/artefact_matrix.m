function A = artefact_matrix(u0, P1)
%ARTEFACT_MATRIX  The quantity reported in the submitted manuscript:
%   the transition matrix of the PERTURBED model integrated over one
%   UNPERTURBED period from the UNPERTURBED initial state.
%   Kept only to show why those numbers are not Floquet multipliers:
%   A.drift_km is how far that trajectory ends from where it started.
X0 = [u0(1); 0; u0(2); 0; u0(3); 0];
T  = 2*u0(4);
[XT, M] = propagate(X0, 0, T, P1, true);
lam = eig(M);
A.lmax = max(abs(lam));
A.drift_km = norm(XT(1:3) - X0(1:3)) * P1.LU;
A.drift_v  = norm(XT(4:6) - X0(4:6)) * P1.LU/P1.TU;   % km/s
end
