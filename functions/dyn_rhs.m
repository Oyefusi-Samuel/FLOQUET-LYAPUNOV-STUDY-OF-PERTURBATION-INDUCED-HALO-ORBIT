function dX = dyn_rhs(t, X, P)
%DYN_RHS  Equations of motion (6 states) or motion + variational
%   equations (42 states: state + 6x6 STM, column-major).
%   CR3BP part and its Jacobian are analytic; the Jacobian of the small
%   perturbing accelerations is taken by central differences.
mu = P.mu;
r  = X(1:3); v = X(4:6);
x = r(1); y = r(2); z = r(3);
r1 = sqrt((x+mu)^2 + y^2 + z^2);
r2 = sqrt((x-1+mu)^2 + y^2 + z^2);
acc = [ 2*v(2) + x - (1-mu)*(x+mu)/r1^3 - mu*(x-1+mu)/r2^3;
       -2*v(1) + y - (1-mu)*y/r1^3      - mu*y/r2^3;
                   - (1-mu)*z/r1^3      - mu*z/r2^3 ];
if ~isempty(P.model)
    acc = acc + pert_accel(t, r, P);
end
if numel(X) == 6
    dX = [v; acc];
    return
end
% ----- variational equations: dPhi/dt = A(t) Phi, Phi(t0) = I6 ----------
G = cr3bp_gravity_gradient(r, mu);
if ~isempty(P.model)
    h = 1e-6;
    for j = 1:3
        e = zeros(3,1); e(j) = h;
        G(:,j) = G(:,j) + (pert_accel(t, r+e, P) - pert_accel(t, r-e, P))/(2*h);
    end
end
Om = [0 2 0; -2 0 0; 0 0 0];
A  = [zeros(3) eye(3); G Om];
Phi = reshape(X(7:42), 6, 6);
dX = [v; acc; reshape(A*Phi, 36, 1)];
end

function G = cr3bp_gravity_gradient(r, mu)
% Second derivatives of the CR3BP effective potential U(x,y,z).
x = r(1); y = r(2); z = r(3);
d1 = [x+mu; y; z];    r1 = norm(d1);
d2 = [x-1+mu; y; z];  r2 = norm(d2);
G = diag([1 1 0]) ...
    - (1-mu)/r1^3*eye(3) + 3*(1-mu)/r1^5*(d1*d1') ...
    - mu/r2^3*eye(3)     + 3*mu/r2^5*(d2*d2');
end
