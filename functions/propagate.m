function [Xf, Phi, t, Xt] = propagate(X0, t0, tf, P, withSTM)
%PROPAGATE  Integrate the model from t0 to tf.
%   [Xf, Phi]        = propagate(X0, t0, tf, P, true)   final state + STM
%   [Xf, ~, t, Xt]   = propagate(X0, t0, tf, P, false)  with trajectory
%   Uses ode113 (Adams-Bashforth-Moulton) when available, else ode45.
if nargin < 5, withSTM = false; end
X0 = X0(:);
if withSTM
    Y0 = [X0(1:6); reshape(eye(6), 36, 1)];   % Phi(t0,t0) = I6
else
    Y0 = X0(1:6);
end
opts = odeset('RelTol', P.ode.RelTol, 'AbsTol', P.ode.AbsTol);
if exist('ode113', 'file') || exist('ode113', 'builtin')
    [t, Y] = ode113(@(tt,yy) dyn_rhs(tt, yy, P), [t0 tf], Y0, opts);
else
    [t, Y] = ode45(@(tt,yy) dyn_rhs(tt, yy, P), [t0 tf], Y0, opts);
end
Xf = Y(end, 1:6)';
if withSTM
    Phi = reshape(Y(end, 7:42), 6, 6);
else
    Phi = [];
end
Xt = Y(:, 1:6);
end
