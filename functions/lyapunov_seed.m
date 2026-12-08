function u = lyapunov_seed(xL, P, Ax, kind)
%LYAPUNOV_SEED  Linear seed for the planar ('planar') or vertical
%   ('vertical') Lyapunov orbit of amplitude Ax near the collinear point xL.
%   Returns u = [x0, z0, vy0, Th] for CORRECT_SYMMETRIC.
mu = P.mu;
c2 = (1-mu)/abs(xL+mu)^3 + mu/abs(xL-1+mu)^3;
switch kind
    case 'planar'
        % linearised in-plane centre frequency
        w2 = ((2 - c2) + sqrt((2-c2)^2 + 4*(c2-1)*(1+2*c2)))/2;
        w  = sqrt(w2);
        k  = (w2 + 1 + 2*c2)/(2*w);        % y-amplitude / x-amplitude
        u  = [xL - Ax; 0; k*Ax*w; pi/w];
    case 'vertical'
        % linear vertical oscillation z'' = -c2 z, frequency sqrt(c2)
        nu = sqrt(c2);
        u  = [xL; Ax; 0; pi/nu];
    otherwise
        error('kind must be planar or vertical');
end
end
