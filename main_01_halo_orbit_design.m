%% Main 01: Halo Orbit Initial Approximation and Differential Correction
% 
% Designs halo orbits around L1, L2, L3 Lagrange points using:
% 1. Third-order Richardson analytical approximation (initial guess)
% 2. Single-shooting differential correction (numerical refinement)
% 3. Half-period symmetry enforcement: y(T/2)=0, vx(T/2)=0, vz(T/2)=0
%
% Author: Sam Oyefusi
% Date: August 2025
%
% Output: data/refined_orbits.mat
%   - orbits: cell array of trajectories
%   - orbit_states: refined initial conditions [x y z vx vy vz T Ax Az err]
%   - periods: orbital periods
%   - convergence_data: convergence history

clc; clear all; close all;

%% System Parameters
mu = 0.0121505856;          % Earth-Moon mass ratio
LU = 384400;                % Length unit (km)
TU = 375200;                % Time unit (s)

%% Halo Orbit Configuration
lagrange_points = [0.836915, 1.155680, -1.005062];  % L1, L2, L3 positions
Az_km_list = [3844, 7688, 11532];                   % z-amplitudes (km)
LP_list = [1, 2, 3];                                % Which Lagrange points

%% Add paths and create directories
% Determine script location and set working directories
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end

% Navigate to project root if in src/
if endsWith(script_dir, 'src')
    cd(fileparts(script_dir));
end

% Create necessary directories
if ~exist('data', 'dir'), mkdir('data'); end
if ~exist('results/orbit_plots', 'dir'), mkdir('results/orbit_plots'); end

% Add function paths
addpath(genpath('functions'));

%% Design halo orbits
fprintf('\n%s\n', repmat('=', 1, 80));
fprintf('HALO ORBIT REFINEMENT - SINGLE-SHOOTING METHOD\n');
fprintf('%s\n\n', repmat('=', 1, 80));

orbits = cell(3, 1);
orbit_states = [];
periods = [];
convergence_data = cell(3, 1);

for i = 1:length(LP_list)
    LP = LP_list(i);
    Az_km = Az_km_list(i);
    lp_name = sprintf('L%d', LP);
    
    fprintf('--- Refining %s Halo Orbit ---\n', lp_name);
    fprintf('  Target z-amplitude: %.0f km (%.6f LU)\n', Az_km, Az_km/LU);
    
    Az = Az_km / LU;
    
    % Refine orbit using single-shooting differential correction
    [state0, T, errors] = refine_halo_orbit(LP, mu, Az, LU, TU);
    
    % Integrate full orbit
    options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    [~, state_full] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T], state0, options);
    
    % Extract trajectory
    x = state_full(:, 1); y = state_full(:, 2); z = state_full(:, 3);
    vx = state_full(:, 4); vy = state_full(:, 5); vz = state_full(:, 6);
    
    % Compute amplitudes
    Ax = (max(x) - min(x)) / 2;
    Az_actual = (max(z) - min(z)) / 2;
    
    % Compute errors
    jacobian_error = compute_jacobian_error(state_full, mu);
    periodicity_error = norm(state_full(end, :) - state0');
    
    % Store results
    orbits{i} = state_full;
    orbit_states = [orbit_states; state0', T, Ax, Az_actual, jacobian_error];
    periods = [periods; T];
    convergence_data{i} = errors;
    
    % Output
    fprintf('  Period: %.8f TU (%.2f days)\n', T, T*TU/86400);
    fprintf('  Amplitudes: Ax = %.8f LU, Az = %.8f LU\n', Ax, Az_actual);
    fprintf('  Errors: Periodicity = %.2e, Jacobian = %.2e\n', ...
        periodicity_error, jacobian_error);
    fprintf('  Convergence: %d iterations\n\n', length(errors));
    
    % Plot convergence
    if ~isempty(errors)
        figure('visible', 'off');
        semilogy(1:length(errors), errors, 'b.-', 'LineWidth', 2, 'MarkerSize', 8);
        xlabel('Iteration'); ylabel('||F||');
        title(sprintf('%s Halo Orbit - Differential Correction Convergence', lp_name));
        grid on; yline(1e-10, 'r--', 'LineWidth', 1.5);
        saveas(gcf, sprintf('results/orbit_plots/convergence_%s.jpg', lp_name));
        close;
    end
end

%% Tabular Summary
fprintf('%s\n', repmat('=', 1, 140));
fprintf('REFINED HALO ORBITS - SUMMARY TABLE\n');
fprintf('%s\n', repmat('=', 1, 140));
fprintf('%-4s | %-14s | %-14s | %-14s | %-14s | %-14s | %-14s | %-12s\n', ...
    'LP', 'x0 (LU)', 'y0 (LU)', 'z0 (LU)', 'vx0 (LU/TU)', 'vy0 (LU/TU)', 'vz0 (LU/TU)', 'T (TU)');
fprintf('%s\n', repmat('-', 1, 140));

for i = 1:length(LP_list)
    lp_name = sprintf('L%d', LP_list(i));
    fprintf('%-4s | %14.10f | %14.10f | %14.10f | %14.10f | %14.10f | %14.10f | %12.8f\n', ...
        lp_name, orbit_states(i,1), orbit_states(i,2), orbit_states(i,3), ...
        orbit_states(i,4), orbit_states(i,5), orbit_states(i,6), orbit_states(i,7));
end

fprintf('%s\n', repmat('=', 1, 140));

%% Plot 3D Orbits
figure('Position', [100, 100, 1600, 500]);
colors = ['b', 'r', 'g'];
for i = 1:length(LP_list)
    orbit = orbits{i};
    subplot(1, 3, i);
    plot3(orbit(:, 1), orbit(:, 2), orbit(:, 3), colors(i), 'LineWidth', 1.5);
    title(sprintf('L%d Halo Orbit', LP_list(i)), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('x (LU)'); ylabel('y (LU)'); zlabel('z (LU)');
    grid on; axis equal;
    view(45, 30);
end
sgtitle('Refined Halo Orbits (Single-Shooting Method)', 'FontSize', 14, 'FontWeight', 'bold');
saveas(gcf, 'results/orbit_plots/halo_orbits_3d.jpg');
close;

%% Save Results
save('data/refined_orbits.mat', 'orbits', 'orbit_states', 'periods', 'convergence_data');
fprintf('\n✓ Results saved to data/refined_orbits.mat\n\n');

%% ========== NESTED FUNCTIONS ==========

function [state0, T, errors] = refine_halo_orbit(LP, mu, Az, LU, TU)
    % Single-shooting differential correction for halo orbits
    % Uses half-period symmetry: y(T/2)=0, vx(T/2)=0, vz(T/2)=0
    
    lagrange_points = [0.836915, 1.155680, -1.005062];
    x0 = lagrange_points(LP);
    
    % Richardson third-order approximation for initial guess
    [state0, T_guess] = richardson_guess(LP, mu, Az);
    
    % Differential correction
    tol = 1e-10;
    max_iter = 300;
    errors = [];
    options = odeset('RelTol', 1e-12, 'AbsTol', 1e-12);
    
    for iter = 1:max_iter
        % Single-shooting: integrate only T/2
        [~, sol] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T_guess/2], state0, options);
        state_half = sol(end, :)';
        
        % Half-period symmetry conditions
        F = [state_half(2); state_half(4); state_half(6)];  % y, vx, vz at T/2
        err = norm(F);
        errors(end+1) = err;
        
        if err < tol
            break;
        end
        
        % Jacobian via finite differences
        pert = 1e-10;
        dF = zeros(3, 3);
        
        % Perturb x0
        sp = state0; sp(1) = state0(1) + pert;
        [~, solp] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T_guess/2], sp, options);
        Fp = [solp(end,2); solp(end,4); solp(end,6)];
        
        sp = state0; sp(1) = state0(1) - pert;
        [~, solm] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T_guess/2], sp, options);
        Fm = [solm(end,2); solm(end,4); solm(end,6)];
        dF(:, 1) = (Fp - Fm) / (2*pert);
        
        % Perturb vy0
        sp = state0; sp(5) = state0(5) + pert;
        [~, solp] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T_guess/2], sp, options);
        Fp = [solp(end,2); solp(end,4); solp(end,6)];
        
        sp = state0; sp(5) = state0(5) - pert;
        [~, solm] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T_guess/2], sp, options);
        Fm = [solm(end,2); solm(end,4); solm(end,6)];
        dF(:, 2) = (Fp - Fm) / (2*pert);
        
        % Perturb T
        [~, solp] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 (T_guess+pert)/2], state0, options);
        Fp = [solp(end,2); solp(end,4); solp(end,6)];
        
        [~, solm] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 (T_guess-pert)/2], state0, options);
        Fm = [solm(end,2); solm(end,4); solm(end,6)];
        dF(:, 3) = (Fp - Fm) / (2*pert);
        
        % Newton step with line search
        dx = -dF \ F;
        alpha = 1.0;
        
        for k = 1:5
            state0_new = state0;
            state0_new([1, 5]) = state0([1, 5]) + alpha * dx(1:2);
            T_new = T_guess + alpha * dx(3);
            
            [~, sol_new] = ode45(@(t, y) cr3bp_ode(t, y, mu), [0 T_new/2], state0_new, options);
            F_new = [sol_new(end,2); sol_new(end,4); sol_new(end,6)];
            err_new = norm(F_new);
            
            if err_new < err || k == 5
                state0 = state0_new;
                T_guess = T_new;
                break;
            end
            alpha = alpha / 2;
        end
    end
    
    T = T_guess;
end

function [state0, T_guess] = richardson_guess(LP, mu, Az)
    % Richardson's third-order approximation
    lagrange_points = [0.836915, 1.155680, -1.005062];
    x0 = lagrange_points(LP);
    
    % Compute Floquet exponent
    r1 = abs(x0 + mu);
    r2 = abs(x0 - 1 + mu);
    c2 = (1 - mu)/r1^3 + mu/r2^3;
    
    a = 1; b = 2 - c2; c = (1 + 2*c2)*(1 - c2);
    disc = b^2 - 4*a*c;
    root = (-b - sqrt(disc)) / (2*a);
    lambda = sqrt(-root);
    T_guess = 2 * pi / lambda;
    
    % Amplitude corrections
    if LP == 1
        x0 = x0 - 0.1 * Az;
        vy0 = 0.1 * Az;
    elseif LP == 2
        x0 = x0 + 0.05 * Az;
        vy0 = -0.01 * Az;
    else
        x0 = x0 + 0.05 * Az;
        vy0 = 0.01 * Az;
    end
    
    state0 = [x0; 0; Az; 0; vy0; 0];
end

function dydt = cr3bp_ode(~, y, mu)
    % Circular Restricted Three-Body Problem equations of motion
    x = y(1); yv = y(2); z = y(3);
    vx = y(4); vy = y(5); vz = y(6);
    
    r1 = sqrt((x + mu)^2 + yv^2 + z^2);
    r2 = sqrt((x - 1 + mu)^2 + yv^2 + z^2);
    
    ax = 2*vy + x - (1 - mu)*(x + mu)/r1^3 - mu*(x - 1 + mu)/r2^3;
    ay = -2*vx + yv - (1 - mu)*yv/r1^3 - mu*yv/r2^3;
    az = -((1 - mu)/r1^3 + mu/r2^3)*z;
    
    dydt = [vx; vy; vz; ax; ay; az];
end

function jacobian_error = compute_jacobian_error(state, mu)
    % Compute Jacobi constant conservation error
    x = state(:,1); y = state(:,2); z = state(:,3);
    vx = state(:,4); vy = state(:,5); vz = state(:,6);
    r1 = sqrt((x + mu).^2 + y.^2 + z.^2);
    r2 = sqrt((x - 1 + mu).^2 + y.^2 + z.^2);
    U = 0.5*(x.^2 + y.^2) + (1 - mu)./r1 + mu./r2;
    C = 2*U - (vx.^2 + vy.^2 + vz.^2);
    jacobian_error = max(abs(C - C(1)));
end