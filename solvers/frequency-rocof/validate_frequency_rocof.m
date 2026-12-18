%% AIR GridLab — Solver 01 Validation Script (MATLAB ode45 Reference)
% Validates the browser RK4 Frequency, Inertia & RoCoF Sandbox across
% three benchmark cases: Nominal, Low-Inertia Stress, and Weak Island UFLS.
% Author: AIR | Power Engineering (airpulse.substack.com)

clear; clc; close all;

% Define 3 validation test cases:
% [Name, f0 (Hz), Ssys (MW), Ploss (MW), H (s), D (pu), R (%), Tg (s)]
cases = {
    'Case 1: GB Low-Inertia (Default)', 50.0, 25000, 1200, 2.5, 1.0, 8.0, 3.5;
    'Case 2: Low-Inertia Stress',       50.0, 25000, 1200, 1.3, 1.1, 8.0, 3.5;
    'Case 3: Weak Island UFLS Trip',    50.0,  1200,  120, 2.0, 1.0, 6.0, 4.0
};

t_trip = 1.0;
t_end  = 30.0;
dt     = 0.01;
t_grid = (t_trip:dt:t_end)';

fprintf('=========================================================================================\n');
fprintf(' AIR GridLab Solver 01 — MATLAB ode45 Validation Benchmark\n');
fprintf('=========================================================================================\n');
fprintf('%-34s | %9s | %7s | %10s | %10s | %9s\n', ...
    'Test Case', 'Nadir(Hz)', 't_n(s)', 'RoCoF0', 'RoCoF_500', 'f_ss(Hz)');
fprintf('-----------------------------------------------------------------------------------------\n');

figure('Name', 'AIR GridLab vs MATLAB Validation', 'Color', 'w');
hold on; grid on;
colors = {'#0D9488', '#D97706', '#EF4444'};

for k = 1:size(cases, 1)
    name  = cases{k, 1};
    f0    = cases{k, 2};
    Ssys  = cases{k, 3};
    Ploss = cases{k, 4};
    H     = cases{k, 5};
    D     = cases{k, 6};
    R_pu  = cases{k, 7} / 100;
    Tg    = cases{k, 8};

    dPL_pu = Ploss / Ssys;

    % Single-area swing + first-order governor ODE: y = [df_pu; dPm_pu]
    ode_fun = @(t, y) [
        (y(2) - dPL_pu - D * y(1)) / (2 * H);
        (-(1 / R_pu) * y(1) - y(2)) / Tg
    ];

    opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
    [~, y_sol] = ode45(ode_fun, t_grid, [0; 0], opts);

    % Prepend pre-trip nominal segment (0 to 0.99 s)
    t_pre = (0:dt:(t_trip - dt))';
    t_all = [t_pre; t_grid];
    f_all = [f0 * ones(size(t_pre)); f0 * (1 + y_sol(:, 1))];

    % Compute exact KPIs
    [nadir_f, idx_n] = min(f_all);
    nadir_t          = t_all(idx_n);
    init_rocof       = -(f0 * dPL_pu) / (2 * H);
    rocof_500        = min((f_all(51:end) - f_all(1:end-50)) / 0.5);
    f_ss             = f0 * (1 - dPL_pu / (D + 1 / R_pu));

    fprintf('%-34s | %9.3f | %7.2f | %10.3f | %10.3f | %9.3f\n', ...
        name, nadir_f, nadir_t, init_rocof, rocof_500, f_ss);

    plot(t_all, f_all, 'LineWidth', 2.0, 'Color', colors{k}, 'DisplayName', name);
end

fprintf('=========================================================================================\n');
yline(49.0, '--', 'Stage 1 UFLS (49.0 Hz)', 'Color', '#D97706', 'LineWidth', 1.3);
yline(48.7, '--', 'Stage 2 UFLS (48.7 Hz)', 'Color', '#EF4444', 'LineWidth', 1.3);
xlabel('Time (s)');
ylabel('Grid Frequency (Hz)');
title('AIR GridLab Solver 01 — MATLAB ode45 Validation Curves');
legend('Location', 'southeast');
ylim([48.5 50.15]);
