function STRESS = performance_and_stress_tests(ENV, show_plots, save_fig)
% =========================================================================
% performance_and_stress_tests.m
% Closed-Loop CubeSat ADCS Project — Module 5: Stress & Robustness Suite
%
% Evaluates closed-loop UKF + PD vs UKF + SMC across 6 progressively harsher
% off-nominal aerospace operating scenarios (fixed seed rng(42) per scenario
% with Common Random Numbers so PD and SMC face identical disturbances/noise):
%
%   S1 — Nominal Baseline     : Nominal J, 1x LEO disturbances, 1 Hz ST
%   S2 — Inertia Mismatch     : +25%/-22% asymmetric J_true error (unmodeled)
%   S3 — Severe Torque Storm  : 10x LEO disturbances + 2.5x RW bearing drag
%   S4 — Degraded Sensors     : 5x IMU gyro noise/drift + 4x Star Tracker noise
%   S5 — Star Tracker Outage  : Periodic 10 s blind spots every 60 s
%   S6 — Combined Worst Case  : +25% dJ + 5x Dist + Degraded Sens + 1 mN*m RW cap
%
% Outputs:
%   STRESS struct with 6x2 tables (RMSE, Settling Time, Overshoot, RMS Torque)
%   + 4-panel 300-DPI publication figure (figures/m5_stress_robustness.png)
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

if nargin < 1 || isempty(ENV)
    if evalin('caller', 'exist(''ENV'', ''var'')')
        ENV = evalin('caller', 'ENV');
    else
        ENV = closed_loop_environment(false);
    end
end
if nargin < 2 || isempty(show_plots)
    show_plots = true;
end
if nargin < 3 || isempty(save_fig)
    save_fig = show_plots;
end

fprintf('=== Module 5: Closed-Loop Stress & Robustness Analysis (S1 - S6) ===\n');
t_all = tic;

scenarios = { ...
    'S1 Nominal', ...
    'S2 +25% Inertia', ...
    'S3 Severe Dist', ...
    'S4 Degraded Sens', ...
    'S5 ST Outage', ...
    'S6 Worst Case'};
N_scen = length(scenarios);

rmse_table      = zeros(N_scen, 2);   % col 1: UKF+PD, col 2: UKF+SMC [deg]
settle_table    = zeros(N_scen, 2);   % settling time (< 1.0 deg worst-case safe) [s]
overshoot_table = zeros(N_scen, 2);   % transient overshoot [%]
rms_tau_table   = zeros(N_scen, 2);   % RMS RW torque [mN*m]
improv_pct      = zeros(N_scen, 1);   % SMC RMSE reduction vs PD [%]

% Save trajectories of S3 and S6 for time-domain subplot
traj_save = struct();

for s = 1:N_scen
    rng(42);   % identical base seed per scenario (CRN fairness)
    env_s     = ENV;
    outage_on = false;

    switch s
        case 1   % S1 Nominal Baseline
            % unchanged

        case 2   % S2 Unmodeled Inertia Uncertainty (+25% / -22% + cross-axis)
            J_pert = ENV.J_nom * diag([1.25, 0.78, 1.22]);
            J_pert(1,2) = -0.0050; J_pert(2,1) = -0.0050;
            J_pert(1,3) =  0.0040; J_pert(3,1) =  0.0040;
            env_s.J_true = J_pert;
            % Also increase initial slew rate error x2 to excite inertia coupling
            C_bd0 = quat_to_dcm_local(quat_mult_local(quat_inv_local(ENV.q_d(:,1)), ENV.q_true_0));
            env_s.omega_true_0 = C_bd0 * ENV.omega_d(:,1) + deg2rad([0.35; -0.28; 0.30]);

        case 3   % S3 Severe Disturbance Storm (10x LEO + 2.5x RW bearing drag)
            env_s.dist.scale_factor = 10.0;
            env_s.rw.tau_coulomb    = ENV.rw.tau_coulomb * 2.5;
            env_s.rw.b_viscous      = ENV.rw.b_viscous   * 2.5;

        case 4   % S4 Degraded Sensors (IMU x5, Star Tracker x4)
            env_s.sigma_gyro  = ENV.sigma_gyro  * 5.0;
            env_s.sigma_bias  = ENV.sigma_bias  * 5.0;
            env_s.sigma_st_cb = ENV.sigma_st_cb * 4.0;
            env_s.sigma_st_bs = ENV.sigma_st_bs * 4.0;
            qp = (env_s.sigma_gyro * env_s.dt)^2;
            qb = (env_s.sigma_bias * env_s.dt)^2;
            env_s.Q6     = diag([qp*ones(1,3), qb*ones(1,3)]);
            env_s.R_meas = diag([env_s.sigma_st_cb^2, env_s.sigma_st_cb^2, env_s.sigma_st_bs^2]);

        case 5   % S5 Periodic Star Tracker Outage (10 s blind every 60 s)
            outage_on = true;

        case 6   % S6 Combined Worst Case (+25% dJ + 5x Dist + Degraded Sens + 1 mN*m RW)
            env_s.J_true            = ENV.J_nom * diag([1.25, 0.80, 1.20]);
            env_s.dist.scale_factor = 5.0;
            env_s.rw.tau_coulomb    = ENV.rw.tau_coulomb * 2.0;
            env_s.rw.tau_max        = 1.0e-3;   % Reduced 1.0 mN*m saturation limit
            env_s.sigma_gyro        = ENV.sigma_gyro  * 3.0;
            env_s.sigma_bias        = ENV.sigma_bias  * 3.0;
            env_s.sigma_st_cb       = ENV.sigma_st_cb * 3.0;
            env_s.sigma_st_bs       = ENV.sigma_st_bs * 3.0;
            qp = (env_s.sigma_gyro * env_s.dt)^2;
            qb = (env_s.sigma_bias * env_s.dt)^2;
            env_s.Q6     = diag([qp*ones(1,3), qb*ones(1,3)]);
            env_s.R_meas = diag([env_s.sigma_st_cb^2, env_s.sigma_st_cb^2, env_s.sigma_st_bs^2]);
    end

    % Generate CRN sensor streams for scenario s
    sens_s = imu_and_star_tracker_simulation(env_s, false, outage_on);

    % Run UKF + PD and UKF + SMC on identical scenario & sensor stream
    res_pd  = run_closed_loop_sim(env_s, sens_s, 'pd',  false, false);
    res_smc = run_closed_loop_sim(env_s, sens_s, 'smc', false, false);

    rmse_table(s, :)      = [res_pd.pointing_rmse_deg, res_smc.pointing_rmse_deg];
    settle_table(s, :)    = [compute_settle(res_pd.pointing_err_deg, env_s.t, 1.0), ...
                             compute_settle(res_smc.pointing_err_deg, env_s.t, 1.0)];
    overshoot_table(s, :) = [res_pd.overshoot_pct, res_smc.overshoot_pct];
    rms_tau_table(s, :)   = [res_pd.rms_torque_mNm, res_smc.rms_torque_mNm];
    improv_pct(s)         = (rmse_table(s,1) - rmse_table(s,2)) / rmse_table(s,1) * 100;

    if s == 3
        traj_save.s3_pd  = res_pd.pointing_err_deg;
        traj_save.s3_smc = res_smc.pointing_err_deg;
    elseif s == 6
        traj_save.s6_pd  = res_pd.pointing_err_deg;
        traj_save.s6_smc = res_smc.pointing_err_deg;
    end

    fprintf('  %-18s | PD RMSE = %.4f° | SMC RMSE = %.4f° | SMC Gain = -%.1f%%\n', ...
            scenarios{s}, rmse_table(s,1), rmse_table(s,2), improv_pct(s));
end

elapsed_total = toc(t_all);

% Print clean summary table
fprintf('\n%-20s  %-12s  %-12s  %-12s  %-12s  %-10s\n', ...
        'Scenario', 'PD RMSE [°]', 'SMC RMSE [°]', 'PD Oversh[%]', 'SMC Oversh[%]', 'RMSE Diff');
fprintf('%s\n', repmat('-', 1, 86));
for s = 1:N_scen
    fprintf('%-20s  %-12.4f  %-12.4f  %-12.2f  %-12.2f  -%-9.1f%%\n', ...
            scenarios{s}, rmse_table(s,1), rmse_table(s,2), ...
            overshoot_table(s,1), overshoot_table(s,2), improv_pct(s));
end
fprintf('\n[M5] Completed all %d stress scenarios in %.1f s.\n\n', N_scen, elapsed_total);

STRESS.scenarios       = scenarios;
STRESS.rmse_table      = rmse_table;
STRESS.settle_table    = settle_table;
STRESS.overshoot_table = overshoot_table;
STRESS.rms_tau_table   = rms_tau_table;
STRESS.improv_pct      = improv_pct;
STRESS.elapsed_s       = elapsed_total;

% -------------------------------------------------------------------------
% PUBLICATION-QUALITY 4-PANEL STRESS & ROBUSTNESS FIGURE
% -------------------------------------------------------------------------
if show_plots
    t = ENV.t;
    fig = figure('Name','M5 — Closed-Loop Stress & Robustness Analysis (S1-S6)', ...
                 'NumberTitle','off', 'Position',[70 60 1320 700], 'Color','w');

    % Subplot 1: Grouped Bar Comparison of Steady-State Pointing RMSE [deg]
    subplot(2,2,1);
    hb = bar(rmse_table, 0.75);
    set(hb(1), 'FaceColor', [0 0.447 0.741]);
    set(hb(2), 'FaceColor', [0.850 0.325 0.098]);
    set(gca, 'XTick', 1:N_scen, 'XTickLabel', scenarios);
    if exist('xtickangle', 'file') || exist('xtickangle', 'builtin')
        xtickangle(18);
    end
    ylabel('Steady-State Pointing RMSE [deg]');
    title('Closed-Loop Pointing RMSE Across All 6 Stress Scenarios');
    legend('UKF + PD', 'UKF + SMC (tanh)', 'Location','northwest');
    ymax = max(rmse_table(:)) * 1.22;
    ylim([0, ymax]);
    for s = 1:N_scen
        y_lbl = max(rmse_table(s, :)) + 0.03 * ymax;
        text(s, y_lbl, sprintf('-%.0f%%', improv_pct(s)), ...
             'HorizontalAlignment','center', 'FontSize',9, 'FontWeight','bold', ...
             'Color',[0.65 0.18 0.05]);
    end
    grid on;

    % Subplot 2: Annotated Scenario x Controller RMSE Heatmap
    subplot(2,2,2);
    imagesc(rmse_table);
    colormap(gca, flipud(hot(64)));
    colorbar;
    set(gca, 'XTick', 1:2, 'XTickLabel', {'UKF + PD', 'UKF + SMC'}, ...
             'YTick', 1:N_scen, 'YTickLabel', scenarios);
    title('Robustness Heatmap — Pointing RMSE [deg] (Lighter = Better)');
    c_mid = 0.5 * max(rmse_table(:));
    for s = 1:N_scen
        for c = 1:2
            val = rmse_table(s, c);
            txt_col = 'k';
            if val > c_mid, txt_col = 'w'; end
            text(c, s, sprintf('%.4f^\\circ\n(%.0f")', val, val*3600), ...
                 'HorizontalAlignment','center', 'FontSize',8.5, ...
                 'FontWeight','bold', 'Color',txt_col);
        end
    end

    % Subplot 3: Worst-Case Time-Domain Trajectories (S3 Storm & S6 Worst Case)
    subplot(2,2,3);
    semilogy(t, max(traj_save.s3_pd,  1e-4), '--', 'Color',[0 0.447 0.741], 'LineWidth', 1.3);
    hold on;
    semilogy(t, max(traj_save.s6_pd,  1e-4), '-',  'Color',[0 0.447 0.741], 'LineWidth', 1.6);
    semilogy(t, max(traj_save.s3_smc, 1e-4), '--', 'Color',[0.850 0.325 0.098], 'LineWidth', 1.4);
    semilogy(t, max(traj_save.s6_smc, 1e-4), '-',  'Color',[0.850 0.325 0.098], 'LineWidth', 1.7);
    xlabel('Time [s]'); ylabel('Pointing Error [deg]');
    title('Harsh-Regime Trajectories: S3 (Storm) & S6 (Combined Worst Case)');
    legend('PD (S3 Storm)', 'PD (S6 Worst Case)', ...
           'SMC (S3 Storm)', 'SMC (S6 Worst Case)', 'Location','northeast');
    ylim([5e-3, 25]); grid on; hold off;

    % Subplot 4: Transient Overshoot [%] & Settling Time [s] Comparison
    subplot(2,2,4);
    hb2 = bar(settle_table, 0.75);
    set(hb2(1), 'FaceColor', [0.25 0.55 0.82]);
    set(hb2(2), 'FaceColor', [0.90 0.45 0.20]);
    set(gca, 'XTick', 1:N_scen, 'XTickLabel', scenarios);
    if exist('xtickangle', 'file') || exist('xtickangle', 'builtin')
        xtickangle(18);
    end
    ylabel('Settling Time (< 1.0^\circ) [s]');
    title('Slew Acquisition Settling Time Across Stress Scenarios');
    legend('UKF + PD', 'UKF + SMC', 'Location','northwest');
    ylim([0, max(settle_table(:))*1.22]);
    grid on;

    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Module 5 — Closed-Loop ADCS Robustness & Stress Tests (S1 - S6)');
    end

    if save_fig
        fig_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
        if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
        print(fig, fullfile(fig_dir, 'm5_stress_robustness.png'), '-dpng', '-r300');
    end
end

if nargout == 0
    assignin('caller', 'STRESS', STRESS);
end

end

% =========================================================================
% LOCAL HELPERS
% =========================================================================

function ts = compute_settle(err_deg, t, thresh)
ts = t(end);
N  = length(err_deg);
for k = 1:(N - 50)
    if all(err_deg(k:end) < thresh)
        ts = t(k);
        break;
    end
end
end

function qi = quat_inv_local(q)
qi = [-q(1:3); q(4)];
end

function qo = quat_mult_local(p, q)
pv = p(1:3); ps = p(4); qv = q(1:3); qs = q(4);
qo = [ps*qv + qs*pv + cross(pv, qv); ps*qs - dot(pv, qv)];
qo = qo / norm(qo);
end

function C = quat_to_dcm_local(q)
qv = q(1:3); q4 = q(4);
S  = [0 -qv(3) qv(2); qv(3) 0 -qv(1); -qv(2) qv(1) 0];
C  = (q4^2 - dot(qv, qv))*eye(3) + 2*(qv*qv') - 2*q4*S;
end
