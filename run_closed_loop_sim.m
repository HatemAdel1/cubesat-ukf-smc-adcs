function SIM = run_closed_loop_sim(ENV, SENS, mode, show_plots, save_fig)
% =========================================================================
% run_closed_loop_sim.m
% Closed-Loop CubeSat ADCS Project — Module 4: Full Closed-Loop Simulator
%
% Integrates all modules (M0 -> M1 -> M2 -> M3a/M3b -> M4) into a realistic
% closed-loop spacecraft flight simulation:
%   - True 6U CubeSat rigid-body Euler + Quaternion dynamics (RK4)
%   - Coupled 3-axis Reaction Wheel angular momentum (omega x (J*omega + h_rw))
%   - Three attitude-dependent LEO disturbances (GG + SRP + Magnetic)
%   - Online 10 Hz IMU Gyroscope & 1 Hz Star Tracker measurements (CRN)
%   - Online 6-State Error-State UKF (controllers use ONLY q_est & omega_est)
%
% Usage:
%   SIM = run_closed_loop_sim();                        % runs BOTH PD & SMC
%   SIM = run_closed_loop_sim(ENV, SENS, 'both', true); % explicit structs
%   res = run_closed_loop_sim(ENV, SENS, 'smc', false); % single fast run (MC)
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
if nargin < 2 || isempty(SENS)
    if evalin('caller', 'exist(''SENS'', ''var'')')
        SENS = evalin('caller', 'SENS');
    else
        SENS = imu_and_star_tracker_simulation(ENV, false);
    end
end
if nargin < 3 || isempty(mode)
    mode = 'both';
end
if nargin < 4 || isempty(show_plots)
    show_plots = strcmpi(mode, 'both');
end
if nargin < 5 || isempty(save_fig)
    save_fig = show_plots;
end

% Single-controller fast mode (used by Module 5 Stress Tests & Module 6 MC)
if strcmpi(mode, 'pd') || strcmpi(mode, 'smc')
    SIM = execute_single_closed_loop(ENV, SENS, lower(mode));
    return;
end

fprintf('=== Module 4: Full Closed-Loop ADCS Simulation (UKF + RW) ===\n');

t_pd = tic;
SIM.PD = execute_single_closed_loop(ENV, SENS, 'pd');
SIM.PD.elapsed_s = toc(t_pd);

t_smc = tic;
SIM.SMC = execute_single_closed_loop(ENV, SENS, 'smc');
SIM.SMC.elapsed_s = toc(t_smc);

% Relative improvements (SMC vs PD baseline)
SIM.improvement.rmse_pct = (SIM.PD.pointing_rmse_deg - SIM.SMC.pointing_rmse_deg) ...
                           / SIM.PD.pointing_rmse_deg * 100;
SIM.improvement.settle_pct = (SIM.PD.settling_time_s - SIM.SMC.settling_time_s) ...
                             / SIM.PD.settling_time_s * 100;

% Print formatted head-to-head table
fprintf('\n%-32s  %-14s  %-14s  %-12s\n', 'Closed-Loop Metric', 'UKF + PD', 'UKF + SMC', 'SMC vs PD');
fprintf('%s\n', repmat('-', 1, 78));
fprintf('%-32s  %-14.4f  %-14.4f  %+.1f%%\n', 'Pointing RMSE (t>=60s) [deg]', ...
        SIM.PD.pointing_rmse_deg, SIM.SMC.pointing_rmse_deg, -SIM.improvement.rmse_pct);
fprintf('%-32s  %-14.2f  %-14.2f  %+.1f%%\n', 'Pointing RMSE (t>=60s) [arcsec]', ...
        SIM.PD.pointing_rmse_arcsec, SIM.SMC.pointing_rmse_arcsec, -SIM.improvement.rmse_pct);
fprintf('%-32s  %-14.2f  %-14.2f  %+.1f%%\n', 'Settling Time (<0.50 deg) [s]', ...
        SIM.PD.settling_time_s, SIM.SMC.settling_time_s, -SIM.improvement.settle_pct);
fprintf('%-32s  %-14.2f  %-14.2f  --\n', 'Transient Overshoot [%]', ...
        SIM.PD.overshoot_pct, SIM.SMC.overshoot_pct);
fprintf('%-32s  %-14.4f  %-14.4f  --\n', 'Online UKF Est. RMSE [deg]', ...
        SIM.PD.ukf_rmse_deg, SIM.SMC.ukf_rmse_deg);
fprintf('%-32s  %-14.3f  %-14.3f  --\n', 'Peak RW Torque [mN*m]', ...
        SIM.PD.peak_torque_mNm, SIM.SMC.peak_torque_mNm);
fprintf('%-32s  %-14.4f  %-14.4f  --\n', 'RMS RW Torque [mN*m]', ...
        SIM.PD.rms_torque_mNm, SIM.SMC.rms_torque_mNm);
fprintf('%-32s  %-14.2f  %-14.2f  --\n', 'Control Effort int||tau||dt [mNms]', ...
        SIM.PD.control_effort_mNms, SIM.SMC.control_effort_mNms);
fprintf('%-32s  %-14.1f  %-14.1f  (< %.0f max)\n', 'Peak Wheel Speed [RPM]', ...
        SIM.PD.peak_rpm, SIM.SMC.peak_rpm, ENV.rw.rpm_max);
fprintf('%-32s  %-14.4f  %-14.4f  --\n\n', 'Chattering Index [mN*m/s]', ...
        SIM.PD.chattering_mNms, SIM.SMC.chattering_mNms);

% -------------------------------------------------------------------------
% PUBLICATION-QUALITY 6-PANEL CLOSED-LOOP COMPARISON FIGURE
% -------------------------------------------------------------------------
if show_plots
    t = ENV.t;
    fig = figure('Name','M4 — Closed-Loop UKF + Reaction Wheel ADCS: PD vs SMC', ...
                 'NumberTitle','off', 'Position',[60 50 1380 780], 'Color','w');

    % 1. Log-Scale True 3D Pointing Error (0 .. 600 s)
    subplot(2,3,1);
    semilogy(t, max(SIM.PD.pointing_err_deg, 1e-4), 'Color',[0 0.447 0.741], 'LineWidth', 1.4);
    hold on;
    semilogy(t, max(SIM.SMC.pointing_err_deg, 1e-4), 'Color',[0.850 0.325 0.098], 'LineWidth', 1.6);
    semilogy(t, max(SIM.SMC.ukf_err_deg, 1e-4), 'k:', 'LineWidth', 1.0);
    semilogy([t(1) t(end)], [0.50 0.50], 'k--', 'LineWidth', 1.0);
    xlabel('Time [s]'); ylabel('True Pointing Error [deg]');
    title('Closed-Loop Pointing Error (Log Scale)');
    legend('UKF + PD', 'UKF + SMC (tanh)', 'UKF Sensor Floor', '0.50^\circ Spec', ...
           'Location','northeast');
    ylim([1e-3, 25]); grid on; hold off;

    % 2. Zoomed Linear Transient Slew Response (0 .. 80 s)
    subplot(2,3,2);
    idx80 = t <= 80;
    plot(t(idx80), SIM.PD.pointing_err_deg(idx80), 'Color',[0 0.447 0.741], 'LineWidth', 1.7);
    hold on;
    plot(t(idx80), SIM.SMC.pointing_err_deg(idx80), 'Color',[0.850 0.325 0.098], 'LineWidth', 1.9);
    plot([0 80], [0.50 0.50], 'k--', 'LineWidth', 1.0);
    xlabel('Time [s]'); ylabel('Pointing Error [deg]');
    title(sprintf('Initial 12^\\circ Slew Transient (t_s: PD=%.1fs, SMC=%.1fs)', ...
          SIM.PD.settling_time_s, SIM.SMC.settling_time_s));
    legend('UKF + PD', 'UKF + SMC', '0.50^\circ Spec', 'Location','northeast');
    grid on; hold off;

    % 3. Steady-State Pointing Error Zoom (t = 100 .. 600 s) [arcsec]
    subplot(2,3,3);
    idx_ss = t >= 100;
    plot(t(idx_ss), SIM.PD.pointing_err_deg(idx_ss)*3600, ...
         'Color',[0 0.447 0.741], 'LineWidth', 1.2); hold on;
    plot(t(idx_ss), SIM.SMC.pointing_err_deg(idx_ss)*3600, ...
         'Color',[0.850 0.325 0.098], 'LineWidth', 1.3);
    xlabel('Time [s]'); ylabel('Pointing Error [arcsec]');
    title(sprintf('Steady-State Accuracy (PD=%.1f" vs SMC=%.1f")', ...
          SIM.PD.pointing_rmse_arcsec, SIM.SMC.pointing_rmse_arcsec));
    legend('UKF + PD (Bias Offset)', 'UKF + SMC (Disturbance Rejected)', ...
           'Location','northeast');
    grid on; hold off;

    % 4. Applied 3-Axis Reaction Wheel Torque (0 .. 120 s) [mN*m]
    subplot(2,3,4);
    idx120 = t <= 120;
    plot(t(idx120), sqrt(sum(SIM.PD.tau_rw(:,idx120).^2, 1))*1e3, ...
         'Color',[0 0.447 0.741], 'LineWidth', 1.5); hold on;
    plot(t(idx120), sqrt(sum(SIM.SMC.tau_rw(:,idx120).^2, 1))*1e3, ...
         'Color',[0.850 0.325 0.098], 'LineWidth', 1.6);
    plot([0 120], [ENV.rw.tau_max*1e3 ENV.rw.tau_max*1e3], 'r--', 'LineWidth', 1.1);
    xlabel('Time [s]'); ylabel('||\tau_{rw}|| [mN\cdotm]');
    title('Reaction Wheel Torque Magnitude (First 120 s)');
    legend('UKF + PD', 'UKF + SMC', '2.0 mN\cdotm Per-Axis Limit', 'Location','northeast');
    grid on; hold off;

    % 5. 3-Axis Reaction Wheel Spin Speeds [RPM] (SMC)
    subplot(2,3,5);
    plot(t, SIM.SMC.rw_rpm(1,:), 'Color',[0.850 0.325 0.098], 'LineWidth', 1.3); hold on;
    plot(t, SIM.SMC.rw_rpm(2,:), 'Color',[0.466 0.674 0.188], 'LineWidth', 1.3);
    plot(t, SIM.SMC.rw_rpm(3,:), 'Color',[0.000 0.447 0.741], 'LineWidth', 1.3);
    plot(t, SIM.PD.rw_rpm(1,:),  '--', 'Color',[0.850 0.325 0.098]*0.7, 'LineWidth', 1.0);
    xlabel('Time [s]'); ylabel('Wheel Speed [RPM]');
    title('Reaction Wheel Speeds (Solid: SMC | Dashed: PD X)');
    legend('RW_x (SMC)','RW_y (SMC)','RW_z (SMC)','RW_x (PD)','Location','best');
    grid on; hold off;

    % 6. Cumulative Control Effort int ||tau_rw|| dt [mN*m*s]
    subplot(2,3,6);
    cum_pd  = cumsum(sqrt(sum(SIM.PD.tau_rw.^2,  1))) * ENV.dt * 1e3;
    cum_smc = cumsum(sqrt(sum(SIM.SMC.tau_rw.^2, 1))) * ENV.dt * 1e3;
    plot(t, cum_pd,  'Color',[0 0.447 0.741], 'LineWidth', 1.6); hold on;
    plot(t, cum_smc, 'Color',[0.850 0.325 0.098], 'LineWidth', 1.8);
    xlabel('Time [s]'); ylabel('\int ||\tau_{rw}|| dt [mN\cdotm\cdots]');
    title('Cumulative Actuator Control Effort');
    legend(sprintf('UKF + PD (%.1f mNms)', cum_pd(end)), ...
           sprintf('UKF + SMC (%.1f mNms)', cum_smc(end)), 'Location','northwest');
    grid on; hold off;

    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Module 4 — Full Closed-Loop CubeSat ADCS: UKF + Reaction Wheels (PD vs SMC)');
    end

    if save_fig
        fig_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
        if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
        print(fig, fullfile(fig_dir, 'm4_closed_loop_comparison.png'), '-dpng', '-r300');
    end
end

if nargout == 0
    assignin('caller', 'SIM', SIM);
end

end

% =========================================================================
% CORE CLOSED-LOOP ENGINE (TRUE DYNAMICS + SENSORS + UKF + CTRL + RW)
% =========================================================================

function res = execute_single_closed_loop(ENV, SENS, ctrl_type)
N      = ENV.N;
dt     = ENV.dt;
J_true = ENV.J_true;
J_inv  = inv(J_true);

if strcmpi(ctrl_type, 'pd')
    ctrl_params = pd_attitude_controller('defaults', ENV);
else
    ctrl_params = smc_attitude_controller('defaults', ENV);
end

% Preallocate trajectory histories
q_true_hist    = zeros(4, N);
w_true_hist    = zeros(3, N);
q_est_hist     = zeros(4, N);
w_est_hist     = zeros(3, N);
b_est_hist     = zeros(3, N);
tau_cmd_hist   = zeros(3, N);
tau_rw_hist    = zeros(3, N);
tau_dist_hist  = zeros(3, N);
h_rw_hist      = zeros(3, N);
rw_rpm_hist    = zeros(3, N);
s_hist         = zeros(3, N);
point_err_deg  = zeros(1, N);
ukf_err_deg    = zeros(1, N);
q_ev_true_hist = zeros(3, N);

% Initial states at k = 1 (t = 0)
q_true   = ENV.q_true_0;
w_true   = ENV.omega_true_0;
rw_state = reaction_wheel_dynamics('init', ENV);

[gyro_k, ~, ~] = sensor_model_step(q_true, w_true, 1, SENS);
ukf_state      = ukf_attitude_step('init', ENV, gyro_k, ENV.q_d(:, 1));

for k = 1:N
    % 1. Record current true & estimated states
    q_true_hist(:, k) = q_true;
    w_true_hist(:, k) = w_true;
    q_est_hist(:, k)  = ukf_state.q_est;
    w_est_hist(:, k)  = ukf_state.omega_est;
    b_est_hist(:, k)  = ukf_state.b_est;
    h_rw_hist(:, k)   = rw_state.h_rw;
    rw_rpm_hist(:, k) = rw_state.rpm;

    % True attitude tracking error relative to desired LVLH Nadir frame q_d(:,k)
    q_e_true = quat_mult_s(quat_inv_s(ENV.q_d(:, k)), q_true);
    if q_e_true(4) < 0, q_e_true = -q_e_true; end
    q_ev_true_hist(:, k) = q_e_true(1:3);
    point_err_deg(k)     = rad2deg(2 * asin(min(1, norm(q_e_true(1:3)))));

    % Online UKF attitude estimation error relative to q_true
    dq_ukf = quat_mult_s(ukf_state.q_est, quat_inv_s(q_true));
    if dq_ukf(4) < 0, dq_ukf = -dq_ukf; end
    ukf_err_deg(k) = rad2deg(2 * asin(min(1, norm(dq_ukf(1:3)))));

    % 2. Attitude Controller (uses ONLY estimated states q_est, omega_est!)
    if strcmpi(ctrl_type, 'pd')
        [tau_cmd, ~] = pd_attitude_controller(ukf_state.q_est, ukf_state.omega_est, ...
            ENV.q_d(:, k), ENV.omega_d(:, k), ENV.alpha_d(:, k), rw_state.h_rw, ENV, ctrl_params);
        s_k = zeros(3, 1);
    else
        [tau_cmd, dbg] = smc_attitude_controller(ukf_state.q_est, ukf_state.omega_est, ...
            ENV.q_d(:, k), ENV.omega_d(:, k), ENV.alpha_d(:, k), rw_state.h_rw, ENV, ctrl_params);
        s_k = dbg.s;
    end
    tau_cmd_hist(:, k) = tau_cmd;
    s_hist(:, k)       = s_k;

    % 3. Reaction Wheel Hardware Dynamics over [t_k, t_{k+1}]
    h_rw_before = rw_state.h_rw;
    [rw_state, tau_on_sc] = reaction_wheel_dynamics(rw_state, tau_cmd, dt, ENV);
    tau_rw_hist(:, k) = tau_on_sc;

    if k < N
        % 4. Propagate True Spacecraft Rigid-Body + Gyroscopic RW Coupling via RK4
        r_k   = ENV.r_eci(:, k);
        s_eci = ENV.s_eci(:, k);
        B_k   = ENV.B_eci(:, k);
        ecl_k = ENV.ecl_flag(k);

        [tau_d_k, ~, ~, ~] = compute_disturbance_torques(q_true, r_k, s_eci, B_k, ecl_k, ENV, J_true);
        tau_dist_hist(:, k) = tau_d_k;

        h_mid = 0.5 * (h_rw_before + rw_state.h_rw);
        h_end = rw_state.h_rw;

        [dq1, dw1] = sc_dynamics_rhs(q_true, w_true, h_rw_before, tau_on_sc + tau_d_k, J_true, J_inv);

        q2 = q_unit(q_true + 0.5*dt*dq1); w2 = w_true + 0.5*dt*dw1;
        [tau_d2, ~, ~, ~] = compute_disturbance_torques(q2, r_k, s_eci, B_k, ecl_k, ENV, J_true);
        [dq2, dw2] = sc_dynamics_rhs(q2, w2, h_mid, tau_on_sc + tau_d2, J_true, J_inv);

        q3 = q_unit(q_true + 0.5*dt*dq2); w3 = w_true + 0.5*dt*dw2;
        [dq3, dw3] = sc_dynamics_rhs(q3, w3, h_mid, tau_on_sc + tau_d2, J_true, J_inv);

        q4 = q_unit(q_true + dt*dq3); w4 = w_true + dt*dw3;
        [tau_d4, ~, ~, ~] = compute_disturbance_torques(q4, ENV.r_eci(:,k+1), ...
            ENV.s_eci(:,k+1), ENV.B_eci(:,k+1), ENV.ecl_flag(k+1), ENV, J_true);
        [dq4, dw4] = sc_dynamics_rhs(q4, w4, h_end, tau_on_sc + tau_d4, J_true, J_inv);

        q_true = q_unit(q_true + (dt/6)*(dq1 + 2*dq2 + 2*dq3 + dq4));
        w_true = w_true + (dt/6)*(dw1 + 2*dw2 + 2*dw3 + dw4);

        % 5. Sensor Measurement at k+1 & Online 6-State UKF Update
        [gyro_kp1, st_meas_kp1, st_valid_kp1] = sensor_model_step(q_true, w_true, k+1, SENS);
        ukf_state = ukf_attitude_step(ukf_state, gyro_k, gyro_kp1, st_meas_kp1, st_valid_kp1, ENV);
        gyro_k    = gyro_kp1;
    else
        [tau_dist_hist(:, N), ~, ~, ~] = compute_disturbance_torques(q_true, ...
            ENV.r_eci(:,N), ENV.s_eci(:,N), ENV.B_eci(:,N), ENV.ecl_flag(N), ENV, J_true);
    end
end

% -------------------------------------------------------------------------
% COMPUTE SUMMARY CLOSED-LOOP PERFORMANCE METRICS
% -------------------------------------------------------------------------
ss_idx = find(ENV.t >= 60);
if isempty(ss_idx), ss_idx = round(0.5*N):N; end

pointing_rmse_deg = sqrt(mean(point_err_deg(ss_idx).^2));
ukf_rmse_deg      = sqrt(mean(ukf_err_deg(50:end).^2));

% Settling time: first time true pointing error enters and stays < 0.50 deg
settling_time_s = NaN;
for k = 1:(N - 50)
    if all(point_err_deg(k:end) < 0.50)
        settling_time_s = ENV.t(k);
        break;
    end
end

% Overshoot along principal initial error direction
e0_dir        = q_ev_true_hist(:, 1) / norm(q_ev_true_hist(:, 1));
proj_err      = e0_dir' * q_ev_true_hist;
overshoot_pct = abs(min(0, min(proj_err))) / proj_err(1) * 100;

tau_norm_mNm        = sqrt(sum(tau_rw_hist.^2, 1)) * 1e3;
peak_torque_mNm     = max(abs(tau_rw_hist(:))) * 1e3;
rms_torque_mNm      = sqrt(mean(tau_norm_mNm.^2));
control_effort_mNms = sum(tau_norm_mNm) * dt;
peak_rpm            = max(abs(rw_rpm_hist(:)));
chattering_mNms     = sqrt(mean(sum((diff(tau_rw_hist(:, ss_idx), 1, 2) / dt).^2, 1))) * 1e3;

res.label                 = upper(ctrl_type);
res.q_true                = q_true_hist;
res.omega_true            = w_true_hist;
res.q_est                 = q_est_hist;
res.omega_est             = w_est_hist;
res.b_est                 = b_est_hist;
res.tau_cmd               = tau_cmd_hist;
res.tau_rw                = tau_rw_hist;
res.tau_dist              = tau_dist_hist;
res.h_rw                  = h_rw_hist;
res.rw_rpm                = rw_rpm_hist;
res.s                     = s_hist;
res.pointing_err_deg      = point_err_deg;
res.ukf_err_deg           = ukf_err_deg;
res.pointing_rmse_deg     = pointing_rmse_deg;
res.pointing_rmse_arcsec  = pointing_rmse_deg * 3600;
res.ukf_rmse_deg          = ukf_rmse_deg;
res.settling_time_s       = settling_time_s;
res.overshoot_pct         = overshoot_pct;
res.peak_torque_mNm       = peak_torque_mNm;
res.rms_torque_mNm        = rms_torque_mNm;
res.control_effort_mNms   = control_effort_mNms;
res.peak_rpm              = peak_rpm;
res.chattering_mNms       = chattering_mNms;
end

% =========================================================================
% COUPLED RIGID-BODY + REACTION WHEEL ODE RHS
% =========================================================================

function [q_dot, w_dot] = sc_dynamics_rhs(q, w, h_rw, tau_ext, J, J_inv)
Xi    = [q(4)*eye(3) + [0 -q(3) q(2); q(3) 0 -q(1); -q(2) q(1) 0]; -q(1:3)'];
q_dot = 0.5 * Xi * w;
% Euler equation with gyroscopic Reaction Wheel cross-coupling:
% J * w_dot = -w x (J*w + h_rw) + tau_rw + tau_dist
H_tot = J * w + h_rw;
w_dot = J_inv * (tau_ext - [w(2)*H_tot(3)-w(3)*H_tot(2); ...
                            w(3)*H_tot(1)-w(1)*H_tot(3); ...
                            w(1)*H_tot(2)-w(2)*H_tot(1)]);
end

function q = q_unit(q)
q = q / norm(q);
end

function qi = quat_inv_s(q)
qi = [-q(1:3); q(4)];
end

function qo = quat_mult_s(p, q)
pv = p(1:3); ps = p(4); qv = q(1:3); qs = q(4);
qo = [ps*qv + qs*pv + [pv(2)*qv(3)-pv(3)*qv(2); pv(3)*qv(1)-pv(1)*qv(3); pv(1)*qv(2)-pv(2)*qv(1)]; ...
      ps*qs - (pv' * qv)];
qo = qo / norm(qo);
end
