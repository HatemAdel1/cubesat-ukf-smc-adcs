function UKF = unscented_kalman_filter(ENV, SENS, show_plots, save_fig)
% =========================================================================
% unscented_kalman_filter.m
% Closed-Loop CubeSat ADCS Project — Module 2: 6-State Error UKF Verification
%
% Executes the online ukf_attitude_step.m estimator across the full 600 s
% sensor simulation trajectory from Module 1 to verify:
%   1. Rapid convergence from 12 deg initial error (< 2 s)
%   2. Sub-20 arcsec (~0.0045 deg) steady-state attitude RMSE
%   3. 3-axis gyroscope random-walk bias tracking accuracy
%   4. 3-sigma covariance consistency bounds
%
% Usage:
%   UKF = unscented_kalman_filter(ENV, SENS);          % with plots
%   UKF = unscented_kalman_filter(ENV, SENS, false);   % headless mode
%   unscented_kalman_filter                            % script-style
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
if nargin < 3 || isempty(show_plots)
    show_plots = true;
end
if nargin < 4 || isempty(save_fig)
    save_fig = true;
end

fprintf('=== Module 2: 6-State Error-State UKF Verification ===\n');
t_timer = tic;

N          = ENV.N;
t          = ENV.t;
q_true     = SENS.ref_sim.q_ref;
omega_true = SENS.ref_sim.omega_ref;
gyro_meas  = SENS.ref_sim.gyro_meas;
st_meas    = SENS.ref_sim.st_meas;
st_valid   = SENS.st_valid;

% -------------------------------------------------------------------------
% 1.  INITIALIZE ONLINE UKF AT k = 1 (Starts at q_d(:,1) -> 12 deg error)
% -------------------------------------------------------------------------
ukf_state = ukf_attitude_step('init', ENV, gyro_meas(:, 1), ENV.q_d(:, 1));

q_est_hist     = zeros(4, N);
b_est_hist     = zeros(3, N);
omega_est_hist = zeros(3, N);
P_diag_hist    = zeros(6, N);

q_est_hist(:, 1)     = ukf_state.q_est;
b_est_hist(:, 1)     = ukf_state.b_est;
omega_est_hist(:, 1) = ukf_state.omega_est;
P_diag_hist(:, 1)    = diag(ukf_state.P);

% -------------------------------------------------------------------------
% 2.  RUN ONLINE STEP-BY-STEP FILTER LOOP (k = 1 .. N-1)
% -------------------------------------------------------------------------
for k = 1:N-1
    ukf_state = ukf_attitude_step(ukf_state, ...
                                  gyro_meas(:, k), ...
                                  gyro_meas(:, k+1), ...
                                  st_meas(:, k+1), ...
                                  st_valid(k+1), ...
                                  ENV);

    q_est_hist(:, k+1)     = ukf_state.q_est;
    b_est_hist(:, k+1)     = ukf_state.b_est;
    omega_est_hist(:, k+1) = ukf_state.omega_est;
    P_diag_hist(:, k+1)    = diag(ukf_state.P);
end

elapsed_s = toc(t_timer);

% -------------------------------------------------------------------------
% 3.  COMPUTE ATTITUDE, BIAS & 3-SIGMA CONSISTENCY METRICS
% -------------------------------------------------------------------------
att_err_deg = zeros(1, N);
rot_err_rad = zeros(3, N);   % 3-axis error vector matching UKF P(1:3,1:3)

for k = 1:N
    % Enforce continuous hemisphere on q_true for quaternion plot comparison
    if k > 1 && dot(q_true(:, k), q_true(:, k-1)) < 0
        q_true(:, k) = -q_true(:, k);
    end
    if dot(q_est_hist(:, k), q_true(:, k)) < 0
        q_est_hist(:, k) = -q_est_hist(:, k);
    end

    % Left attitude error consistent with Star Tracker / UKF definition
    dq = quat_mult(q_est_hist(:, k), quat_inv(q_true(:, k)));
    if dq(4) < 0, dq = -dq; end
    rot_err_rad(:, k) = 2 * dq(1:3);
    att_err_deg(k)    = rad2deg(2 * asin(min(1, norm(dq(1:3)))));
end

% Steady-state window (after first 5 seconds, matching Project 1 index 50:end)
ss_idx          = 50:N;
rmse_deg        = sqrt(mean(att_err_deg(ss_idx).^2));
rmse_arcsec     = rmse_deg * 3600;
bias_err_as     = rad2deg(b_est_hist - SENS.gyro_bias) * 3600;   % [arcsec/s]
bias_rmse_as    = sqrt(mean(sum(bias_err_as(:, ss_idx).^2, 1)));
omega_err_deg_s = rad2deg(omega_est_hist - omega_true);
omega_rmse_as   = sqrt(mean(sum((omega_err_deg_s(:, ss_idx)*3600).^2, 1)));

% Convergence time (< 0.1 deg sustained for 5 s)
conv_time_s = NaN;
for k = 1:(N - 50)
    if all(att_err_deg(k:k+50) < 0.1)
        conv_time_s = t(k);
        break;
    end
end

% 3-sigma consistency check on steady-state attitude error (x-axis)
sigma3_rad      = 3 * sqrt(max(0, P_diag_hist(1:3, :)));
inside_3sigma_x = mean(abs(rot_err_rad(1, ss_idx)) <= sigma3_rad(1, ss_idx)) * 100;

% Package output struct
UKF.q_est           = q_est_hist;
UKF.b_est           = b_est_hist;
UKF.omega_est       = omega_est_hist;
UKF.P_diag          = P_diag_hist;
UKF.att_err_deg     = att_err_deg;
UKF.rot_err_arcsec  = rad2deg(rot_err_rad) * 3600;
UKF.sigma3_arcsec   = rad2deg(sigma3_rad) * 3600;
UKF.rmse_deg        = rmse_deg;
UKF.rmse_arcsec     = rmse_arcsec;
UKF.bias_rmse_as    = bias_rmse_as;
UKF.omega_rmse_as   = omega_rmse_as;
UKF.conv_time_s     = conv_time_s;
UKF.inside_3sigma_x = inside_3sigma_x;
UKF.elapsed_s       = elapsed_s;

fprintf('  Initial error     : %.2f deg\n', att_err_deg(1));
fprintf('  Convergence (<0.1°): %.2f s\n', conv_time_s);
fprintf('  Steady-state RMSE : %.4f deg (%.2f arcsec)\n', rmse_deg, rmse_arcsec);
fprintf('  Gyro bias RMSE    : %.2f arcsec/s\n', bias_rmse_as);
fprintf('  3-sigma bounds hit: %.1f%% of steady-state samples (theoretical 99.7%%)\n', ...
        inside_3sigma_x);
fprintf('  Execution time    : %.3f s\n', elapsed_s);

% -------------------------------------------------------------------------
% 4.  PUBLICATION-QUALITY 4-PANEL FIGURE
% -------------------------------------------------------------------------
if show_plots
    fig = figure('Name','M2 — 6-State Error UKF Attitude & Bias Estimation', ...
                 'NumberTitle','off', 'Position',[80 80 1260 660], 'Color','w');

    % Subplot 1: Attitude Error Convergence (Log Scale shows 12° -> 0.004°)
    subplot(2,2,1);
    semilogy(t, max(att_err_deg, 1e-5), 'Color',[0.850 0.325 0.098], 'LineWidth', 1.2);
    hold on;
    semilogy([t(1) t(end)], [rmse_deg rmse_deg], 'k--', 'LineWidth', 1.3);
    xlabel('Time [s]'); ylabel('3D Attitude Error [deg]');
    title(sprintf('UKF Attitude Error Convergence (RMSE = %.4f^\\circ)', rmse_deg));
    legend('||\delta\theta|| [deg]', sprintf('Steady RMSE (%.2f")', rmse_arcsec), ...
           'Location','northeast');
    ylim([5e-4, 25]); grid on; hold off;

    % Subplot 2: Steady-State Error vs +/- 3-Sigma Covariance Bounds [arcsec]
    subplot(2,2,2);
    t_ss   = t(ss_idx);
    err_x  = UKF.rot_err_arcsec(1, ss_idx);
    s3_x   = UKF.sigma3_arcsec(1, ss_idx);
    plot(t_ss, err_x, 'Color',[0 0.447 0.741], 'LineWidth', 0.9); hold on;
    plot(t_ss,  s3_x, 'r--', 'LineWidth', 1.2);
    plot(t_ss, -s3_x, 'r--', 'LineWidth', 1.2);
    xlabel('Time [s]'); ylabel('\delta\phi_x Error [arcsec]');
    title(sprintf('Filter Consistency: \\delta\\phi_x vs \\pm3\\sigma Envelope (%.1f%% inside)', ...
          inside_3sigma_x));
    legend('\delta\phi_x error','+3\sigma bound','-3\sigma bound','Location','northeast');
    ylim([-40, 40]); grid on; hold off;

    % Subplot 3: 3-Axis Gyroscope Bias Tracking (True vs UKF Estimate)
    subplot(2,2,3);
    cols = [0.850 0.325 0.098; 0.466 0.674 0.188; 0.000 0.447 0.741];
    for ax = 1:3
        plot(t, rad2deg(SENS.gyro_bias(ax,:))*3600, '--', ...
             'Color', cols(ax,:)*0.75, 'LineWidth', 1.2); hold on;
        plot(t, rad2deg(b_est_hist(ax,:))*3600, '-', ...
             'Color', cols(ax,:), 'LineWidth', 1.5);
    end
    xlabel('Time [s]'); ylabel('Gyro Bias [arcsec/s]');
    title('3-Axis Gyro Bias Tracking — Dashed: True | Solid: UKF');
    legend('b_{x,true}','b_{x,est}','b_{y,true}','b_{y,est}','b_{z,true}','b_{z,est}', ...
           'Location','eastoutside');
    grid on; hold off;

    % Subplot 4: True vs Estimated Quaternion Components
    subplot(2,2,4);
    q_cols = [0 0.447 0.741; 0.850 0.325 0.098; 0.466 0.674 0.188; 0.15 0.15 0.15];
    for i = 1:4
        plot(t, q_true(i,:), 'k-', 'LineWidth', 1.6); hold on;
        plot(t, q_est_hist(i,:), '--', 'Color', q_cols(i,:), 'LineWidth', 1.2);
    end
    xlabel('Time [s]'); ylabel('Quaternion Components');
    title('Attitude Quaternion Tracking — Solid: True | Dashed: UKF');
    legend('True','q_1','True','q_2','True','q_3','True','q_4','Location','eastoutside');
    grid on; hold off;

    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Module 2 — Online 6-State Error-State UKF Verification');
    end

    if save_fig
        fig_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
        if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
        print(fig, fullfile(fig_dir, 'm2_ukf_estimation.png'), '-dpng', '-r300');
    end
end

fprintf('[M2] Done. UKF online step verified and ready for M3/M4 closed loop.\n\n');

if nargout == 0
    assignin('caller', 'UKF', UKF);
end

end

% =========================================================================
% LOCAL HELPER FUNCTIONS
% =========================================================================
function q_inv = quat_inv(q)
q_inv = [-q(1:3); q(4)];
end

function q_out = quat_mult(p, q)
pv = p(1:3); ps = p(4);
qv = q(1:3); qs = q(4);
q_out = [ps*qv(:) + qs*pv(:) + cross(pv(:), qv(:)); ...
         ps*qs - dot(pv, qv)];
q_out = q_out / norm(q_out);
end
