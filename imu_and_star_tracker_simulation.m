function SENS = imu_and_star_tracker_simulation(ENV, show_plots, outage_enable)
% =========================================================================
% imu_and_star_tracker_simulation.m
% Closed-Loop CubeSat ADCS Project — Module 1: IMU & Star Tracker Simulation
%
% Generates Common Random Number (CRN) noise & bias realizations for the
% 3-axis MEMS/FOG IMU Gyroscope and 1 Hz Star Tracker, and runs a full
% 600-second reference sensor simulation for standalone verification.
%
% Why pre-generate CRN noise sequences?
%   In a closed-loop comparison (PD vs SMC), each controller follows its
%   own attitude trajectory q_true(t). Pre-generating gyro_bias(k),
%   gyro_white_noise(k), and st_dq_noise(k) ensures both controllers face
%   the EXACT SAME physical sensor noise at every step k (fair benchmark).
%
% Usage:
%   SENS = imu_and_star_tracker_simulation(ENV);             % with plots
%   SENS = imu_and_star_tracker_simulation(ENV, false);      % batch/MC mode
%   imu_and_star_tracker_simulation                          % script-style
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
if nargin < 3 || isempty(outage_enable)
    outage_enable = false;
end

fprintf('=== Module 1: IMU & Star Tracker Sensor Simulation ===\n');

N          = ENV.N;
dt         = ENV.dt;
t          = ENV.t;
sigma_gyro = ENV.sigma_gyro;
sigma_bias = ENV.sigma_bias;
sigma_cb   = ENV.sigma_st_cb;
sigma_bs   = ENV.sigma_st_bs;
step_st    = ENV.step_st;

% -------------------------------------------------------------------------
% 1.  IMU GYROSCOPE BIAS RANDOM WALK & WHITE NOISE REALIZATIONS
%     Model:
%       b_g(k+1)      = b_g(k) + sigma_bias * sqrt(dt) * randn(3,1)
%       omega_meas(k) = omega_true(k) + b_g(k) + sigma_gyro * randn(3,1)
% -------------------------------------------------------------------------
gyro_bias        = zeros(3, N);
gyro_white_noise = sigma_gyro * randn(3, N);

% Initial turn-on bias (identical distribution to Project 1)
gyro_bias(:, 1) = sigma_gyro * 2 * randn(3, 1);
for k = 1:N-1
    gyro_bias(:, k+1) = gyro_bias(:, k) + sigma_bias * sqrt(dt) * randn(3, 1);
end

% -------------------------------------------------------------------------
% 2.  STAR TRACKER 1 Hz NOISE QUATERNIONS & VALIDITY FLAGS
%     Cross-boresight (x, y) : sigma_cb = 48 urad  (10 arcsec, 1-sigma)
%     Boresight / roll (z)   : sigma_bs = 145 urad (30 arcsec, 1-sigma)
% -------------------------------------------------------------------------
st_dq_noise = repmat([0; 0; 0; 1], 1, N);
st_valid    = false(1, N);

for k = 1:N
    is_outage = false;
    if outage_enable
        % Periodic blind window (e.g. Sun/Moon blinding in Stress Test S5)
        phase = mod(k - 1, ENV.stress.outage_period);
        if phase >= 100 && phase < (100 + ENV.stress.outage_dur)
            is_outage = true;
        end
    end

    if ~is_outage && mod(k - 1, step_st) == 0
        d_angle = [sigma_cb * randn; ...
                   sigma_cb * randn; ...
                   sigma_bs * randn];
        half_ang = norm(d_angle) / 2;
        if half_ang < 1e-12
            dq = [0.5 * d_angle; 1];
        else
            dq = [(d_angle / norm(d_angle)) * sin(half_ang); cos(half_ang)];
        end
        st_dq_noise(:, k) = dq / norm(dq);
        st_valid(k)       = true;
    end
end

% -------------------------------------------------------------------------
% 3.  PACKAGE PRE-GENERATED REALIZATIONS INTO SENS STRUCT
% -------------------------------------------------------------------------
SENS.gyro_bias        = gyro_bias;
SENS.gyro_white_noise = gyro_white_noise;
SENS.st_dq_noise      = st_dq_noise;
SENS.st_valid         = st_valid;
SENS.N_st_meas        = sum(st_valid);
SENS.outage_enable    = outage_enable;

% -------------------------------------------------------------------------
% 4.  STANDALONE 600-SECOND SENSOR SIMULATION PASS (SANITY VERIFICATION)
%     Evaluates sensor_model_step along a representative Nadir + damped
%     oscillation trajectory to verify noise statistics and generate plots.
% -------------------------------------------------------------------------
q_ref_sim     = zeros(4, N);
omega_ref_sim = zeros(3, N);
gyro_meas_ref = zeros(3, N);
st_meas_ref   = zeros(4, N);

q_curr = ENV.q_true_0;
for k = 1:N
    % Representative damped attitude motion around LVLH Nadir rate
    decay = exp(-t(k) / 45);
    w_osc = [ 0.15 * deg2rad(1) * decay * cos(2*pi*t(k)/25); ...
             -ENV.n_orb - 0.10 * deg2rad(1) * decay * sin(2*pi*t(k)/30); ...
              0.12 * deg2rad(1) * decay * cos(2*pi*t(k)/35) ];

    q_ref_sim(:, k)     = q_curr;
    omega_ref_sim(:, k) = w_osc;

    % Call the exact online closed-loop sensor step function
    [gyro_meas_ref(:, k), st_meas_ref(:, k), ~] = ...
        sensor_model_step(q_curr, w_osc, k, SENS);

    % Propagate reference quaternion to k+1
    if k < N
        Xi = [q_curr(4)*eye(3) + skew(q_curr(1:3)); -q_curr(1:3)'];
        q_curr = q_curr + 0.5 * dt * Xi * w_osc;
        q_curr = q_curr / norm(q_curr);
    end
end

% Compute Star Tracker total 3D angular error & cross-boresight error [arcsec]
st_idx       = find(st_valid);
st_t         = t(st_idx);
st_err_tot   = zeros(1, length(st_idx));
st_err_cb_xy = zeros(1, length(st_idx));

for idx = 1:length(st_idx)
    k = st_idx(idx);
    dq_err = quat_mult(st_meas_ref(:, k), quat_inv(q_ref_sim(:, k)));
    if dq_err(4) < 0, dq_err = -dq_err; end
    rot_vec_rad       = 2 * dq_err(1:3);
    st_err_tot(idx)   = rad2deg(norm(rot_vec_rad)) * 3600;        % [arcsec]
    st_err_cb_xy(idx) = rad2deg(norm(rot_vec_rad(1:2))) * 3600;   % [arcsec]
end

gyro_white_arcsec_s = rad2deg(gyro_white_noise(1, :)) * 3600;     % [arcsec/s]

SENS.ref_sim.q_ref          = q_ref_sim;
SENS.ref_sim.omega_ref      = omega_ref_sim;
SENS.ref_sim.gyro_meas      = gyro_meas_ref;
SENS.ref_sim.st_meas        = st_meas_ref;
SENS.ref_sim.st_err_arcsec  = st_err_tot;
SENS.ref_sim.st_cb_arcsec   = st_err_cb_xy;

fprintf('  Gyroscope samples : %d (%.0f Hz) | white std = %.2f arcsec/s (spec %.2f)\n', ...
        N, 1/dt, std(gyro_white_arcsec_s), rad2deg(sigma_gyro)*3600);
fprintf('  Final gyro |bias| : %.2f arcsec/s\n', ...
        rad2deg(norm(gyro_bias(:, end))) * 3600);
fprintf('  Star Tracker hits : %d updates (%.1f Hz)\n', SENS.N_st_meas, ENV.f_st);
fprintf('  ST mean 3D error  : %.2f arcsec  | mean XY cross-boresight = %.2f arcsec\n', ...
        mean(st_err_tot), mean(st_err_cb_xy));

% -------------------------------------------------------------------------
% 5.  PUBLICATION-STYLE SANITY PLOTS (Matches Project 1 Figure Style)
% -------------------------------------------------------------------------
if show_plots
    figure('Name','M1 — IMU & Star Tracker Sensor Simulation', ...
           'NumberTitle','off', 'Position',[90 90 1240 640]);

    % Subplot 1: Gyro X measured vs true angular rate
    subplot(2,2,1);
    plot(t, rad2deg(gyro_meas_ref(1,:)), 'Color',[0 0.447 0.741], 'LineWidth', 0.8);
    hold on;
    plot(t, rad2deg(omega_ref_sim(1,:)), 'k--', 'LineWidth', 1.4);
    xlabel('Time [s]'); ylabel('\omega_x [deg/s]');
    title('IMU Gyroscope (X-Axis) — Measured vs True');
    legend('Measured (\omega_x + b_x + \eta)','True \omega_x','Location','northeast');
    grid on; hold off;

    % Subplot 2: 3-Axis True Gyro Bias Random Walk [arcsec/s]
    subplot(2,2,2);
    plot(t, rad2deg(gyro_bias(1,:))*3600, 'Color',[0.850 0.325 0.098], 'LineWidth', 1.1);
    hold on;
    plot(t, rad2deg(gyro_bias(2,:))*3600, 'Color',[0.466 0.674 0.188], 'LineWidth', 1.1);
    plot(t, rad2deg(gyro_bias(3,:))*3600, 'Color',[0.000 0.447 0.741], 'LineWidth', 1.1);
    xlabel('Time [s]'); ylabel('Gyro Bias [arcsec/s]');
    title('True Gyroscope Bias Drift — Random Walk');
    legend('b_x','b_y','b_z','Location','northeast');
    grid on; hold off;

    % Subplot 3: 1 Hz Star Tracker Attitude Error [arcsec]
    subplot(2,2,3);
    plot(st_t, st_err_tot, 'o', 'Color',[0.494 0.184 0.556], ...
         'MarkerSize', 3, 'MarkerFaceColor',[0.494 0.184 0.556]);
    hold on;
    plot(st_t, st_err_cb_xy, '.', 'Color',[0 0.447 0.741], 'MarkerSize', 5);
    plot([t(1) t(end)], [10 10], 'k--', 'LineWidth', 1.2);
    plot([t(1) t(end)], [30 30], 'r-.', 'LineWidth', 1.1);
    xlabel('Time [s]'); ylabel('Pointing Measurement Error [arcsec]');
    title('Star Tracker 1 Hz Observation Error');
    legend('Total 3D Error','Cross-Boresight (XY)','10" CB Spec','30" Roll Spec', ...
           'Location','northeast');
    grid on; hold off;

    % Subplot 4: Gyro White Noise Histogram vs Gaussian PDF
    subplot(2,2,4);
    [counts, centers] = hist(gyro_white_arcsec_s, 38);
    bar(centers, counts, 0.9, 'FaceColor',[0 0.447 0.741], 'EdgeColor','none');
    hold on;
    sig_as = rad2deg(sigma_gyro) * 3600;
    x_pdf  = linspace(min(centers), max(centers), 150);
    bin_w  = centers(2) - centers(1);
    y_pdf  = N * bin_w * (1 / (sqrt(2*pi)*sig_as)) * exp(-0.5*(x_pdf/sig_as).^2);
    plot(x_pdf, y_pdf, 'r-', 'LineWidth', 1.8);
    xlabel('Noise Error [arcsec/s]'); ylabel('Sample Count');
    title('IMU Gyro White Noise Distribution (X-Axis)');
    legend('Simulated Samples','Analytical Gaussian','Location','northeast');
    grid on; hold off;

    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Module 1 — Online IMU Gyroscope & Star Tracker Simulation');
    end

    fig_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
    set(gcf, 'Color', 'w');
    print(gcf, fullfile(fig_dir, 'm1_sensors.png'), '-dpng', '-r300');
end

fprintf('[M1] Done. SENS struct ready for Module 2 (UKF) & Module 4 (Closed-Loop).\n\n');

if nargout == 0
    assignin('caller', 'SENS', SENS);
end

end

% =========================================================================
% LOCAL HELPER FUNCTIONS
% =========================================================================
function S = skew(v)
S = [  0    -v(3)  v(2); ...
       v(3)  0    -v(1); ...
      -v(2)  v(1)  0   ];
end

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
