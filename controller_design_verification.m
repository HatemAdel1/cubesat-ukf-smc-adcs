function M3 = controller_design_verification(ENV, show_plots, save_fig)
% =========================================================================
% controller_design_verification.m
% Closed-Loop CubeSat ADCS Project — Module 3: PD vs SMC Design Verification
%
% Verifies and visualizes the mathematical properties of Module 3a (PD)
% and Module 3b (SMC) on the nonlinear 6U CubeSat rigid-body dynamics
% under elevated LEO disturbance + +25% inertia mismatch (ideal torque
% actuation, isolating controller physics before adding RW hardware & UKF
% in Module 4):
%   1. Pointing convergence & disturbance rejection (PD steady-state bias
%      vs SMC active disturbance cancellation)
%   2. Phase-plane trajectory onto the linear sliding surface s = 0
%   3. Sliding manifold ||s(t)|| convergence into boundary layer ||phi||
%   4. Chattering elimination proof: discontinuous sign(s) vs smooth tanh(s/phi)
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
    save_fig = true;
end

fprintf('=== Module 3: Quaternion PD vs SMC Controller Design Verification ===\n');

% Test over 180 s window with +25% unmodeled inertia + sustained disturbance
% (isolates nonlinear control theory & chattering suppression clearly)
env_test                   = ENV;
env_test.N                 = min(ENV.N, 1801);   % 180 s @ 0.1 s
env_test.t                 = ENV.t(1:env_test.N);
env_test.J_true            = ENV.J_nom * diag([1.25, 0.80, 1.20]);
env_test.dist.scale_factor = 25.0;               % strong LEO storm + parasitic bias

pd_params  = pd_attitude_controller('defaults', env_test);
smc_tanh   = smc_attitude_controller('defaults', env_test);
smc_sign   = smc_tanh;
smc_sign.layer_type = 'sign';

res_pd   = sim_ideal_rigid_body(env_test, 'pd',  pd_params);
res_tanh = sim_ideal_rigid_body(env_test, 'smc', smc_tanh);
res_sign = sim_ideal_rigid_body(env_test, 'smc', smc_sign);

% Chattering index: RMS of discrete torque variation ||tau(k+1) - tau(k)|| / dt
chat_pd   = sqrt(mean(sum((diff(res_pd.tau,   1, 2) / env_test.dt).^2, 1))) * 1e3;
chat_tanh = sqrt(mean(sum((diff(res_tanh.tau, 1, 2) / env_test.dt).^2, 1))) * 1e3;
chat_sign = sqrt(mean(sum((diff(res_sign.tau, 1, 2) / env_test.dt).^2, 1))) * 1e3;

ss = round(0.6 * env_test.N):env_test.N;
M3.t              = env_test.t;
M3.pd             = res_pd;
M3.smc_tanh       = res_tanh;
M3.smc_sign       = res_sign;
M3.pd_ss_deg      = sqrt(mean(res_pd.err_deg(ss).^2));
M3.smc_ss_deg     = sqrt(mean(res_tanh.err_deg(ss).^2));
M3.chat_pd_mNms   = chat_pd;
M3.chat_tanh_mNms = chat_tanh;
M3.chat_sign_mNms = chat_sign;

fprintf('  Peak torque (12° slew) : PD = %.3f mN*m | SMC(tanh) = %.3f mN*m\n', ...
        max(sqrt(sum(res_pd.tau.^2,1)))*1e3, max(sqrt(sum(res_tanh.tau.^2,1)))*1e3);
fprintf('  Settling time (<0.2°)  : PD = %.1f s    | SMC(tanh) = %.1f s\n', ...
        res_pd.settle_s, res_tanh.settle_s);
fprintf('  Overshoot              : PD = %.2f%%     | SMC(tanh) = %.2f%%\n', ...
        res_pd.overshoot_pct, res_tanh.overshoot_pct);
fprintf('  Steady-state RMSE      : PD = %.4f deg | SMC(tanh) = %.5f deg\n', ...
        M3.pd_ss_deg, M3.smc_ss_deg);
fprintf('  Torque rate RMS (chat) : sign(s) = %.2f mN*m/s vs tanh(s/phi) = %.4f mN*m/s (-%.1f%%)\n', ...
        chat_sign, chat_tanh, (1 - chat_tanh/chat_sign)*100);

% -------------------------------------------------------------------------
% PUBLICATION-QUALITY 4-PANEL CONTROLLER DESIGN FIGURE
% -------------------------------------------------------------------------
if show_plots
    t = env_test.t;
    fig = figure('Name','M3 — Quaternion PD vs Sliding Mode Controller Design', ...
                 'NumberTitle','off', 'Position',[80 80 1260 660], 'Color','w');

    % Subplot 1: Pointing Error Convergence (Log Scale highlights steady-state gap)
    subplot(2,2,1);
    semilogy(t, max(res_pd.err_deg, 1e-6), 'Color',[0 0.447 0.741], 'LineWidth', 1.6);
    hold on;
    semilogy(t, max(res_tanh.err_deg, 1e-6), 'Color',[0.850 0.325 0.098], 'LineWidth', 1.8);
    semilogy([t(1) t(end)], [0.2 0.2], 'k--', 'LineWidth', 1.0);
    xlabel('Time [s]'); ylabel('Pointing Error ||\theta_e|| [deg]');
    title('Attitude Error under \DeltaJ = +25% & Elevated Disturbances');
    legend('Quaternion PD (M3a)', 'Quaternion SMC — tanh (M3b)', '0.2^\circ Settling Spec', ...
           'Location','northeast');
    ylim([1e-5, 25]); grid on; hold off;

    % Subplot 2: Phase Plane Trajectory (q_e1 vs omega_e1) & Sliding Line s_1 = 0
    subplot(2,2,2);
    q1_grid = linspace(-0.02, 0.07, 100);
    s_line  = -rad2deg(smc_tanh.lambda * q1_grid);
    plot(q1_grid, s_line, 'k--', 'LineWidth', 1.3); hold on;
    plot(res_pd.q_ev(1,:),   rad2deg(res_pd.omega_e(1,:)), ...
         'Color',[0 0.447 0.741], 'LineWidth', 1.5);
    plot(res_tanh.q_ev(1,:), rad2deg(res_tanh.omega_e(1,:)), ...
         'Color',[0.850 0.325 0.098], 'LineWidth', 1.8);
    plot(res_tanh.q_ev(1,1), rad2deg(res_tanh.omega_e(1,1)), 'go', ...
         'MarkerSize', 7, 'MarkerFaceColor','g');
    plot(0, 0, 'kp', 'MarkerSize', 9, 'MarkerFaceColor','k');
    xlabel('Quaternion Error q_{e1} [-]'); ylabel('Rate Error \omega_{e,x} [deg/s]');
    title('Phase Portrait (X-Axis) — Reaching & Sliding Phase');
    legend('Sliding Manifold s_x = 0','PD Trajectory','SMC Trajectory','Start','Origin', ...
           'Location','northeast');
    grid on; hold off;

    % Subplot 3: Sliding Surface Norm ||s(t)|| vs Boundary Layer ||phi||
    subplot(2,2,3);
    s_norm_deg   = rad2deg(sqrt(sum(res_tanh.s.^2, 1)));
    phi_norm_deg = rad2deg(norm(smc_tanh.phi));
    semilogy(t, max(s_norm_deg, 1e-6), 'Color',[0.466 0.674 0.188], 'LineWidth', 1.7);
    hold on;
    semilogy([t(1) t(end)], [phi_norm_deg phi_norm_deg], 'r--', 'LineWidth', 1.3);
    xlabel('Time [s]'); ylabel('||s(t)|| [deg/s]');
    title('Sliding Surface Convergence into Boundary Layer');
    legend('Sliding Norm ||s(t)||', sprintf('Boundary Layer ||\\phi|| (%.3f^\\circ/s)', phi_norm_deg), ...
           'Location','northeast');
    grid on; hold off;

    % Subplot 4: Chattering Elimination Proof — Classical sign(s) vs Smooth tanh(s/phi)
    subplot(2,2,4);
    plot(t, res_sign.tau(1,:)*1e3, 'Color',[0.75 0.75 0.78], 'LineWidth', 0.8); hold on;
    plot(t, res_pd.tau(1,:)*1e3,   '--', 'Color',[0 0.447 0.741], 'LineWidth', 1.4);
    plot(t, res_tanh.tau(1,:)*1e3, 'Color',[0.850 0.325 0.098], 'LineWidth', 1.8);
    xlabel('Time [s]'); ylabel('Commanded Torque \tau_x [mN\cdotm]');
    title('Chattering Suppression: Discontinuous sign(s) vs Boundary-Layer tanh');
    legend('SMC with sign(s) (Chattering)', 'Quaternion PD', 'SMC with tanh(s/\phi) (Smooth)', ...
           'Location','northeast');
    ylim([-0.8, 0.8]); grid on; hold off;

    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Module 3 — Quaternion PD (M3a) vs Sliding Mode Control (M3b) Verification');
    end

    if save_fig
        fig_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
        if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
        print(fig, fullfile(fig_dir, 'm3_controllers_verification.png'), '-dpng', '-r300');
    end
end

fprintf('[M3] Done. Both controllers verified and ready for Module 4 (RW + UKF Closed Loop).\n\n');

if nargout == 0
    assignin('caller', 'M3', M3);
end

end

% =========================================================================
% RK4 RIGID-BODY HELPER FOR CONTROLLER VERIFICATION
% =========================================================================

function res = sim_ideal_rigid_body(ENV, ctrl_type, params)
N      = ENV.N;
dt     = ENV.dt;
J_true = ENV.J_true;
J_inv  = inv(J_true);

q_hist       = zeros(4, N);
w_hist       = zeros(3, N);
q_ev_hist    = zeros(3, N);
omega_e_hist = zeros(3, N);
s_hist       = zeros(3, N);
tau_hist     = zeros(3, N);
err_deg      = zeros(1, N);

q = ENV.q_true_0;
w = ENV.omega_true_0;
h_zero = zeros(3, 1);

for k = 1:N
    if strcmpi(ctrl_type, 'pd')
        [tau_cmd, dbg] = pd_attitude_controller(q, w, ENV.q_d(:,k), ...
            ENV.omega_d(:,k), ENV.alpha_d(:,k), h_zero, ENV, params);
        s_k = zeros(3, 1);
    else
        [tau_cmd, dbg] = smc_attitude_controller(q, w, ENV.q_d(:,k), ...
            ENV.omega_d(:,k), ENV.alpha_d(:,k), h_zero, ENV, params);
        s_k = dbg.s;
    end
    % Respect physical +/- 2 mN*m ceiling
    tau_act = max(-ENV.rw.tau_max, min(ENV.rw.tau_max, tau_cmd));

    q_hist(:, k)       = q;
    w_hist(:, k)       = w;
    q_ev_hist(:, k)    = dbg.q_e(1:3);
    omega_e_hist(:, k) = dbg.omega_e;
    s_hist(:, k)       = s_k;
    tau_hist(:, k)     = tau_act;
    err_deg(k)         = dbg.att_err_deg;

    if k < N
        % Add constant body-fixed parasitic torque (e.g. outgassing/thermal) + LEO torques
        [tau_d, ~, ~, ~] = compute_disturbance_torques(q, ENV.r_eci(:,k), ...
            ENV.s_eci(:,k), ENV.B_eci(:,k), ENV.ecl_flag(k), ENV, J_true);
        tau_ext = tau_act + tau_d + [1.5e-5; -1.2e-5; 1.0e-5];

        % RK4 integration of rigid-body Euler + Quaternion kinematics
        [dq1, dw1] = rb_rhs(q, w, tau_ext, J_true, J_inv);
        [dq2, dw2] = rb_rhs(qnorm(q + 0.5*dt*dq1), w + 0.5*dt*dw1, tau_ext, J_true, J_inv);
        [dq3, dw3] = rb_rhs(qnorm(q + 0.5*dt*dq2), w + 0.5*dt*dw2, tau_ext, J_true, J_inv);
        [dq4, dw4] = rb_rhs(qnorm(q + dt*dq3),     w + dt*dw3,     tau_ext, J_true, J_inv);

        q = qnorm(q + (dt/6)*(dq1 + 2*dq2 + 2*dq3 + dq4));
        w = w + (dt/6)*(dw1 + 2*dw2 + 2*dw3 + dw4);
    end
end

% Settling time (< 0.2 deg sustained) & overshoot (any axis crossing zero)
settle_s = NaN;
for k = 1:(N - 50)
    if all(err_deg(k:end) < 0.2)
        settle_s = ENV.t(k);
        break;
    end
end

% Overshoot measured on primary slew coordinate projection along initial error axis
e0_dir = q_ev_hist(:, 1) / norm(q_ev_hist(:, 1));
proj_e = e0_dir' * q_ev_hist;
min_neg = min(0, min(proj_e));
overshoot_pct = abs(min_neg) / proj_e(1) * 100;

res.q             = q_hist;
res.w             = w_hist;
res.q_ev          = q_ev_hist;
res.omega_e       = omega_e_hist;
res.s             = s_hist;
res.tau           = tau_hist;
res.err_deg       = err_deg;
res.settle_s      = settle_s;
res.overshoot_pct = overshoot_pct;
end

function [q_dot, w_dot] = rb_rhs(q, w, tau_total, J, J_inv)
Xi    = [q(4)*eye(3) + [0 -q(3) q(2); q(3) 0 -q(1); -q(2) q(1) 0]; -q(1:3)'];
q_dot = 0.5 * Xi * w;
w_dot = J_inv * (tau_total - cross(w, J * w));
end

function q = qnorm(q)
q = q / norm(q);
end
