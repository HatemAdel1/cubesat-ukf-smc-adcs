function [tau_cmd, debug_out] = pd_attitude_controller(q_est, omega_est, q_d, omega_d, alpha_d, h_rw, ENV, pd_params)
% =========================================================================
% pd_attitude_controller.m
% Closed-Loop CubeSat ADCS Project — Module 3a: Quaternion PD Controller
%
% Implements the nonlinear Quaternion Proportional-Derivative (PD) attitude
% tracking controller with shortest-path unwinding protection and nominal
% gyroscopic + LVLH reference feedforward decoupling (Wie et al., JGCD).
%
% Control Law:
%   q_e     = q_d^{-1} (x) q_est          (enforcing q_e4 >= 0 shortest path)
%   omega_e = omega_est - C(q_e) * omega_d
%   tau_ff  = omega_est x (J_nom*omega_est + h_rw)
%             - J_nom * (omega_e x (C(q_e)*omega_d) - C(q_e)*alpha_d)
%   tau_cmd = -Kp * q_ev - Kd * omega_e + tau_ff
%
% Gain Selection (Natural frequency omega_n & damping ratio zeta):
%   For small angles q_ev ~ 0.5*theta_e:
%     Kp = 2 * omega_n^2 * diag(J_nom)
%     Kd = 2 * zeta * omega_n * diag(J_nom)
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

if ischar(q_est) && strcmpi(q_est, 'defaults')
    % Convenience call: params = pd_attitude_controller('defaults', ENV)
    tau_cmd = default_pd_params(omega_est);
    return;
end
if nargin < 8 || isempty(pd_params)
    pd_params = default_pd_params(ENV);
end

J_nom = ENV.J_nom;

% -------------------------------------------------------------------------
% 1.  ATTITUDE & ANGULAR VELOCITY TRACKING ERRORS
% -------------------------------------------------------------------------
q_est = q_est(:) / norm(q_est);
q_d   = q_d(:)   / norm(q_d);

% Relative error quaternion q_e = q_d^{-1} (x) q_est
q_e = quat_mult(quat_inv(q_d), q_est);

% Shortest-path hemisphere enforcement (prevents 360-deg unwinding)
if q_e(4) < 0
    q_e = -q_e;
end
q_ev = q_e(1:3);

% Desired angular velocity mapped to Body frame: omega_d_body = C(q_e)*omega_d
C_bd         = quat_to_dcm(q_e);
omega_d_body = C_bd * omega_d(:);
omega_e      = omega_est(:) - omega_d_body;

% -------------------------------------------------------------------------
% 2.  GYROSCOPIC & REFERENCE FEEDFORWARD + PD FEEDBACK LAW
% -------------------------------------------------------------------------
total_ang_mom = J_nom * omega_est(:) + h_rw(:);
tau_gyro      = cross(omega_est(:), total_ang_mom);
tau_ref       = -J_nom * (cross(omega_e, omega_d_body) - C_bd * alpha_d(:));

tau_fb  = -pd_params.Kp * q_ev - pd_params.Kd * omega_e;
tau_cmd = tau_fb + tau_gyro + tau_ref;

% Optional actuator command pre-saturation flag (RW hardware also saturates)
if isfield(pd_params, 'saturate_cmd') && pd_params.saturate_cmd
    tau_cmd = max(-ENV.rw.tau_max, min(ENV.rw.tau_max, tau_cmd));
end

if nargout > 1
    debug_out.q_e          = q_e;
    debug_out.omega_e      = omega_e;
    debug_out.att_err_deg  = rad2deg(2 * asin(min(1, norm(q_ev))));
    debug_out.tau_fb       = tau_fb;
end

end

% =========================================================================
% DEFAULT GAIN DESIGN & QUATERNION HELPERS
% =========================================================================

function params = default_pd_params(ENV)
% Bandwidth omega_n = 0.18 rad/s, damping ratio zeta = 0.78
% Yields peak initial torque ~0.45 mN*m (< 2.0 mN*m RW limit) for 12 deg slew
omega_n = 0.18;   % [rad/s]
zeta    = 0.78;   % [-]
J_diag  = diag(diag(ENV.J_nom));

params.omega_n      = omega_n;
params.zeta         = zeta;
params.Kp           = 2 * (omega_n^2) * J_diag;
params.Kd           = 2 * zeta * omega_n * J_diag;
params.saturate_cmd = false;
end

function q_inv = quat_inv(q)
q_inv = [-q(1:3); q(4)];
end

function q_out = quat_mult(p, q)
pv = p(1:3); ps = p(4);
qv = q(1:3); qs = q(4);
q_out = [ps*qv + qs*pv + cross(pv, qv); ps*qs - dot(pv, qv)];
q_out = q_out / norm(q_out);
end

function C = quat_to_dcm(q)
qv = q(1:3); q4 = q(4);
S  = [0, -qv(3), qv(2); qv(3), 0, -qv(1); -qv(2), qv(1), 0];
C  = (q4^2 - dot(qv, qv)) * eye(3) + 2 * (qv * qv') - 2 * q4 * S;
end
