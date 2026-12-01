function [tau_cmd, debug_out] = smc_attitude_controller(q_est, omega_est, q_d, omega_d, alpha_d, h_rw, ENV, smc_params)
% =========================================================================
% smc_attitude_controller.m
% Closed-Loop CubeSat ADCS Project — Module 3b: Quaternion Sliding Mode Control
%
% Implements a nonlinear Quaternion Sliding Mode Controller (SMC) on SO(3)
% with Gao's exponential reaching law and a continuous hyperbolic-tangent /
% saturation boundary layer to eliminate high-frequency torque chattering
% on the 3-axis Reaction Wheel assembly (Vadali 1986; Crassidis & Markley;
% Slotine & Li).
%
% Sliding Manifold:
%   q_e = q_d^{-1} (x) q_est        (with sgn_+(q_e4) shortest-path sign)
%   s   = omega_e + Lambda * sgn_+(q_e4) * q_ev
%
% Control Law (tau_SMC = tau_eq + tau_reach):
%   tau_eq    = omega_est x (J_nom*omega_est + h_rw)
%               - J_nom * (omega_e x (C(q_e)*omega_d) - C(q_e)*alpha_d)
%               - 0.5 * J_nom * Lambda * (q_e4*I_3 + skew(q_ev)) * omega_e
%   tau_reach = -K_reach * s - K_s * psi(s / phi)
%
% Boundary Layer psi(s / phi):
%   'tanh' (default) : smooth C^inf tanh(s ./ phi) -> zero RW chattering
%   'sat'            : piecewise-linear min(1, max(-1, s ./ phi))
%   'sign'           : discontinuous sign(s) (for chattering benchmark only)
%
% Lyapunov Stability Sketch:
%   V = 0.5 * s' * J_true * s  =>
%   V_dot = s' * (-K_reach*s - K_s*psi(s/phi) + d_lumped) < 0
%   outside ||s|| <= phi whenever K_s > ||d_lumped||_inf.
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

if ischar(q_est) && strcmpi(q_est, 'defaults')
    % Convenience call: params = smc_attitude_controller('defaults', ENV)
    tau_cmd = default_smc_params(omega_est);
    return;
end
if nargin < 8 || isempty(smc_params)
    smc_params = default_smc_params(ENV);
end

J_nom = ENV.J_nom;

% -------------------------------------------------------------------------
% 1.  SHORTEST-PATH ATTITUDE & ANGULAR RATE TRACKING ERRORS
% -------------------------------------------------------------------------
q_est = q_est(:) / norm(q_est);
q_d   = q_d(:)   / norm(q_d);

q_e = quat_mult(quat_inv(q_d), q_est);
if q_e(4) < 0
    q_e = -q_e;   % enforces sgn_+(q_e4) = +1 -> shortest rotation on SO(3)
end
q_ev = q_e(1:3);
q_e4 = q_e(4);

C_bd         = quat_to_dcm(q_e);
omega_d_body = C_bd * omega_d(:);
omega_e      = omega_est(:) - omega_d_body;

% -------------------------------------------------------------------------
% 2.  SLIDING MANIFOLD s = omega_e + Lambda * q_ev
% -------------------------------------------------------------------------
s = omega_e + smc_params.Lambda * q_ev;

% -------------------------------------------------------------------------
% 3.  EQUIVALENT CONTROL (Cancels Nominal Nonlinear Kinematics & Dynamics)
% -------------------------------------------------------------------------
total_ang_mom = J_nom * omega_est(:) + h_rw(:);
tau_gyro      = cross(omega_est(:), total_ang_mom);
tau_ref       = -J_nom * (cross(omega_e, omega_d_body) - C_bd * alpha_d(:));

% Quaternion error kinematics Jacobian: q_ev_dot = 0.5*(q_e4*I + skew(q_ev))*omega_e
E_qe      = q_e4 * eye(3) + skew(q_ev);
tau_slide = -0.5 * J_nom * smc_params.Lambda * (E_qe * omega_e);

tau_eq = tau_gyro + tau_ref + tau_slide;

% -------------------------------------------------------------------------
% 4.  ROBUST REACHING LAW WITH CHATTERING-SUPPRESSING BOUNDARY LAYER
% -------------------------------------------------------------------------
u_norm = s ./ smc_params.phi;
switch lower(smc_params.layer_type)
    case 'tanh'
        psi_s = tanh(u_norm);
    case 'sat'
        psi_s = max(-1.0, min(1.0, u_norm));
    case 'sign'
        psi_s = sign(s);
    otherwise
        psi_s = tanh(u_norm);
end

tau_reach = -smc_params.K_reach * s - smc_params.K_s .* psi_s;
tau_cmd   = tau_eq + tau_reach;

if isfield(smc_params, 'saturate_cmd') && smc_params.saturate_cmd
    tau_cmd = max(-ENV.rw.tau_max, min(ENV.rw.tau_max, tau_cmd));
end

if nargout > 1
    debug_out.q_e         = q_e;
    debug_out.omega_e     = omega_e;
    debug_out.s           = s;
    debug_out.att_err_deg = rad2deg(2 * asin(min(1, norm(q_ev))));
    debug_out.tau_eq      = tau_eq;
    debug_out.tau_reach   = tau_reach;
end

end

% =========================================================================
% DEFAULT SMC TUNING & HELPERS
% =========================================================================

function params = default_smc_params(ENV)
% Matched control-effort tuning (~0.6 mN*m initial peak torque for 12 deg
% slew — same actuator budget as PD, well within +/- 2.0 mN*m RW limit).
% Boundary layer phi matched to IMU noise floor (Slotine & Li rule:
% phi ~ 4*sigma_gyro) so gyro noise is NOT amplified into RW chattering.
J_diag = diag(diag(ENV.J_nom));

params.lambda       = 0.34;                         % [1/s] sliding decay rate
params.Lambda       = params.lambda * eye(3);       % [3x3] sliding slope
params.K_reach      = 0.34 * J_diag;                % [N*m*s] exponential rate
params.K_s          = 1.5e-4 * ones(3, 1);          % [N*m] robust switching gain
params.phi          = 2.0e-4 * ones(3, 1);          % [rad/s] boundary layer width
params.layer_type   = 'tanh';                       % 'tanh' | 'sat' | 'sign'
params.saturate_cmd = false;
end

function S = skew(v)
S = [0, -v(3), v(2); v(3), 0, -v(1); -v(2), v(1), 0];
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
C  = (q4^2 - dot(qv, qv)) * eye(3) + 2 * (qv * qv') - 2 * q4 * skew(qv);
end
