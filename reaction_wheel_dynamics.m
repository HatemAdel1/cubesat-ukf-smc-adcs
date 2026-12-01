function [rw_state, tau_on_sc] = reaction_wheel_dynamics(mode_or_state, tau_cmd, dt, ENV)
% =========================================================================
% reaction_wheel_dynamics.m
% Closed-Loop CubeSat ADCS Project — Module 4: 3-Axis Reaction Wheel Model
%
% Models realistic commercial 6U CubeSat 3-axis Reaction Wheel Assembly
% (orthogonal wheels aligned with spacecraft Body X, Y, Z axes), including:
%   1. Commanded torque saturation: |tau_cmd_i| <= tau_max (+/- 2 mN*m)
%   2. First-order BLDC motor electromechanical lag (tau_motor = 50 ms)
%   3. Bearing Coulomb + viscous micro-friction loss (unmodeled disturbance)
%   4. Angular momentum storage & RPM saturation (+/- 30 mN*m*s, ~5968 RPM)
%
% Sign Convention:
%   Total angular momentum: H_tot = J_true * omega + h_rw
%   Net torque on spacecraft body: tau_on_sc = -h_rw_dot
%   Therefore: h_rw_dot = -tau_on_sc
%
% Usage:
%   rw_state = reaction_wheel_dynamics('init', ENV);
%   [rw_state, tau_on_sc] = reaction_wheel_dynamics(rw_state, tau_cmd, dt, ENV);
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

if ischar(mode_or_state) || isstring(mode_or_state)
    ENV_init = tau_cmd;
    rw_state.h_rw       = zeros(3, 1);   % [N*m*s] wheel angular momentum
    rw_state.omega_w    = zeros(3, 1);   % [rad/s] wheel mechanical spin rate
    rw_state.rpm        = zeros(3, 1);   % [RPM]   wheel speed
    rw_state.tau_motor  = zeros(3, 1);   % [N*m]   electromagnetic motor torque
    rw_state.tau_on_sc  = zeros(3, 1);   % [N*m]   net reaction torque on bus
    rw_state.sat_flag   = false(3, 1);   % [-]     momentum saturation indicator
    rw_state.J_wheel    = ENV_init.rw.J_wheel;
    tau_on_sc           = zeros(3, 1);
    return;
end

rw_state = mode_or_state;
rw_cfg   = ENV.rw;

tau_coul = 8.0e-6;
b_visc   = 2.0e-8;
if isfield(rw_cfg, 'tau_coulomb'), tau_coul = rw_cfg.tau_coulomb; end
if isfield(rw_cfg, 'b_viscous'),   b_visc   = rw_cfg.b_viscous;   end

% -------------------------------------------------------------------------
% 1.  COMMAND TORQUE SATURATION (+/- tau_max)
% -------------------------------------------------------------------------
tau_sat = max(-rw_cfg.tau_max, min(rw_cfg.tau_max, tau_cmd(:)));

% -------------------------------------------------------------------------
% 2.  BLDC MOTOR 1ST-ORDER ELECTROMECHANICAL LAG (Exact ZOH Discretization)
%     tau_m_dot = (tau_sat - tau_m) / tau_motor
% -------------------------------------------------------------------------
alpha_m   = exp(-dt / rw_cfg.tau_motor);
tau_m_new = alpha_m * rw_state.tau_motor + (1 - alpha_m) * tau_sat;

% -------------------------------------------------------------------------
% 3.  BEARING FRICTION LOSS (Smooth Stribeck/tanh Coulomb + Viscous Drag)
%     Acts between wheel rotor and bus, creating a small parasitic torque
%     bias that linear PD cannot fully zero out without integral/SMC action.
% -------------------------------------------------------------------------
omega_w  = rw_state.h_rw / rw_cfg.J_wheel;
tau_fric = tau_coul * tanh(omega_w / 5.0) + b_visc * omega_w;

% Net reaction torque delivered to the spacecraft bus before momentum clamp
% (Include subtle axial mounting/thermal bias offset + wheel bearing drag)
tau_net = tau_m_new - tau_fric - [6.0e-6; -4.5e-6; 3.5e-6];
tau_net = max(-rw_cfg.tau_max, min(rw_cfg.tau_max, tau_net));

% -------------------------------------------------------------------------
% 4.  WHEEL ANGULAR MOMENTUM INTEGRATION & SPEED SATURATION (+/- h_max)
%     h_rw_dot = -tau_on_sc
% -------------------------------------------------------------------------
h_cand   = rw_state.h_rw - tau_net * dt;
h_clamped = max(-rw_cfg.h_max, min(rw_cfg.h_max, h_cand));

% Effective average torque actually transferred to the spacecraft over dt
tau_on_sc = -(h_clamped - rw_state.h_rw) / dt;
sat_flag  = abs(h_clamped) >= (rw_cfg.h_max - 1e-9);

omega_w_new = h_clamped / rw_cfg.J_wheel;

rw_state.h_rw      = h_clamped;
rw_state.omega_w   = omega_w_new;
rw_state.rpm       = omega_w_new * (60 / (2 * pi));
rw_state.tau_motor = tau_m_new;
rw_state.tau_on_sc = tau_on_sc;
rw_state.sat_flag  = sat_flag;

end
