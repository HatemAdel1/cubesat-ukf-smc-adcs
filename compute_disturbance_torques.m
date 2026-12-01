function [tau_total, tau_gg, tau_srp, tau_mag] = compute_disturbance_torques(q_body, r_eci, s_eci, B_eci, ecl_flag, ENV, J_use)
% =========================================================================
% compute_disturbance_torques.m
% Closed-Loop CubeSat ADCS Project — Environmental Disturbance Models (M0)
%
% Computes the three primary Low Earth Orbit (LEO) environmental
% disturbance torques acting on the CubeSat in the spacecraft Body frame,
% given the instantaneous true attitude quaternion q_body = [qv(3x1); q4].
%
% Disturbance Models (550 km LEO):
%   1. Gravity Gradient Torque       : tau_gg  = (3*mu / r^3) * (n_b x J*n_b)
%   2. Solar Radiation Pressure (SRP): tau_srp = r_cp x F_srp(s_b)
%   3. Residual Magnetic Torque      : tau_mag = m_res x B_b
%
% Inputs:
%   q_body   - [4x1] True attitude quaternion [q1; q2; q3; q4] (q4 scalar)
%   r_eci    - [3x1] Spacecraft position vector in ECI frame [m]
%   s_eci    - [3x1] Unit vector from spacecraft/Earth to Sun in ECI [-]
%   B_eci    - [3x1] Geomagnetic field vector in ECI frame [T]
%   ecl_flag - [scalar] 1 = sunlit, 0 = in Earth cylindrical shadow (eclipse)
%   ENV      - Struct from closed_loop_environment.m
%   J_use    - (Optional) [3x3] Spacecraft inertia matrix [kg*m^2]
%              Defaults to ENV.J_true if omitted.
%
% Outputs:
%   tau_total - [3x1] Total environmental disturbance torque in Body [N*m]
%   tau_gg    - [3x1] Gravity gradient torque in Body [N*m]
%   tau_srp   - [3x1] Solar radiation pressure torque in Body [N*m]
%   tau_mag   - [3x1] Residual magnetic disturbance torque in Body [N*m]
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

if nargin < 7 || isempty(J_use)
    J_use = ENV.J_true;
end

% Normalize quaternion and compute ECI-to-Body Direction Cosine Matrix
q_body = q_body(:) / norm(q_body);
C_bi   = quat_to_dcm(q_body);

% -------------------------------------------------------------------------
% 1. GRAVITY GRADIENT TORQUE (Attitude-dependent nonlinear torque)
%    n_b    = unit nadir vector expressed in Body frame
%    tau_gg = (3 * mu / ||r||^3) * cross(n_b, J * n_b)
% -------------------------------------------------------------------------
r_norm   = norm(r_eci);
n_eci    = -r_eci(:) / r_norm;        % unit nadir vector in ECI
n_body   = C_bi * n_eci;              % unit nadir vector in Body
gg_coeff = 3 * ENV.mu / (r_norm^3);
tau_gg   = gg_coeff * cross(n_body, J_use * n_body);

% -------------------------------------------------------------------------
% 2. SOLAR RADIATION PRESSURE (SRP) TORQUE
%    Projected area depends on Sun incidence angle on the 3 orthogonal faces:
%      A_proj(s_b) = sum_i A_face(i) * |s_b(i)|
%      F_srp       = -ecl_flag * P_sun * (1 + Cr) * A_proj * s_b
%      tau_srp     = r_cp x F_srp
% -------------------------------------------------------------------------
if ecl_flag > 0
    s_body = C_bi * (s_eci(:) / norm(s_eci));
    A_proj = sum(ENV.dist.srp_face_areas(:) .* abs(s_body));
    F_srp  = -ecl_flag * ENV.dist.P_sun * (1 + ENV.dist.Cr) * A_proj * s_body;
    tau_srp = cross(ENV.dist.r_cp(:), F_srp);
else
    tau_srp = zeros(3, 1);
end

% -------------------------------------------------------------------------
% 3. RESIDUAL MAGNETIC DIPOLE DISTURBANCE TORQUE
%    B_body  = C_bi * B_eci
%    tau_mag = m_res x B_body
% -------------------------------------------------------------------------
B_body  = C_bi * B_eci(:);
tau_mag = cross(ENV.dist.m_res(:), B_body);

% -------------------------------------------------------------------------
% 4. TOTAL ENVIRONMENTAL DISTURBANCE TORQUE (with optional stress multiplier)
% -------------------------------------------------------------------------
mult      = ENV.dist.scale_factor;
tau_gg    = mult * tau_gg;
tau_srp   = mult * tau_srp;
tau_mag   = mult * tau_mag;
tau_total = tau_gg + tau_srp + tau_mag;

end

% =========================================================================
% LOCAL HELPER FUNCTION
% =========================================================================
function C = quat_to_dcm(q)
% quat_to_dcm  —  Maps Inertial vector to Body vector: v_b = C(q) * v_i
% Convention   :  q = [qv(3x1); q4], q4 = scalar part
% Consistent with kinematics q_dot = 0.5 * Xi(q) * omega_body
qv = q(1:3);
q4 = q(4);
S  = [  0     -qv(3)  qv(2); ...
        qv(3)  0     -qv(1); ...
       -qv(2)  qv(1)  0    ];
C  = (q4^2 - dot(qv, qv)) * eye(3) + 2 * (qv * qv') - 2 * q4 * S;
end
