function ENV = closed_loop_environment(show_plots)
% =========================================================================
% closed_loop_environment.m
% Closed-Loop CubeSat ADCS Project — Module 0: Orbital & Physical Environment
%
% Mission     : 6U LEO CubeSat — Nadir Pointing Attitude Control
% Orbit       : 550 km circular Sun-Synchronous Orbit (i = 97.6 deg)
% Sim time    : 600 s  |  dt = 0.1 s  (6001 steps — matches Project 1)
% Estimation  : 6-State Error-State UKF (IMU Gyro + 1 Hz Star Tracker)
% Controllers : Quaternion Sliding Mode Control (SMC) vs Quaternion PD
% Actuation   : 3-Axis Reaction Wheel Assembly
% Disturbances: Gravity Gradient + Solar Radiation Pressure + Magnetic
%
% Usage:
%   ENV = closed_loop_environment();        % with sanity plot
%   ENV = closed_loop_environment(false);   % headless / batch mode
%   closed_loop_environment                 % populates ENV in workspace
%
% Author      : Hatem Adel Saber
% MSc         : Space Electronics & Communications — Beni Suef University
% =========================================================================

if nargin < 1 || isempty(show_plots)
    show_plots = true;
end

rng(42);   % fixed seed — reproducible baseline across runs

% -------------------------------------------------------------------------
% 1.  SIMULATION TIME VECTOR (Identical to Project 1)
% -------------------------------------------------------------------------
dt    = 0.1;            % [s]  control & estimation time step (10 Hz)
t_end = 600;            % [s]  total simulation duration (10 min)
t     = 0:dt:t_end;     % [s]  1xN time vector
N     = length(t);      % [-]  6001 steps

% -------------------------------------------------------------------------
% 2.  ORBITAL PARAMETERS (550 km Circular LEO — Sun-Synchronous)
% -------------------------------------------------------------------------
R_earth = 6371e3;                   % [m]       Earth mean radius
mu      = 3.986004418e14;           % [m^3/s^2] Earth gravitational param
alt     = 550e3;                    % [m]       orbital altitude (550 km)
r_orb   = R_earth + alt;            % [m]       orbital radius
inc     = deg2rad(97.6);            % [rad]     SSO inclination at 550 km
raan    = deg2rad(45.0);            % [rad]     right ascension of asc node
u0      = deg2rad(0.0);             % [rad]     initial argument of latitude

n_orb   = sqrt(mu / r_orb^3);       % [rad/s]   mean orbital motion
T_orb   = 2*pi / n_orb;             % [s]       orbital period (~5730 s)
v_orb   = sqrt(mu / r_orb);         % [m/s]     circular orbital speed

fprintf('=== Module 0: Closed-Loop ADCS Environment ===\n');
fprintf('  Altitude       : %.0f km (i = %.1f deg SSO)\n', alt/1e3, rad2deg(inc));
fprintf('  Orbital rate   : %.6f rad/s\n', n_orb);
fprintf('  Orbital period : %.1f s (%.2f min)\n', T_orb, T_orb/60);

% -------------------------------------------------------------------------
% 3.  3D ORBIT EPHEMERIS & DESIRED NADIR-POINTING REFERENCE (LVLH FRAME)
%
%   LVLH Reference Frame D = {x_D, y_D, z_D}:
%     +x_D = +v_hat        (along-track velocity direction — Roll axis)
%     +y_D = -h_hat        (orbit anti-normal              — Pitch axis)
%     +z_D = -r_hat        (Nadir: toward Earth center     — Yaw axis)
%
%   To keep +z_D pointing at Nadir over a spherical Earth, the LVLH frame
%   rotates at constant pitch rate omega_d = [0; -n_orb; 0] rad/s in D.
% -------------------------------------------------------------------------
R_raan = [ cos(raan), -sin(raan), 0; ...
           sin(raan),  cos(raan), 0; ...
           0,          0,         1 ];
R_inc  = [ 1,  0,         0; ...
           0,  cos(inc), -sin(inc); ...
           0,  sin(inc),  cos(inc) ];
R_peri_to_eci = R_raan * R_inc;

r_eci = zeros(3, N);
v_eci = zeros(3, N);
q_d   = zeros(4, N);

for k = 1:N
    u_k = u0 + n_orb * t(k);   % argument of latitude [rad]

    % Position and velocity in orbital plane -> ECI
    r_pf = r_orb * [cos(u_k); sin(u_k); 0];
    v_pf = v_orb * [-sin(u_k); cos(u_k); 0];

    r_eci(:,k) = R_peri_to_eci * r_pf;
    v_eci(:,k) = R_peri_to_eci * v_pf;

    % Construct exact ECI-to-LVLH DCM C_di
    z_d = -r_eci(:,k) / norm(r_eci(:,k));                 % Nadir
    h_v = cross(r_eci(:,k), v_eci(:,k));
    y_d = -h_v / norm(h_v);                               % Anti-normal
    x_d = cross(y_d, z_d);                                % Velocity
    C_di = [x_d'; y_d'; z_d'];                            % rows = LVLH axes

    q_d(:,k) = dcm_to_quat(C_di);
    % Enforce quaternion sign continuity (avoid q <-> -q jump)
    if k > 1 && dot(q_d(:,k), q_d(:,k-1)) < 0
        q_d(:,k) = -q_d(:,k);
    end
end

% Desired angular velocity & angular acceleration expressed in LVLH frame
omega_d = repmat([0; -n_orb; 0], 1, N);   % [rad/s]
alpha_d = zeros(3, N);                    % [rad/s^2] circular orbit

% Verify kinematic consistency between C_di->q_d and exact exponential map
q_kin_test = q_d(:,1);
dq_step = [0; sin(-0.5*n_orb*dt); 0; cos(-0.5*n_orb*dt)];
for k = 1:N-1
    q_kin_test = quat_mult(q_kin_test, dq_step);
end
dq_chk = quat_mult(quat_inv(q_d(:,end)), q_kin_test);
if dq_chk(4) < 0, dq_chk = -dq_chk; end
kin_consistency_deg = rad2deg(2 * asin(min(1, norm(dq_chk(1:3)))));

% -------------------------------------------------------------------------
% 4.  SPACECRAFT INERTIA & INITIAL CONDITIONS (Post-Detumbling Acquisition)
% -------------------------------------------------------------------------
% 6U LEO CubeSat Inertia Tensor [kg*m^2] (distinct principal axes + products
% of inertia so Gravity Gradient and gyroscopic cross-coupling are active)
J_nom = [ 0.0850, -0.0020,  0.0015; ...
         -0.0020,  0.0750, -0.0010; ...
          0.0015, -0.0010,  0.0450 ];
J_true = J_nom;   % nominal scenario: true inertia matches model

% Initial attitude error: 12 deg off-nadir (matches Project 1)
init_att_err_deg = 12.0;
angle0 = deg2rad(init_att_err_deg);
axis0  = [1; 1; 1] / norm([1; 1; 1]);
dq0    = [axis0 * sin(angle0/2); cos(angle0/2)];

% q_e(0) = q_d(0)^{-1} (x) q_true(0) = dq0  =>  q_true(0) = q_d(0) (x) dq0
q_true_0 = quat_mult(q_d(:,1), dq0);

% Initial angular velocity: LVLH rate + realistic post-B-dot residual rate
C_bd_0       = quat_to_dcm(dq0);
omega_err_0  = deg2rad([0.15; -0.10; 0.12]);   % [rad/s] (~0.22 deg/s norm)
omega_true_0 = C_bd_0 * omega_d(:,1) + omega_err_0;

% -------------------------------------------------------------------------
% 5.  ENVIRONMENTAL DISTURBANCE FIELDS IN ECI (GG + SRP + Magnetic)
% -------------------------------------------------------------------------
% --- Sun vector & cylindrical Earth shadow (Eclipse) ---
sun_eci_dir = [1.0; 0.25; 0.15];
sun_eci_dir = sun_eci_dir / norm(sun_eci_dir);
s_eci       = repmat(sun_eci_dir, 1, N);
ecl_flag    = ones(1, N);

for k = 1:N
    proj_sun  = dot(r_eci(:,k), sun_eci_dir);
    perp_dist = norm(r_eci(:,k) - proj_sun * sun_eci_dir);
    if proj_sun < 0 && perp_dist < R_earth
        ecl_flag(k) = 0;   % spacecraft in Earth umbra
    end
end

% --- Tilted Geomagnetic Dipole Field B_eci(t) [Tesla] ---
B0_earth    = 3.12e-5;              % [T]     equatorial surface field
dipole_tilt = deg2rad(11.5);        % [rad]   geomagnetic dipole tilt
omega_earth = 7.2921159e-5;         % [rad/s] Earth sidereal rotation rate
B_eci       = zeros(3, N);

for k = 1:N
    alpha_m = omega_earth * t(k);
    m_hat_e = [sin(dipole_tilt)*cos(alpha_m); ...
               sin(dipole_tilt)*sin(alpha_m); ...
               cos(dipole_tilt)];
    r_hat   = r_eci(:,k) / r_orb;
    B_eci(:,k) = (B0_earth * (R_earth / r_orb)^3) * ...
                 (3 * dot(m_hat_e, r_hat) * r_hat - m_hat_e);
end

% Disturbance physical constants
dist.P_sun          = 4.54e-6;                  % [N/m^2] solar pressure at 1 AU
dist.Cr             = 0.60;                     % [-]     surface reflectivity
dist.srp_face_areas = [0.06; 0.12; 0.08];       % [m^2]   effective areas (x,y,z)
dist.r_cp           = [0.015; -0.012; 0.020];   % [m]     CoP - CoM offset
dist.m_res          = [0.015; -0.010; 0.020];   % [A*m^2] residual dipole moment
dist.scale_factor   = 1.0;                      % [-]     1.0 nominal (>1 stress)

% -------------------------------------------------------------------------
% 6.  REACTION WHEEL ASSEMBLY PARAMETERS (Commercial 6U CubeWheel Class)
% -------------------------------------------------------------------------
rw.tau_max     = 2.0e-3;            % [N*m]    max torque per axis (+/- 2 mN*m)
rw.h_max       = 30.0e-3;           % [N*m*s]  max momentum storage (+/- 30 mN*m*s)
rw.tau_motor   = 0.05;              % [s]      motor 1st-order time constant (50 ms)
rw.J_wheel     = 4.8e-5;            % [kg*m^2] single wheel axial rotor inertia
rw.tau_coulomb = 8.0e-6;            % [N*m]    bearing Coulomb stiction (0.4% of max)
rw.b_viscous   = 2.0e-8;            % [N*m*s/rad] bearing viscous drag coefficient
rw.rpm_max     = (rw.h_max / rw.J_wheel) * (60 / (2*pi));  % [RPM] (~5968 RPM)

% -------------------------------------------------------------------------
% 7.  SENSOR NOISE PARAMETERS (100% Identical to Project 1)
% -------------------------------------------------------------------------
sigma_gyro  = 5e-5;                 % [rad/s]   IMU gyro noise std per axis
sigma_bias  = 1e-6;                 % [rad/s^2] gyro bias random walk std
sigma_st_cb = 48e-6;                % [rad]     Star Tracker cross-boresight (10")
sigma_st_bs = 145e-6;               % [rad]     Star Tracker boresight/roll (30")
f_st        = 1.0;                  % [Hz]      Star Tracker update rate
step_st     = round(1 / (f_st * dt));

% 6x6 Error-State UKF process noise & 3x3 Star Tracker measurement noise
q_phi  = (sigma_gyro * dt)^2;
q_b    = (sigma_bias * dt)^2;
Q6     = diag([q_phi*ones(1,3), q_b*ones(1,3)]);
R_meas = diag([sigma_st_cb^2, sigma_st_cb^2, sigma_st_bs^2]);

% -------------------------------------------------------------------------
% 8.  PACKAGE INTO ENV STRUCT
% -------------------------------------------------------------------------
ENV.t                = t;
ENV.dt               = dt;
ENV.t_end            = t_end;
ENV.N                = N;

ENV.R_earth          = R_earth;
ENV.mu               = mu;
ENV.alt              = alt;
ENV.r_orb            = r_orb;
ENV.inc              = inc;
ENV.raan             = raan;
ENV.n_orb            = n_orb;
ENV.T_orb            = T_orb;

ENV.r_eci            = r_eci;
ENV.v_eci            = v_eci;
ENV.q_d              = q_d;
ENV.omega_d          = omega_d;
ENV.alpha_d          = alpha_d;

ENV.J_nom            = J_nom;
ENV.J_true           = J_true;
ENV.init_att_err_deg = init_att_err_deg;
ENV.q_true_0         = q_true_0;
ENV.omega_true_0     = omega_true_0;

ENV.s_eci            = s_eci;
ENV.ecl_flag         = ecl_flag;
ENV.B_eci            = B_eci;
ENV.dist             = dist;
ENV.rw               = rw;

ENV.sigma_gyro       = sigma_gyro;
ENV.sigma_bias       = sigma_bias;
ENV.sigma_st_cb      = sigma_st_cb;
ENV.sigma_st_bs      = sigma_st_bs;
ENV.f_st             = f_st;
ENV.step_st          = step_st;
ENV.Q6               = Q6;
ENV.R_meas           = R_meas;

% Stress-test configurations (used in Module 5)
ENV.stress.dist_mult     = 10.0;    % x10 environmental disturbances
ENV.stress.inertia_unc   = 0.25;    % +25% unmodeled inertia mismatch
ENV.stress.high_imu_mult = 10.0;    % x10 IMU noise
ENV.stress.high_st_mult  = 6.0;     % x6 Star Tracker noise
ENV.stress.outage_dur    = 100;     % 10 s blind every 60 s
ENV.stress.outage_period = 600;

% -------------------------------------------------------------------------
% 9.  EVALUATE NOMINAL DISTURBANCE PROFILE FOR SANITY CHECK
%     Evaluated along the orbit with a representative 12 deg off-nadir offset
%     so all three torque magnitudes can be inspected prior to closed-loop sim.
% -------------------------------------------------------------------------
tau_gg_prof  = zeros(3, N);
tau_srp_prof = zeros(3, N);
tau_mag_prof = zeros(3, N);
tau_tot_prof = zeros(3, N);

for k = 1:N
    q_sample = quat_mult(q_d(:,k), dq0);
    [tau_tot_prof(:,k), tau_gg_prof(:,k), tau_srp_prof(:,k), tau_mag_prof(:,k)] = ...
        compute_disturbance_torques(q_sample, r_eci(:,k), s_eci(:,k), B_eci(:,k), ecl_flag(k), ENV);
end

ENV.sanity.tau_gg_norm  = sqrt(sum(tau_gg_prof.^2,  1));
ENV.sanity.tau_srp_norm = sqrt(sum(tau_srp_prof.^2, 1));
ENV.sanity.tau_mag_norm = sqrt(sum(tau_mag_prof.^2, 1));
ENV.sanity.tau_tot_norm = sqrt(sum(tau_tot_prof.^2, 1));

fprintf('\n=== Spacecraft, Actuator & Disturbance Summary ===\n');
fprintf('  Principal J    : [%.4f, %.4f, %.4f] kg*m^2\n', sort(eig(J_nom), 'descend'));
fprintf('  Initial error  : %.1f deg  |  rate err = %.2f deg/s\n', ...
        init_att_err_deg, rad2deg(norm(omega_err_0)));
fprintf('  RW max torque  : %.2f mN*m |  max mom  = %.1f mN*m*s (%.0f RPM)\n', ...
        rw.tau_max*1e3, rw.h_max*1e3, rw.rpm_max);
fprintf('  Peak |tau_gg|  : %.3e N*m\n', max(ENV.sanity.tau_gg_norm));
fprintf('  Peak |tau_srp| : %.3e N*m  (Sunlit steps: %d/%d)\n', ...
        max(ENV.sanity.tau_srp_norm), sum(ecl_flag), N);
fprintf('  Peak |tau_mag| : %.3e N*m\n', max(ENV.sanity.tau_mag_norm));
fprintf('  Peak |tau_tot| : %.3e N*m\n', max(ENV.sanity.tau_tot_norm));
fprintf('  LVLH kinematic consistency check : %.2e deg\n', kin_consistency_deg);

% -------------------------------------------------------------------------
% 10. SANITY VISUALIZATION — Orbit, Reference Attitude, B-Field & Torques
% -------------------------------------------------------------------------
if show_plots
    figure('Name','M0 — Closed-Loop Environment & LEO Disturbances', ...
           'NumberTitle','off', 'Position',[80 80 1250 680]);

    % Subplot 1: 3D Orbit Segment & Earth Sphere
    subplot(2,2,1);
    [Xe, Ye, Ze] = sphere(24);
    surf(Xe*R_earth/1e3, Ye*R_earth/1e3, Ze*R_earth/1e3, ...
         'FaceColor',[0.20 0.45 0.75], 'EdgeColor',[0.7 0.8 0.9], 'FaceAlpha',0.35);
    hold on;
    u_full = linspace(0, 2*pi, 200);
    r_full = R_peri_to_eci * (r_orb * [cos(u_full); sin(u_full); zeros(size(u_full))]) / 1e3;
    plot3(r_full(1,:), r_full(2,:), r_full(3,:), 'k--', 'LineWidth', 0.9);
    plot3(r_eci(1,:)/1e3, r_eci(2,:)/1e3, r_eci(3,:)/1e3, 'r', 'LineWidth', 2.5);
    plot3(r_eci(1,1)/1e3, r_eci(2,1)/1e3, r_eci(3,1)/1e3, 'go', ...
          'MarkerSize', 7, 'MarkerFaceColor', 'g');
    xlabel('X_{ECI} [km]'); ylabel('Y_{ECI} [km]'); zlabel('Z_{ECI} [km]');
    title('550 km SSO Orbit & 600 s Sim Arc');
    legend('Earth','Full Orbit','600 s Arc','Start','Location','best');
    axis equal; grid on; view(40, 25); hold off;

    % Subplot 2: Desired Nadir-Pointing Quaternion q_d(t)
    subplot(2,2,2);
    plot(t, q_d(1,:), 'b', t, q_d(2,:), 'r', ...
         t, q_d(3,:), 'g', t, q_d(4,:), 'k', 'LineWidth', 1.2);
    xlabel('Time [s]'); ylabel('Quaternion components');
    title('Desired Nadir-Pointing Reference — q_d(t)');
    legend('q_{d1}','q_{d2}','q_{d3}','q_{d4} (scalar)','Location','best');
    grid on;

    % Subplot 3: Geomagnetic Field along Orbit in ECI [uT]
    subplot(2,2,3);
    B_norm_uT = sqrt(sum(B_eci.^2, 1)) * 1e6;
    plot(t, B_eci(1,:)*1e6, 'b', t, B_eci(2,:)*1e6, 'r', ...
         t, B_eci(3,:)*1e6, 'g', t, B_norm_uT, 'k--', 'LineWidth', 1.2);
    xlabel('Time [s]'); ylabel('Magnetic Field [\muT]');
    title('LEO Geomagnetic Field — B_{ECI}(t)');
    legend('B_x','B_y','B_z','||B||','Location','best');
    grid on;

    % Subplot 4: Environmental Disturbance Torque Magnitudes (Log Scale)
    subplot(2,2,4);
    semilogy(t, ENV.sanity.tau_tot_norm, 'k', 'LineWidth', 1.5); hold on;
    semilogy(t, ENV.sanity.tau_mag_norm, 'b--', 'LineWidth', 1.1);
    semilogy(t, ENV.sanity.tau_gg_norm,  'r-.', 'LineWidth', 1.1);
    semilogy(t, max(ENV.sanity.tau_srp_norm, 1e-11), 'g:', 'LineWidth', 1.3);
    xlabel('Time [s]'); ylabel('Torque Magnitude [N\cdotm]');
    title('LEO Environmental Disturbances (at 12^\circ Off-Nadir)');
    legend('Total ||\tau_{dist}||','Magnetic ||\tau_{mag}||', ...
           'Gravity Grad ||\tau_{gg}||','SRP ||\tau_{srp}||','Location','best');
    grid on; hold off;

    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Module 0 — Closed-Loop ADCS Orbital & Disturbance Environment');
    end

    fig_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
    set(gcf, 'Color', 'w');
    print(gcf, fullfile(fig_dir, 'm0_environment.png'), '-dpng', '-r300');
end

fprintf('\n[M0] Done. ENV struct ready with %d fields.\n\n', length(fieldnames(ENV)));

% If invoked without output argument (script-style), populate caller workspace
if nargout == 0
    assignin('caller', 'ENV', ENV);
end

end

% =========================================================================
% LOCAL HELPER FUNCTIONS
% =========================================================================

function S = skew(v)
% skew(v) — 3x3 skew-symmetric cross-product matrix
S = [  0    -v(3)  v(2); ...
       v(3)  0    -v(1); ...
      -v(2)  v(1)  0   ];
end

function q_inv = quat_inv(q)
% quat_inv — Unit quaternion conjugate [-qv; q4]
q_inv = [-q(1:3); q(4)];
end

function q_out = quat_mult(p, q)
% quat_mult — Hamilton quaternion product p (x) q, q = [qv(3x1); q4]
pv = p(1:3); ps = p(4);
qv = q(1:3); qs = q(4);
q_out = [ps*qv(:) + qs*pv(:) + cross(pv(:), qv(:)); ...
         ps*qs - dot(pv, qv)];
q_out = q_out / norm(q_out);
end

function C = quat_to_dcm(q)
% quat_to_dcm — Attitude matrix mapping Inertial -> Body: v_b = C(q) * v_i
qv = q(1:3); q4 = q(4);
C  = (q4^2 - dot(qv, qv)) * eye(3) + 2 * (qv * qv') - 2 * q4 * skew(qv);
end

function q = dcm_to_quat(C)
% dcm_to_quat — Shepperd's method (singularity-free DCM -> unit quaternion)
% Consistent with C(q) = (q4^2 - ||qv||^2)*I + 2*qv*qv' - 2*q4*skew(qv)
tr = trace(C);
if tr > 0
    S  = sqrt(tr + 1.0) * 2;
    q4 = 0.25 * S;
    q1 = (C(2,3) - C(3,2)) / S;
    q2 = (C(3,1) - C(1,3)) / S;
    q3 = (C(1,2) - C(2,1)) / S;
elseif (C(1,1) > C(2,2)) && (C(1,1) > C(3,3))
    S  = sqrt(1.0 + C(1,1) - C(2,2) - C(3,3)) * 2;
    q4 = (C(2,3) - C(3,2)) / S;
    q1 = 0.25 * S;
    q2 = (C(1,2) + C(2,1)) / S;
    q3 = (C(3,1) + C(1,3)) / S;
elseif C(2,2) > C(3,3)
    S  = sqrt(1.0 + C(2,2) - C(1,1) - C(3,3)) * 2;
    q4 = (C(3,1) - C(1,3)) / S;
    q1 = (C(1,2) + C(2,1)) / S;
    q2 = 0.25 * S;
    q3 = (C(2,3) + C(3,2)) / S;
else
    S  = sqrt(1.0 + C(3,3) - C(1,1) - C(2,2)) * 2;
    q4 = (C(1,2) - C(2,1)) / S;
    q1 = (C(3,1) + C(1,3)) / S;
    q2 = (C(2,3) + C(3,2)) / S;
    q3 = 0.25 * S;
end
q = [q1; q2; q3; q4];
q = q / norm(q);
if q(4) < 0
    q = -q;
end
end
