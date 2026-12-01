function ukf_state = ukf_attitude_step(mode_or_state, varargin)
% =========================================================================
% ukf_attitude_step.m
% Closed-Loop CubeSat ADCS Project — Module 2: Online 6-State Error UKF Step
%
% Implements a single discrete-time Predict + Update step of the 6-State
% Error-State Unscented Kalman Filter (Wan & van der Merwe scaled UKF on
% the SO(3) manifold) for online execution inside the closed-loop ADCS.
% Vectorized across all 2n+1 = 13 sigma points for high-speed Monte Carlo.
%
% Three-Layer Numerical Stability Architecture:
%   1. 6-State Error Representation [d_phi(3x1); d_b(3x1)] — avoids the
%      rank-deficient 4x4 quaternion covariance singularity.
%   2. Joseph-Form Covariance Update — guarantees symmetry & PSD preservation.
%   3. nearestSPD Eigenvalue Clamping Fallback — protects Cholesky factor
%      against round-off loss of positive definiteness.
%
% Usage:
%   % 1. Initialize filter state at k = 1:
%   ukf_state = ukf_attitude_step('init', ENV, gyro_meas_1, q_init_opt);
%
%   % 2. Propagate k -> k+1 and fuse Star Tracker (if valid at k+1):
%   ukf_state = ukf_attitude_step(ukf_state, gyro_k, gyro_kp1, ...
%                                 st_meas_kp1, st_valid_kp1, ENV);
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

% -------------------------------------------------------------------------
% MODE A: INITIALIZATION ('init')
% -------------------------------------------------------------------------
if ischar(mode_or_state) || isstring(mode_or_state)
    ENV         = varargin{1};
    gyro_meas_1 = varargin{2};
    if length(varargin) >= 3 && ~isempty(varargin{3})
        q_init = varargin{3}(:) / norm(varargin{3});
    else
        % Default: filter starts at desired Nadir reference q_d(:,1)
        % (12 deg away from q_true_0 — identical initial error to Project 1)
        q_init = ENV.q_d(:, 1) / norm(ENV.q_d(:, 1));
    end

    n      = 6;
    alpha  = 1e-3;
    beta   = 2;
    kappa  = 0;
    lambda = alpha^2 * (n + kappa) - n;
    gamma  = sqrt(n + lambda);

    ukf_state.n         = n;
    ukf_state.gamma     = gamma;
    ukf_state.Wm        = [lambda/(n + lambda), repmat(1/(2*(n + lambda)), 1, 2*n)];
    ukf_state.Wc        = [lambda/(n + lambda) + (1 - alpha^2 + beta), ...
                           repmat(1/(2*(n + lambda)), 1, 2*n)];
    ukf_state.q_est     = q_init;
    ukf_state.b_est     = zeros(3, 1);
    ukf_state.omega_est = gyro_meas_1(:) - ukf_state.b_est;
    ukf_state.P         = diag([1e-4 * ones(1, 3), 1e-6 * ones(1, 3)]);
    return;
end

% -------------------------------------------------------------------------
% MODE B: ONLINE STEP (k -> k+1)
% -------------------------------------------------------------------------
ukf_state    = mode_or_state;
gyro_k       = varargin{1}(:);
gyro_kp1     = varargin{2}(:);
st_meas_kp1  = varargin{3}(:);
st_valid_kp1 = varargin{4};
ENV          = varargin{5};

dt     = ENV.dt;
Q6     = ENV.Q6;
R_meas = ENV.R_meas;
gamma  = ukf_state.gamma;
Wm     = ukf_state.Wm;
Wc     = ukf_state.Wc;

q_est  = ukf_state.q_est;
b_est  = ukf_state.b_est;
P      = ukf_state.P;

% =========================================================================
% 1. PREDICT STEP (Vectorized over all 13 Sigma Points)
% =========================================================================
[L_pred, P] = safe_chol_lower(P);
Sc          = gamma * L_pred;
eps_sigma   = [zeros(6, 1), Sc, -Sc];                 % 6 x 13

dq_sig = rotvec_to_quat_mat(eps_sigma(1:3, :));       % 4 x 13
q_sig  = quat_mult_mat_vec(dq_sig, q_est);            % 4 x 13
b_sp   = bsxfun(@plus, b_est, eps_sigma(4:6, :));     % 3 x 13

% Exact exponential-map quaternion propagation for all 13 sigma points
omega_mat = bsxfun(@minus, gyro_k, b_sp);             % 3 x 13
dq_step   = rotvec_to_quat_mat(omega_mat * dt);       % 4 x 13
q_sp      = quat_mult_mat_mat(q_sig, dq_step);        % 4 x 13

% Align hemispheres with central sigma point before weighted chordal mean
dots = q_sp(:, 1)' * q_sp;
q_sp(:, dots < 0) = -q_sp(:, dots < 0);

q_pred = q_sp * Wm(:);
q_pred = q_pred / norm(q_pred);
b_pred = b_sp * Wm(:);

% Predicted 6x6 error covariance
dq_err = quat_mult_mat_vec(q_sp, [-q_pred(1:3); q_pred(4)]);
dq_err(:, dq_err(4, :) < 0) = -dq_err(:, dq_err(4, :) < 0);
eps_pred = [2 * dq_err(1:3, :); bsxfun(@minus, b_sp, b_pred)];   % 6 x 13
P_pred   = Q6 + bsxfun(@times, eps_pred, Wc) * eps_pred';
P_pred   = 0.5 * (P_pred + P_pred');

% =========================================================================
% 2. UPDATE STEP (Fuse 1 Hz Star Tracker Quaternion when Available)
% =========================================================================
if st_valid_kp1
    [L_upd, P_pred] = safe_chol_lower(P_pred);
    Sc2  = gamma * L_upd;
    eps2 = [zeros(6, 1), Sc2, -Sc2];                  % 6 x 13

    dq_u = rotvec_to_quat_mat(eps2(1:3, :));
    q_su = quat_mult_mat_vec(dq_u, q_pred);
    b_su = bsxfun(@plus, b_pred, eps2(4:6, :));

    dq_z = quat_mult_mat_vec(q_su, [-q_pred(1:3); q_pred(4)]);
    dq_z(:, dq_z(4, :) < 0) = -dq_z(:, dq_z(4, :) < 0);
    z_sigma = 2 * dq_z(1:3, :);                       % 3 x 13
    z_pred  = z_sigma * Wm(:);                        % 3 x 1

    dz_mat  = bsxfun(@minus, z_sigma, z_pred);        % 3 x 13
    eps_upd = [z_sigma; bsxfun(@minus, b_su, b_pred)];% 6 x 13

    Pzz = R_meas + bsxfun(@times, dz_mat, Wc) * dz_mat';
    Pzz = 0.5 * (Pzz + Pzz');
    Pxz = bsxfun(@times, eps_upd, Wc) * dz_mat';      % 6 x 3

    % Innovation from Star Tracker quaternion observation
    dq_meas = quat_mult_single(st_meas_kp1, [-q_pred(1:3); q_pred(4)]);
    if dq_meas(4) < 0
        dq_meas = -dq_meas;
    end
    innov = 2 * dq_meas(1:3) - z_pred;

    % Kalman gain & error-state injection onto manifold
    K  = Pxz / Pzz;
    dx = K * innov;

    dq_cor = rotvec_to_quat_mat(dx(1:3));
    q_est  = quat_mult_single(dq_cor, q_pred);
    b_est  = b_pred + dx(4:6);

    % Joseph-form covariance update for guaranteed PSD stability
    IKH = eye(6) - K * (Pxz' / P_pred);
    P   = IKH * P_pred * IKH' + K * R_meas * K';
else
    q_est = q_pred;
    b_est = b_pred;
    P     = P_pred;
end

q_est = q_est / norm(q_est);
if q_est(4) < 0
    q_est = -q_est;
end
P = 0.5 * (P + P');

ukf_state.q_est     = q_est;
ukf_state.b_est     = b_est;
ukf_state.omega_est = gyro_kp1 - b_est;
ukf_state.P         = P;

end

% =========================================================================
% VECTORIZED QUATERNION & MATRIX HELPERS
% =========================================================================

function dq = rotvec_to_quat_mat(Phi)
% Phi: 3 x M rotation vectors -> dq: 4 x M unit quaternions [qv; q4]
ang   = sqrt(sum(Phi.^2, 1));
half  = 0.5 * ang;
scale = 0.5 * ones(size(ang));
nz    = ang >= 1e-10;
scale(nz) = sin(half(nz)) ./ ang(nz);
dq    = [bsxfun(@times, Phi, scale); cos(half)];
dq    = bsxfun(@rdivide, dq, sqrt(sum(dq.^2, 1)));
end

function Q_out = quat_mult_mat_vec(P_mat, q)
% P_mat (4 x M) (x) single quaternion q (4 x 1)
pv = P_mat(1:3, :); ps = P_mat(4, :);
qv = q(1:3);        qs = q(4);
cx = [pv(2,:)*qv(3) - pv(3,:)*qv(2); ...
      pv(3,:)*qv(1) - pv(1,:)*qv(3); ...
      pv(1,:)*qv(2) - pv(2,:)*qv(1)];
Q_out = [qv * ps + qs * pv + cx; ...
         qs * ps - (qv' * pv)];
Q_out = bsxfun(@rdivide, Q_out, sqrt(sum(Q_out.^2, 1)));
end

function Q_out = quat_mult_mat_mat(P_mat, Q_mat)
% Elementwise column quaternion product P_mat(:,i) (x) Q_mat(:,i)
pv = P_mat(1:3, :); ps = P_mat(4, :);
qv = Q_mat(1:3, :); qs = Q_mat(4, :);
cx = [pv(2,:).*qv(3,:) - pv(3,:).*qv(2,:); ...
      pv(3,:).*qv(1,:) - pv(1,:).*qv(3,:); ...
      pv(1,:).*qv(2,:) - pv(2,:).*qv(1,:)];
Q_out = [bsxfun(@times, qv, ps) + bsxfun(@times, pv, qs) + cx; ...
         ps .* qs - sum(pv .* qv, 1)];
Q_out = bsxfun(@rdivide, Q_out, sqrt(sum(Q_out.^2, 1)));
end

function q_out = quat_mult_single(p, q)
pv = p(1:3); ps = p(4);
qv = q(1:3); qs = q(4);
q_out = [ps*qv + qs*pv + [pv(2)*qv(3)-pv(3)*qv(2); pv(3)*qv(1)-pv(1)*qv(3); pv(1)*qv(2)-pv(2)*qv(1)]; ...
         ps*qs - (pv' * qv)];
q_out = q_out / norm(q_out);
end

function [L, P_spd] = safe_chol_lower(P_in)
P_spd = 0.5 * (P_in + P_in');
[L, flag] = chol(P_spd, 'lower');
if flag ~= 0
    B      = P_spd;
    [V, D] = eig(B);
    d      = max(real(diag(D)), 1e-12);
    P_spd  = 0.5 * (V * diag(d) * V' + (V * diag(d) * V')');
    L      = chol(P_spd, 'lower');
end
end
