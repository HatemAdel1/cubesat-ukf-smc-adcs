% =========================================================================
% run_full_simulation.m
% Closed-Loop CubeSat ADCS Project — Master Execution Pipeline
%
% Runs all 6 modules in sequence (matching adcs-filter-comparison workflow):
%   Module 0 : closed_loop_environment.m         (550 km SSO & 3 LEO torques)
%   Module 1 : imu_and_star_tracker_simulation.m (10 Hz IMU + 1 Hz ST CRN)
%   Module 2 : unscented_kalman_filter.m         (6-State Error UKF check)
%   Module 3 : controller_design_verification.m  (PD vs SMC & chattering)
%   Module 4 : run_closed_loop_sim.m             (Full UKF + RW closed loop)
%   Module 5 : performance_and_stress_tests.m    (6 harsh stress scenarios)
%   Module 6 : monte_carlo_validation.m          (50-run statistical proof)
%
% All publication-grade figures (300 DPI PNG) are automatically saved into
% the ./figures/ directory.
%
% Author : Hatem Adel Saber
% MSc    : Space Electronics & Communications — Beni Suef University
% =========================================================================

clear; clc; close all;

fprintf('======================================================================\n');
fprintf('  CLOSED-LOOP CUBESAT ADCS BENCHMARK\n');
fprintf('  6-State Error UKF + Sliding Mode Control vs PD + Reaction Wheels\n');
fprintf('  Author: Hatem Adel Saber — Beni Suef University\n');
fprintf('======================================================================\n\n');

t_pipeline = tic;

%% MODULE 0 — Orbital & Disturbance Environment
ENV = closed_loop_environment(true);

%% MODULE 1 — IMU Gyroscope & 1 Hz Star Tracker Simulation
SENS = imu_and_star_tracker_simulation(ENV, true);

%% MODULE 2 — Online 6-State Error-State UKF Verification
UKF = unscented_kalman_filter(ENV, SENS, true, true);

%% MODULE 3 — Quaternion PD (M3a) vs Boundary-Layer SMC (M3b) Verification
M3 = controller_design_verification(ENV, true, true);

%% MODULE 4 — Full Closed-Loop ADCS (True Dynamics + UKF + RW: PD vs SMC)
SIM = run_closed_loop_sim(ENV, SENS, 'both', true, true);

%% MODULE 5 — 6-Scenario Stress & Robustness Analysis (S1 - S6)
STRESS = performance_and_stress_tests(ENV, true, true);

%% MODULE 6 — 50-Run Monte Carlo Statistical Validation
MC = monte_carlo_validation(ENV, 50, true, true);

%% EXECUTIVE SUMMARY
fprintf('======================================================================\n');
fprintf('  ALL MODULES COMPLETE IN %.1f min — EXECUTIVE SUMMARY\n', toc(t_pipeline)/60);
fprintf('======================================================================\n');
fprintf('  1. Online 6-State UKF RMSE     : %.4f deg (%.2f arcsec)\n', ...
        UKF.rmse_deg, UKF.rmse_arcsec);
fprintf('  2. Nominal Closed-Loop (S1)    : PD = %.4f deg | SMC = %.4f deg (-%.1f%%)\n', ...
        SIM.PD.pointing_rmse_deg, SIM.SMC.pointing_rmse_deg, SIM.improvement.rmse_pct);
fprintf('  3. Stress Suite Gain Range     : -%.1f%% to -%.1f%% across S1..S6\n', ...
        min(STRESS.improv_pct), max(STRESS.improv_pct));
fprintf('  4. Monte Carlo (N = %d) Mean   : PD = %.4f +/- %.4f deg\n', ...
        MC.N_mc, MC.stats.pd.mean, MC.stats.pd.std);
fprintf('                                   SMC = %.4f +/- %.4f deg (-%.1f%%)\n', ...
        MC.stats.smc.mean, MC.stats.smc.std, MC.stats.mean_gain_pct);
fprintf('  5. Statistical Significance    : Wilcoxon p = %.2e | Cohen''s d = %.2f\n', ...
        MC.stats.p_rmse, MC.stats.cohens_d_rmse);
fprintf('  6. Saved 300-DPI Figures       : ./figures/m0_*.png .. m6_*.png\n');
fprintf('======================================================================\n');
