# Closed-Loop CubeSat ADCS — UKF + Sliding Mode Control vs PD Control

![MATLAB](https://img.shields.io/badge/MATLAB-R2021a%2B-orange?logo=mathworks)
![License](https://img.shields.io/badge/License-MIT-blue)
![Status](https://img.shields.io/badge/Status-In%20Progress%20%28M0--M5%20Complete%29-yellow)
![Orbit](https://img.shields.io/badge/LEO-550%20km%20SSO-informational)
![Control](https://img.shields.io/badge/Control-SMC%20vs%20PD%20%2B%20RW-purple)

> A closed-loop Attitude Determination and Control System (ADCS) benchmark for a **6U LEO CubeSat Nadir-Pointing mission**, combining **6-State Error-State UKF** estimation with **Quaternion Sliding Mode Control (SMC)** vs **Quaternion PD Control** and **3-Axis Reaction Wheel** actuation under realistic LEO environmental disturbances.

**Author:** Hatem Adel Saber  
**Affiliation:** Space Electronics & Communications — Beni Suef University, Egypt  
**Context:** MSc Research — AI & Nonlinear Attitude Determination and Control Systems (ADCS)  
**Builds upon:** [`adcs-filter-comparison`](https://github.com/HatemAdel1/adcs-filter-comparison) (DOI: [`10.5281/zenodo.21250688`](https://doi.org/10.5281/zenodo.21250688))

---

## System Architecture

```text
  Environmental Disturbances (Gravity Gradient + SRP + Residual Magnetic)
                                     │
                                     ▼
  ┌─────────────────────────────────────────────────────────────────────┐
  │ True Spacecraft Dynamics (Euler Rigid-Body + Gyroscopic RW Coupling)│
  └───────────────┬─────────────────────────────────────┬───────────────┘
                  │                                     │
         ┌────────▼────────┐                   ┌────────▼────────┐
         │ IMU Gyroscope   │ (10 Hz)           │  Star Tracker   │ (1 Hz, 10"/30")
         └────────┬────────┘                   └────────┬────────┘
                  └──────────────────┬──────────────────┘
                                     ▼
                    ┌─────────────────────────────────┐
                    │  6-State Error-State UKF (M2)   │
                    │  [d_phi(3x1); d_bias(3x1)]      │
                    └────────────────┬────────────────┘
                                     │  q_est, omega_est
                        ┌────────────┴────────────┐
                        ▼                         ▼
             ┌────────────────────┐    ┌────────────────────┐
             │ Quaternion PD (M3a)│    │ Quaternion SMC(M3b)│
             │ Baseline Feedback  │    │ Boundary-Layer sat │
             └──────────┬─────────┘    └──────────┬─────────┘
                        └────────────┬────────────┘
                                     ▼  tau_cmd
                    ┌─────────────────────────────────┐
                    │  3-Axis Reaction Wheels (M4)    │
                    │  Motor Lag + Torque/Mom Limits  │
                    └─────────────────────────────────┘
```

---

## Modular Roadmap

| Module | File(s) | Description | Status |
| :--- | :--- | :--- | :---: |
| **M0** | `closed_loop_environment.m`, `compute_disturbance_torques.m` | 550 km SSO orbit, LVLH Nadir reference, 6U CubeSat inertia, RW & sensor specs, and 3 LEO disturbance models (GG + SRP + Magnetic) | ✅ Done |
| **M1** | `imu_and_star_tracker_simulation.m`, `sensor_model_step.m` | Common Random Number (CRN) noise & bias generator + online closed-loop IMU (10 Hz) & Star Tracker (1 Hz) measurement model | ✅ Done |
| **M2** | `unscented_kalman_filter.m`, `ukf_attitude_step.m` | Vectorized online 6-state Error-State UKF step (`0.0051°` / `18.5"` RMSE, Joseph-form covariance + `nearestSPD` protection) | ✅ Done |
| **M3a** | `pd_attitude_controller.m` | Quaternion PD baseline controller with shortest-path unwinding protection & gyroscopic feedforward decoupling | ✅ Done |
| **M3b** | `smc_attitude_controller.m`, `controller_design_verification.m` | Quaternion Sliding Mode Controller with `tanh(s/phi)` boundary layer (`0.00%` overshoot, chattering-free) | ✅ Done |
| **M4** | `reaction_wheel_dynamics.m`, `run_closed_loop_sim.m` | 3-axis Reaction Wheel actuator dynamics (50 ms BLDC lag, torque/RPM limits, bearing drag), RK4 rigid-body coupling, and full UKF+PD vs UKF+SMC benchmark | ✅ Done |
| **M5** | `performance_and_stress_tests.m` | 6-scenario closed-loop stress & robustness suite (Nominal, $+25\%$ $\Delta J$, $\times 10$ Torque Storm, Degraded Sensors, ST Outage, Worst Case) | ✅ Done |
| **M6** | `monte_carlo_validation.m`, `run_full_simulation.m` | 50-run Monte Carlo statistical validation (Wilcoxon signed-rank test & Cohen's *d*) + Master Script & CI | ⏳ Next |

---

## Generated Simulation Figures (300 DPI)

### Module 5 — Closed-Loop Stress & Robustness Analysis (`S1 – S6`)
![Module 5 Stress Robustness](figures/m5_stress_robustness.png)

### Module 4 — Full Closed-Loop ADCS: UKF + Reaction Wheels (PD vs SMC)
![Module 4 Closed-Loop Comparison](figures/m4_closed_loop_comparison.png)

### Module 3 — Quaternion PD vs Sliding Mode Controller Verification
![Module 3 Controllers Verification](figures/m3_controllers_verification.png)

### Module 2 — 6-State Error-State UKF Verification
![Module 2 UKF Estimation](figures/m2_ukf_estimation.png)

### Module 1 — IMU Gyroscope & 1 Hz Star Tracker Simulation
![Module 1 Sensor Simulation](figures/m1_sensors.png)

### Module 0 — 550 km SSO Orbit & LEO Disturbance Environment
![Module 0 Environment](figures/m0_environment.png)

---

## License

MIT License — free to use, modify, and distribute with attribution.
