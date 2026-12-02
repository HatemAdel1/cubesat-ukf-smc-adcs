# Closed-Loop CubeSat ADCS — 6-State Error UKF + Sliding Mode Control vs PD

[![ADCS Simulation CI](https://github.com/HatemAdel1/cubesat-ukf-smc-adcs/actions/workflows/ci.yml/badge.svg)](https://github.com/HatemAdel1/cubesat-ukf-smc-adcs/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24756213.svg)](https://doi.org/10.5281/zenodo.24756213)
![MATLAB](https://img.shields.io/badge/MATLAB-R2021a%2B-orange?logo=mathworks)
![License](https://img.shields.io/badge/License-MIT-blue)
![Status](https://img.shields.io/badge/Status-Complete-brightgreen)
![Monte Carlo](https://img.shields.io/badge/Monte%20Carlo-50%20runs-purple)
![Control](https://img.shields.io/badge/Control-SMC%20vs%20PD%20%2B%20RW-informational)

> A statistically validated **closed-loop Attitude Determination and Control System (ADCS)** benchmark for a **6U LEO CubeSat Nadir-Pointing mission**, integrating an online **6-State Error-State UKF** with **Quaternion Sliding Mode Control (SMC)** vs **Quaternion PD Control** and **3-Axis Reaction Wheel** actuation under realistic LEO environmental disturbances and parametric uncertainties.

**Author:** Hatem Adel Saber  
**Affiliation:** Space Electronics & Communications — Beni Suef University, Egypt  
**Context:** MSc Research — Nonlinear & AI-Based Attitude Determination and Control Systems (ADCS)  
**Builds upon:** [`adcs-filter-comparison`](https://github.com/HatemAdel1/adcs-filter-comparison) (DOI: [`10.5281/zenodo.21250688`](https://doi.org/10.5281/zenodo.21250688))

---

## Key Results (50-Run Dispersed Monte Carlo Benchmark)

| Architecture | Mean Pointing RMSE | Std | Median | Settling Time (`<0.5°`) | Overshoot | vs PD |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **UKF + SMC (`tanh`)** | **`0.0194°` (`69.8"`)** | `±0.0056°` | `0.0194°` | **`21.93 ± 0.67 s`** | **`0.10%`** | **`−93.4%`** ✅ |
| UKF + PD (Baseline) | `0.2942°` (`1059"`) | `±0.0877°` | `0.3055°` | `24.73 ± 8.38 s` | `3.04%` | baseline |

> **Statistical significance:** Paired Wilcoxon signed-rank test, ***p* = 7.79 × 10⁻¹⁰** (*z* = 6.15), **Cohen's *d* = 4.42** (very large effect size) across **50 independent closed-loop trials** with simultaneous dispersions in initial attitude (`10°–15°`), body angular velocity (`0.15–0.30 °/s`), spacecraft inertia tensor (`±15%`), parasitic dipole/wheel friction (`±25%`), and sensor noise.

---

## Stress & Robustness Results (Pointing RMSE)

| Scenario | UKF + PD | UKF + SMC (`tanh`) | PD Overshoot | SMC Overshoot | SMC Improvement |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **S1 — Nominal Baseline** | `0.3556°` | **`0.0253°`** | `4.46%` | **`0.16%`** | **`−92.9%`** |
| **S2 — Inertia Mismatch (`+25% ΔJ`)** | `0.4268°` | **`0.0292°`** | `5.70%` | **`0.17%`** | **`−93.2%`** |
| **S3 — Severe Torque Storm (`×10`)** | `0.9427°` | **`0.0569°`** | `7.56%` | **`0.12%`** | **`−94.0%`** |
| **S4 — Degraded Sensors (`IMU ×5, ST ×4`)** | `0.3575°` | **`0.0486°`** | `4.55%` | **`0.25%`** | **`−86.4%`** |
| **S5 — Star Tracker Outage (`10s / 60s`)** | `0.3559°` | **`0.0262°`** | `4.08%` | **`0.17%`** | **`−92.6%`** |
| **S6 — Combined Worst Case (`+ΔJ, ×5 Dist, 1 mN·m Cap`)** | `0.7193°` | **`0.0540°`** | `7.83%` | **`0.23%`** | **`−92.5%`** |

> **Chattering suppression:** Replacing classical discontinuous `sign(s)` switching with a noise-matched hyperbolic tangent boundary layer `tanh(s / phi)` ($\phi = 4\times 10^{-4}\text{ rad/s}$) eliminates **`98.3%`** of high-frequency Reaction Wheel torque rate chattering while preserving sub-`0.06°` robustness across all 6 stress regimes.

---

## Mission, Actuator & Disturbance Specifications

- **Orbit:** `550 km` circular Sun-Synchronous Orbit (`i = 97.6°`, `T ≈ 95.5 min`), LVLH Nadir-Pointing (`dt = 0.1 s`, `t_end = 600 s`)
- **Spacecraft:** `6U` LEO CubeSat, asymmetric inertia tensor $J_{\text{nom}}$ with non-zero products of inertia (`[0.085, 0.075, 0.045] kg·m²`)
- **Sensors (Common Random Numbers):**
  - **IMU Gyroscope (`10 Hz`):** $\sigma_{\text{gyro}} = 5\times 10^{-5}\text{ rad/s}$, bias random walk $\sigma_{\text{bias}} = 1\times 10^{-6}\text{ rad/s}^2$
  - **Star Tracker (`1 Hz`):** `10 arcsec` cross-boresight, `30 arcsec` roll/boresight
- **Actuators (`3-Axis Reaction Wheels`):** `±2.0 mN·m` torque limit, `±30 mN·m·s` (`5968 RPM`) momentum storage, `50 ms` BLDC motor lag, Stribeck/Coulomb + viscous bearing friction, full gyroscopic cross-coupling $\boldsymbol{\omega} \times (J\boldsymbol{\omega} + \mathbf{h}_{rw})$
- **LEO Environmental Disturbances:**
  1. **Gravity Gradient Torque:** $\boldsymbol{\tau}_{\text{gg}} = \frac{3\mu}{\|\mathbf{r}\|^3}(\hat{\mathbf{n}}_b \times J\hat{\mathbf{n}}_b)$
  2. **Solar Radiation Pressure (SRP):** Attitude-dependent projected face area + cylindrical Earth eclipse shadow
  3. **Residual Magnetic Torque:** $\boldsymbol{\tau}_{\text{mag}} = \mathbf{m}_{\text{res}} \times (C_{b/i}(\mathbf{q})\mathbf{B}_{\text{ECI}})$ in a `11.5°` tilted rotating geomagnetic dipole field

---

## Project Structure

```text
cubesat-ukf-smc-adcs/
│
├── run_full_simulation.m               ← Master script — executes M0 through M6 in order
│
├── closed_loop_environment.m           ← [M0] 550 km SSO ephemeris, LVLH reference, specs
├── compute_disturbance_torques.m       ← [M0] Attitude-dependent GG + SRP + Magnetic torques
│
├── imu_and_star_tracker_simulation.m   ← [M1] Common Random Number (CRN) sensor generator
├── sensor_model_step.m                 ← [M1] Online closed-loop IMU (10 Hz) & ST (1 Hz) step
│
├── ukf_attitude_step.m                 ← [M2] Vectorized online 6-state Error UKF step
├── unscented_kalman_filter.m           ← [M2] Standalone UKF verification & 3σ consistency
│
├── pd_attitude_controller.m            ← [M3a] Quaternion PD + gyroscopic decoupling
├── smc_attitude_controller.m           ← [M3b] Quaternion SMC + tanh(s/phi) boundary layer
├── controller_design_verification.m    ← [M3] Phase portrait & chattering suppression proof
│
├── reaction_wheel_dynamics.m           ← [M4] 3-axis RW motor lag, saturation & bearing drag
├── run_closed_loop_sim.m               ← [M4] RK4 closed-loop UKF + RW head-to-head engine
│
├── performance_and_stress_tests.m      ← [M5] 6-scenario robustness suite & RMSE heatmap
├── monte_carlo_validation.m            ← [M6] 50-run dispersed MC, Wilcoxon & Cohen's d
│
├── figures/                            ← Auto-generated 300-DPI publication figures
└── .github/workflows/ci.yml            ← Automated closed-loop regression test suite
```

---

## How to Run

**Run the complete M0–M6 pipeline:**
```matlab
run_full_simulation
```

**Or run individual modules:**
```matlab
ENV    = closed_loop_environment();
SENS   = imu_and_star_tracker_simulation(ENV);
SIM    = run_closed_loop_sim(ENV, SENS, 'both');
STRESS = performance_and_stress_tests(ENV);
MC     = monte_carlo_validation(ENV, 50);
```

**Requirements:** MATLAB R2021a or later (or GNU Octave 8+). **Zero paid toolboxes required** (all statistical tests and box/CDF plots are self-contained).

---

## Publication Figures Gallery (`300 DPI`)

### Module 6 — 50-Run Dispersed Monte Carlo Validation
![Module 6 Monte Carlo Validation](figures/m6_monte_carlo_validation.png)

### Module 5 — Closed-Loop Stress & Robustness Analysis (`S1 – S6`)
![Module 5 Stress Robustness](figures/m5_stress_robustness.png)

### Module 4 — Full Closed-Loop ADCS: UKF + Reaction Wheels (`PD` vs `SMC`)
![Module 4 Closed-Loop Comparison](figures/m4_closed_loop_comparison.png)

### Module 3 — Quaternion PD vs Sliding Mode Controller & Chattering Suppression
![Module 3 Controllers Verification](figures/m3_controllers_verification.png)

### Module 2 — Online 6-State Error-State UKF Verification
![Module 2 UKF Estimation](figures/m2_ukf_estimation.png)

### Module 1 — IMU Gyroscope & 1 Hz Star Tracker Simulation
![Module 1 Sensor Simulation](figures/m1_sensors.png)

### Module 0 — 550 km SSO Orbit & LEO Disturbance Environment
![Module 0 Environment](figures/m0_environment.png)

---

## Research Contributions

1. **True Output-Feedback Closed-Loop ADCS Architecture:** Couples a singularity-free 6-state Error-State UKF directly in the loop with nonlinear quaternion controllers and 3-axis Reaction Wheel hardware dynamics (motor lag, momentum saturation, gyroscopic cross-coupling, and bearing drag).
2. **Noise-Matched Chattering-Free Quaternion SMC:** Pairs shortest-path $SO(3)$ sliding surface dynamics with a Slotine–Li boundary layer (`tanh(s / phi)`) matched to the IMU noise floor, cutting torque chattering by `98.3%` without sacrificing disturbance rejection.
3. **Rigorous Multi-Dispersion Statistical Proof:** Common-Random-Number paired evaluation across 6 off-nominal stress scenarios and 50 Monte Carlo runs (`p = 7.79 × 10⁻¹⁰`, Cohen's `d = 4.42`), demonstrating `12.5×` tighter settling-time invariance (`±0.67 s` vs `±8.38 s`) and a `93.4%` reduction in steady-state pointing RMSE.

---

## Citation

If you use this repository in your research, please cite:

```bibtex
@software{Saber2026ClosedLoopADCS,
  author    = {Hatem Adel Saber},
  title     = {Closed-Loop CubeSat ADCS: 6-State Error UKF with Quaternion Sliding Mode vs PD Control and Reaction Wheels},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24756213},
  url       = {https://doi.org/10.5281/zenodo.24756213}
}
```

---

## License

MIT License — see [LICENSE](LICENSE) for details.
