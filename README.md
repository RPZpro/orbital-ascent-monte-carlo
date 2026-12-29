# 2D Orbital Ascent & Monte Carlo Guidance Simulator (C++ / Python)

A two-stage rocket ascent simulator written from scratch in C++ using **4th-order Runge-Kutta (RK4)** integration, a piecewise **1976 U.S. Standard Atmosphere**, Mach-dependent aerodynamics, and **closed-loop pitch guidance**. Evaluates trajectory robustness across **1,000 paired Monte Carlo runs** comparing Open-Loop (pitch kick) vs. Closed-Loop + Lift guidance, with statistical post-processing and visualization in Python.

![Open-Loop vs Closed-Loop Orbital Scatter](plots/scatter_comparison.png)
![Perigee and Fuel Remaining Distributions](plots/distributions.png)

## Key Results (1,000 Paired Monte Carlo Runs)

Both guidance modes were evaluated against the exact same set of randomized perturbation vectors (`thrust`, `Isp`, `air density`, `drag coefficient`, and initial `pitch kick`).

| Metric | Open-Loop (Pitch Kick) | Closed-Loop + Lift | Improvement |
| :--- | :---: | :---: | :---: |
| **LEO Insertion Success Rate** | `8.6%` (86/1000) | **`59.5%`** (595/1000) | **6.9× higher** |
| **Perigee Mean ± Std Dev (km)** | `-454.8 ± 1,271.3` | **`161.1 ± 40.7`** | **31× tighter dispersion** |
| **Apogee Mean ± Std Dev (km)** | `476.3 ± 334.6` | **`255.3 ± 35.2`** | **9.5× tighter dispersion** |
| **Eccentricity (Mean ± Std Dev)** | `0.090 ± 0.162` | **`0.007 ± 0.005`** | **12.5× more circular** |
| **Fuel Remaining (kg)** | `745.1 ± 248.3` | **`825.8 ± 30.5`** | **+80.7 kg & 8.1× tighter** |

### Sensitivity Analysis (Pearson Correlation with Perigee)
Closed-loop feedback cuts sensitivity to initial pitch-kick error by **3.6×** (`-0.1987` → **`-0.0546`**), leaving **First Stage Thrust** (`+0.3810`) as the dominant driver of orbital perigee.

| Perturbed Parameter | Open-Loop | Closed-Loop + Lift |
| :--- | :---: | :---: |
| Pitch Kick | `-0.1987` | **`-0.0546`** |
| Air Density (`rho`) | `-0.1343` | `-0.1903` |
| First Stage `Isp` | `-0.0613` | `+0.0160` |
| Second Stage `Isp` | `-0.0488` | `-0.0945` |
| Second Stage Thrust | `-0.0213` | `+0.1895` |
| Drag Coefficient (`Cd`) | `-0.0041` | `+0.0289` |
| First Stage Thrust | `+0.4559` | `+0.3810` |

## Physics & Numerical Methods
- **Integrator:** Classical 4th-order Runge–Kutta (`RK4`, `dt = 0.05 s`) with event-driven step clamping (`dt = (m - minMass) / dm`) to hit exact stage depletion without shrinking the global timestep.
- **Atmosphere & Gravity:** 8-layer piecewise 1976 U.S. Standard Atmosphere (`0–84.85 km`) for temperature and speed of sound, exponential density scale height, and inverse-square gravity.
- **Aerodynamics:** Four-regime Mach-dependent drag `Cd(M)` (subsonic Prandtl–Glauert, linear transonic ramp across `M = 0.8–1.2` to avoid the `M = 1.0` singularity, supersonic decay), lift-induced drag (`k_i C_L²`), and active Max-Q throttling (`q_limit = 35 kPa`).
- **Orbital Mechanics:** Post-burnout Keplerian elements (`a`, `e`, perigee, apogee, `ε`) computed from final state vectors; orbit defined as `ε < 0` and perigee `≥ 160 km`.
- **Statistical Diagnostics (`telemetry.py`):** Side-by-side scatter plots with rotated `3σ` covariance ellipses (`np.linalg.eigh`), shared-bin histograms (`np.linspace`), and Pearson correlation tables.

## Key Engineering Decisions
- **Decoupling Physics from Mode Assumptions:** Replaced the old `s.angle != π/2` gate (which assumed a manual `pitchKick` and locked closed-loop straight up) with `s.v > 1.0`. While vertical, `dAngle` now evaluates naturally to a real physical `0` and lets thrust vectoring and lift initiate steering seamlessly.
- **Pitch-Law Shaping (`linear` → `sqrt`):** Replaced `1 - y/y_turn` (which stayed too steep and overshot to `>3,700 km` apogees) with `1 - sqrt(y/y_turn)` to clear dense lower air and build horizontal orbital velocity earlier (`y_turn = 106 km`).
- **Paired Monte Carlo Fairness:** Evaluated both modes behind a single `closedLoopStage1` toggle against the exact same pre-generated perturbation set (`Thrust`, `Isp`, `ρ`, `C_d`, `pitchKick`) to eliminate sampling noise.
- **Histogram Bin Standardization:** Used shared bin edges across both modes so Open-Loop’s wide failure tail wouldn't visually distort Closed-Loop’s tightly clustered orbital wins.
## How to Run

### Prerequisites
- C++17 (or newer) compiler (`g++`)
- Python 3 with `pandas`, `numpy`, and `matplotlib`

### Build & Execute
```bash
# Linux / macOS
g++ -O2 main.cpp -o sim && ./sim
python3 telemetry.py

# Windows (PowerShell / CMD)
g++ -O2 main.cpp -o sim.exe && .\sim.exe
python telemetry.py
