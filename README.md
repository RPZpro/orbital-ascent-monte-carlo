# 2D Orbital Ascent & Monte Carlo Guidance Simulator (C++ / Python)

A two-stage rocket ascent simulator written from scratch in C++ using **4th-order Runge-Kutta (RK4)** integration, a piecewise **1976 U.S. Standard Atmosphere**, Mach-dependent aerodynamics, and **closed-loop pitch guidance**. Evaluates trajectory robustness across **1,000 paired Monte Carlo runs** comparing Open-Loop (pitch kick) vs. Closed-Loop + Lift guidance, with statistical post-processing and visualization in Python.

put my image here

## Key Results (1,000 Paired Monte Carlo Runs)

Both guidance modes were evaluated against the exact same set of randomized perturbation vectors (`thrust`, `Isp`, `air density`, `drag coefficient`, and initial `pitch kick`).

| Metric | Open-Loop (Pitch Kick) | Closed-Loop + Lift | Improvement |
| :--- | :---: | :---: | :---: |
| **LEO Insertion Success Rate** | `9.8%` (98/1000) | **`61.3%`** (613/1000) | **6.25× higher** |
| **Perigee Mean ± Std Dev (km)** | `-352.5 ± 1,130.6` | **`162.5 ± 39.7`** | **28× tighter dispersion** |
| **Apogee Mean ± Std Dev (km)** | `487.8 ± 332.2` | **`255.0 ± 33.8`** | **9.8× tighter dispersion** |
| **Eccentricity (Mean ± Std Dev)** | `0.078 ± 0.149` | **`0.007 ± 0.005`** | **~11× more circular** |
| **Fuel Remaining (kg)** | `765.9 ± 246.6` | **`825.0 ± 30.0`** | **+59 kg & 8.2× tighter** |

### Sensitivity Analysis (Pearson Correlation with Perigee)
The closed-loop feedback controller virtually eliminates sensitivity to initial pitch-kick error (`-0.1567` → **`-0.0062`**), leaving **First Stage Thrust** (`+0.3999`) as the dominant driver of orbital perigee.

put table here

## Physics & Numerical Methods
- **Integrator:** Classical 4th-order Runge-Kutta (`RK4`) with **event-driven step clamping** on propellant depletion to prevent overshoot across stage-burnout discontinuities.
- **Atmosphere & Gravity:** Piecewise **1976 U.S. Standard Atmosphere** temperature/speed-of-sound model up to 84.85 km, exponential density scale height, and inverse-square gravity.
- **Aerodynamics:** Subsonic (Prandtl-Glauert), transonic, and supersonic `Cd(M)` drag regimes plus induced drag from lift (`C_L = C_La * alpha`) and Max-Q throttling (`q_limit = 35 kPa`).
- **Orbital Mechanics:** Post-burnout Keplerian orbital elements (`a`, `e`, perigee, apogee, specific mechanical energy `ε`) computed from final state vectors; orbit defined as `ε < 0` and perigee `≥ 160 km`.
- **Visualization (`telemetry.py`):** Generates side-by-side scatter plots with **3σ covariance ellipses** (via eigenvalue decomposition of the covariance matrix), shared-bin histograms, and Pearson correlation tables.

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
