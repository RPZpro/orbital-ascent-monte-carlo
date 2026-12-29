import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

inputs = [
    "Pitch Kick",
    "First Stage Thrust",
    "Second Stage Thrust",
    "First Stage Isp",
    "Second Stage Isp",
    "Air Density",
    "Drag Coefficient"
]

# Load both datasets
df_open = pd.read_csv("mc_openloop.csv")
df_closed = pd.read_csv("mc_closeloop.csv")

# -----  Pearson Correlation table comparison -----
corr_open = df_open.corr()["y_perigee"][inputs]
corr_closed = df_closed.corr()["y_perigee"][inputs]
corr_table = pd.DataFrame({
    "Open-Loop": corr_open,
    "Closed-Loop + Lift": corr_closed
}).sort_values(by="Open-Loop")

print("\nPearson Correlation (with Perigee):")
print(corr_table.to_string(float_format=lambda v: f"{v:+.4f}"))

# --- Figure 1: Side-by-side Scatter Plots ---
fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

def plot_scatter(ax, df, title):
    df_main = df[df["y_apogee"] >= 160]
    failed = df[df["y_apogee"] < 160]
    success = df_main[df_main["y_perigee"] >= 160]
    suborbital = df_main[df_main["y_perigee"] < 160]
    total = len(df)

    ax.scatter(success["y_perigee"], success["y_apogee"], s=15, alpha=0.7, color="green",
               label=f"Orbit ({len(success) / total * 100:.1f}%)")
    ax.scatter(suborbital["y_perigee"], suborbital["y_apogee"], s=15, alpha=0.7, color="blue",
               label=f"Suborbital ({len(suborbital) / total * 100:.1f}%)")
    ax.scatter(failed["y_perigee"], failed["y_apogee"], s=15, alpha=0.7, color="red",
               label=f"Failed to Reach LEO ({len(failed) / total * 100:.1f}%)")

    if len(df_main) > 2:
        x, y = df_main["y_perigee"], df_main["y_apogee"]
        cov = np.cov(x, y)
        eValues, eVectors = np.linalg.eigh(cov)
        order = eValues.argsort()[::-1]
        eValues, eVectors = eValues[order], eVectors[:, order]

        width, height = 6 * np.sqrt(eValues)
        angle = np.degrees(np.arctan2(eVectors[1, 0], eVectors[0, 0]))
        ellipse = Ellipse(
            xy=(x.mean(), y.mean()), width=width, height=height, angle=angle,
            edgecolor="orange", facecolor="none", linewidth=2, label="3σ Ellipse"
        )
        ax.add_patch(ellipse)

    ax.axhline(0, color="black", linewidth=0.8)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.axhline(160, color="red", linewidth=0.5, alpha=0.8, ls="--")
    ax.axvline(160, color="red", linewidth=0.5, alpha=0.8, ls="--")
    ax.grid(True, alpha=0.3)
    ax.set_xlabel("Perigee (km)")
    ax.set_ylabel("Apogee (km)")
    ax.set_title(title)
    ax.legend()

plot_scatter(ax1, df_open, "Open-Loop Pitch Kick (α = 0)")
plot_scatter(ax2, df_closed, "Closed-Loop + Lift")
fig1.tight_layout()

# --- Figure 2: Side-by-side Histograms (Fixed shared bins) ---
fig2, (hx1, hx2) = plt.subplots(1, 2, figsize=(12, 4.5))

# Shared bins for Perigee, focused near the orbital boundary (-500 km to 400 km)
p_bins = np.linspace(-500, 400, 30)
hx1.hist(df_open["y_perigee"].clip(-500, 400), bins=p_bins, alpha=0.6, color="red", label="Open-Loop")
hx1.hist(df_closed["y_perigee"].clip(-500, 400), bins=p_bins, alpha=0.6, color="green", label="Closed-Loop + Lift")
hx1.axvline(160, color="black", ls="--", linewidth=1.2, label="160 km LEO Target")
hx1.set_xlabel("Perigee (km) [clipped at -500 / 400]")
hx1.set_ylabel("Count")
hx1.set_title("Perigee Distribution")
hx1.grid(True, alpha=0.3)
hx1.legend()

# Shared bins for Fuel Remaining across both datasets
f_min = min(df_open["fuelRemaining"].min(), df_closed["fuelRemaining"].min())
f_max = max(df_open["fuelRemaining"].max(), df_closed["fuelRemaining"].max())
f_bins = np.linspace(f_min, f_max, 25)
hx2.hist(df_open["fuelRemaining"], bins=f_bins, alpha=0.6, color="red", label="Open-Loop")
hx2.hist(df_closed["fuelRemaining"], bins=f_bins, alpha=0.6, color="green", label="Closed-Loop + Lift")
hx2.set_xlabel("Fuel Remaining (kg)")
hx2.set_ylabel("Count")
hx2.set_title("Fuel Remaining Distribution")
hx2.grid(True, alpha=0.3)
hx2.legend()

fig2.tight_layout()
plt.show()