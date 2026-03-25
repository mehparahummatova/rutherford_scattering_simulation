
#reads rutherford_output.csv produced by rutherford.cpp
#produces two plots: 
#left - scattering angle vs impact character (b) ; right - differential cross section vs angle in log scale
#run rutherford.cpp first, then: python plot_rutherford.py

import pandas as pd
import matplotlib.pyplot as plt
import sys

#loading data
try:
    df = pd.read_csv("rutherford_output.csv")
except FileNotFoundError:
    print("rutherford_output.csv not found. run rutherford.cpp first")
    sys.exit(1)

#creating the figure
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
fig.suptitle("Rutherford Scattering : Alpha on Au-197 (4.78 MeV)", fontsize=12)

#plot 1 : scattering angle vs b
ax1 = axes[0]
ax1.plot(df["b_fm"], df["theta_degrees"], color="steelblue", linewidth=1.8)
ax1.axhline(y=90, color="red", linestyle="--", alpha=0.6, label="90 deg threshold")
ax1.set_xlabel("Impact parameter b (fm)")
ax1.set_ylabel("Scattering angle (degrees)")
ax1.set_title("Deflection angle vs impact parameter")
ax1.set_ylim(0, 185)
ax1.legend(fontsize=9)
ax1.grid(True, alpha=0.3)

#plot 2: differential cross section vs angle in log scale
#skip angles below 5 degrees bc cross section diverges to infinity near 0
ax2 = axes[1]
mask = df["theta_degrees"] > 5
ax2.semilogy(df["theta_degrees"][mask],
             df["cross_section_m2_per_sr"][mask],
             color="purple", linewidth=1.8)
ax2.set_xlabel("Scattering angle (degrees)")
ax2.set_ylabel("dσ/dΩ (m^2/sr)")
ax2.set_title("Rutherford differential cross-section")
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("rutherford_plot.png", dpi=150, bbox_inches="tight")
print("saved: rutherford_plot.png")
plt.show()

