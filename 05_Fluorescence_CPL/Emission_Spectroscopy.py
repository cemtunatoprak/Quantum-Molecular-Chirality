import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

folder = Path(__file__).resolve().parent

with open(folder / "Literature_Emission_Data.csv") as f:
    data = list(csv.DictReader(f))

wavelength = np.linspace(300, 520, 2000)
energy = 1239.841984 / wavelength

fwhm = 0.20
sigma = fwhm / 2.35482

colors = {"P": "#0891B2", "M": "#C026D3"}

for spectrum, column, ylabel in [
    ("Fluorescence", "dipole_strength_reported",
     "Relative fluorescence intensity"),
    ("CPL", "rotatory_strength_length_reported",
     "Relative CPL intensity")
]:
    fig, ax = plt.subplots(figsize=(9, 5))

    for row in data:
        name = row["enantiomer"]
        center = 1239.841984 / float(row["wavelength_nm"])
        strength = float(row[column])

        intensity = strength * np.exp(
            -0.5 * ((energy - center) / sigma)**2
        )

        ax.plot(
            wavelength,
            intensity,
            color=colors[name],
            linestyle="-" if name == "P" else "--",
            linewidth=2,
            label=f"{name}-helicene"
        )

    ax.axhline(0, color="gray", linewidth=0.7)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel(ylabel)
    ax.set_title(f"[6]Helicene — {spectrum}")
    ax.legend()
    ax.grid(alpha=0.2)

    fig.text(
        0.5, 0.01,
        "Reconstructed from Abbate et al. (2014), Table 1",
        ha="center", fontsize=9
    )

    fig.tight_layout(rect=[0, 0.04, 1, 1])
    fig.savefig(
        folder / f"{spectrum}_Comparison.png",
        dpi=300
    )

plt.show()
