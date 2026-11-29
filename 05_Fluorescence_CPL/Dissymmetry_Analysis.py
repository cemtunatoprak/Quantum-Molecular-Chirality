import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

folder = Path(__file__).resolve().parent

# Published transition dipoles: Abbate et al. (2014)
mu = 0.10
m = 0.07

# Conditional estimate: magnetic moment interpreted in Bohr magnetons.
# See ../06_Literature_Validation/Validation.md for unit sensitivity.
alpha = 1 / 137.035999
m_scaled = m * alpha / 2

def calculate_glum(angle):
    theta = np.radians(angle)
    return (
        4 * mu * m_scaled * np.cos(theta)
        / (mu**2 + m_scaled**2)
    )

g_P = calculate_glum(130)
g_M = calculate_glum(50)

print(f"P-helicene estimated g_lum: {g_P:.6f}")
print(f"M-helicene estimated g_lum: {g_M:.6f}")
print(f"Cancellation error: {abs(g_P + g_M):.10f}")

np.savetxt(
    folder / "Dissymmetry_Results.csv",
    [g_P, g_M],
    delimiter=",",
    header="Estimated_g_lum_P_then_M",
    comments=""
)

fig, ax = plt.subplots(figsize=(7, 5))

ax.bar(
    ["P-helicene", "M-helicene"],
    [g_P, g_M],
    color=["#0891B2", "#C026D3"],
    width=0.45
)

ax.axhline(0, color="black", linewidth=0.8)
ax.set_ylabel("Estimated luminescence dissymmetry factor")
ax.set_title("[6]Helicene — Dissymmetry Analysis")
ax.grid(axis="y", alpha=0.2)

fig.text(
    0.5, 0.01,
    "Estimated from published transition dipoles",
    ha="center", fontsize=9
)

fig.tight_layout(rect=[0, 0.04, 1, 1])
fig.savefig(
    folder / "Dissymmetry_Comparison.png",
    dpi=300
)

plt.show()
