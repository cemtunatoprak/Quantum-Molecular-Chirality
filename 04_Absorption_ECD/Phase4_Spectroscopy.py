
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
OUTPUT = BASE / "Phase4_Results"
OUTPUT.mkdir(exist_ok=True)


# 1. Extract electronic transition tables

def read_table(text, title):
    lines = text.split(title, 1)[1].splitlines()
    rows = {}

    for line in lines:
        parts = line.split()

        if len(parts) >= 7 and parts[:2] == ["0-1A", "->"]:
            state = int(parts[2].split("-")[0])
            energy = float(parts[3])
            wavelength = float(parts[5])
            strength = float(parts[6])

            rows[state] = (energy, wavelength, strength)

        elif rows:
            break

    if set(rows) != set(range(1, 21)):
        raise ValueError("Expected 20 electronic transitions.")

    return rows


def extract_results(filename, molecule):

    text = (BASE / filename).read_text(errors="replace")

    if "ORCA TERMINATED NORMALLY" not in text:
        raise ValueError(f"{filename} is incomplete.")

    absorption = read_table(
        text,
        "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
    )

    ecd = read_table(
        text,
        "CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"
    )

    results = []

    for state in range(1, 21):

        energy, wavelength, oscillator = absorption[state]

        if absorption[state][:2] != ecd[state][:2]:
            raise ValueError("Transition energies do not match.")

        rotatory = ecd[state][2]

        results.append([
            energy, wavelength, oscillator, rotatory
        ])

    data = np.array(results)

    with open(
        OUTPUT / f"Helicene_{molecule}_Transitions.csv",
        "w", newline=""
    ) as file:

        writer = csv.writer(file)

        writer.writerow([
            "State",
            "Energy_eV",
            "Wavelength_nm",
            "Oscillator_Strength",
            "Rotatory_Strength_1e-40_cgs"
        ])

        for state, row in enumerate(data, 1):
            writer.writerow([state, *row])

    return data


A = extract_results("Helicene_A_TDDFT.out", "A")
B = extract_results("Helicene_B_TDDFT.out", "B")


# 2. Gaussian spectral broadening

wavelengths = np.linspace(190, 390, 2000)
energies = 1239.841984 / wavelengths

FWHM = 0.20
sigma = FWHM / (2 * np.sqrt(2 * np.log(2)))


def broaden(data, column):

    spectrum = np.zeros_like(energies)

    for transition in data:

        energy = transition[0]
        intensity = transition[column]

        spectrum += intensity * np.exp(
            -0.5 * ((energies - energy) / sigma) ** 2
        )

    return spectrum


# 3. Generate absorption spectra

fig, ax = plt.subplots(figsize=(10, 6))

ax.plot(
    wavelengths, broaden(A, 2),
    color="#0891B2", linewidth=2.5,
    label="Helicene A"
)

ax.plot(
    wavelengths, broaden(B, 2),
    color="#C026D3", linewidth=2,
    linestyle="--", label="Helicene B"
)

ax.set_title("Simulated UV-Visible Absorption")
ax.set_xlabel("Wavelength (nm)")
ax.set_ylabel("Relative absorption intensity")
ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUTPUT / "Absorption_Comparison.png", dpi=300)


# 4. Generate ECD spectra

fig, ax = plt.subplots(figsize=(10, 6))

ax.plot(
    wavelengths, broaden(A, 3),
    color="#0891B2", linewidth=2.5,
    label="Helicene A"
)

ax.plot(
    wavelengths, broaden(B, 3),
    color="#C026D3", linewidth=2.5,
    linestyle="--", label="Helicene B"
)

ax.axhline(0, color="black", linewidth=0.8)

ax.set_title("Simulated Electronic Circular Dichroism")
ax.set_xlabel("Wavelength (nm)")
ax.set_ylabel("Relative ECD intensity")
ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUTPUT / "ECD_Comparison.png", dpi=300)


# 5. Quantitative comparison

print("\nPHASE 4 - COMPARATIVE ANALYSIS")
print("-" * 45)

print("Helicene A transitions:", len(A))
print("Helicene B transitions:", len(B))

print(
    "Maximum excitation energy difference:",
    f"{np.max(np.abs(A[:, 0] - B[:, 0])):.8f} eV"
)

print(
    "Maximum oscillator strength difference:",
    f"{np.max(np.abs(A[:, 2] - B[:, 2])):.8f}"
)

print(
    "Maximum rotatory strength cancellation error:",
    f"{np.max(np.abs(A[:, 3] + B[:, 3])):.8f}"
)

print(
    "Transitions with opposite ECD signs:",
    np.sum(A[:, 3] * B[:, 3] < 0),
    "/ 20"
)

print("\nSpectra and CSV files saved successfully.")
print("Output folder:", OUTPUT)

plt.show()
