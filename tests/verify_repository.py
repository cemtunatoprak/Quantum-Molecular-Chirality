"""Check archived numerical data and the application's data loader."""
from pathlib import Path
import csv
import importlib.util
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("chiralspectra", ROOT / "07_ChiralSpectra/ChiralSpectra.py")
app = importlib.util.module_from_spec(spec)
spec.loader.exec_module(app)
transitions, emission, g = app.load_data(ROOT)
a, b = transitions
assert a.shape == b.shape == (20, 5)
for label, data in zip("AB", transitions):
    table = ROOT / f"04_Absorption_ECD/Phase4_Results/Helicene_{label}_Transitions.csv"
    with table.open(newline="") as f:
        reader = csv.reader(f)
        next(reader)
        stored = np.array([[float(v) for v in row] for row in reader])
    np.testing.assert_array_equal(data, stored)
assert np.all(a[:, 4] * b[:, 4] < 0)
assert np.max(np.abs(a[:, 1] - b[:, 1])) < 3e-5
assert np.max(np.abs(a[:, 3] - b[:, 3])) < 5e-5
assert np.max(np.abs(a[:, 4] + b[:, 4])) < 0.031
for name in ("A", "B"):
    for job in ("SP", "OPT"):
        raw = (ROOT / f"02_Ground_State_DFT/Helicene_{name}_{job}.out").read_text(errors="replace")
        assert "ORCA TERMINATED NORMALLY" in raw
        if job == "OPT":
            assert "THE OPTIMIZATION HAS CONVERGED" in raw
    symbols, coords = app.xyz(ROOT / f"02_Ground_State_DFT/Helicene_{name}_OPT.xyz")
    assert np.sum(symbols == "C") == 26 and np.sum(symbols == "H") == 16
    assert np.isfinite(coords).all()
    for orbital in ("HOMO", "LUMO"):
        image = app.imread(ROOT / f"03_Frontier_Orbitals/Helicene_{name}_{orbital}.png")
        assert image.ndim == 3 and image.size > 0
assert all(float(row["wavelength_nm"]) == 372 for row in emission)
np.testing.assert_allclose(g, -g[::-1], atol=1e-12)
stored_g = np.loadtxt(ROOT / "05_Fluorescence_CPL/Dissymmetry_Results.csv", skiprows=1)
np.testing.assert_allclose(g, stored_g, atol=1e-12)
for mode in ("Absorption", "ECD", "Fluorescence", "CPL"):
    original = mode in ("Absorption", "ECD")
    wavelengths = np.linspace(190, 390, 1500) if original else np.linspace(300, 520, 1500)
    curves = []
    for i in range(2):
        if original:
            centers, weights = transitions[i][:, 1], transitions[i][:, 3 if mode == "Absorption" else 4]
        else:
            row = emission[i]
            centers = [app.HC / float(row["wavelength_nm"])]
            weights = [float(row["dipole_strength_reported" if mode == "Fluorescence" else "rotatory_strength_length_reported"])]
        for width in (0.05, 0.20, 0.50):
            curve = app.gaussian(wavelengths, centers, weights, width)
            assert np.isfinite(curve).all()
            if width == 0.20:
                curves.append(curve)
    if mode in ("Fluorescence", "CPL"):
        np.testing.assert_allclose(curves[0], curves[1] if mode == "Fluorescence" else -curves[1], atol=1e-12)
print("Repository numerical checks passed.")
