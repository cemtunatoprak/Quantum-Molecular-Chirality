# Quantum Mechanical Modelling of Molecular Chirality

**ChiralSpectra — an interactive [6]helicene spectroscopy explorer**

A TKS Build investigating how molecular handedness influences electronic structure and optical response. The model system is the pair of mirror-related [6]helicene (C₂₆H₁₆) enantiomers.

## Research findings

- Independent ground-state optimizations yield nearly identical energies and HOMO–LUMO gaps (approximately 2.924 eV).
- Full TD-DFT yields 20 singlet transitions per enantiomer. All 20 paired ECD rotatory strengths reverse sign; the maximum paired excitation-energy difference is 0.000028 eV.
- Reconstructed fluorescence spectra coincide, whereas CPL spectra reverse sign (Abbate et al., 2014; parity-derived counterpart).
- Estimated emission dissymmetry factors are approximately ±0.00657, conditional on rounded transition dipoles and the assumed magnetic-moment convention.

| Absorption | Electronic circular dichroism |
| --- | --- |
| ![Absorption](04_Absorption_ECD/Phase4_Results/Absorption_Comparison.png) | ![ECD](04_Absorption_ECD/Phase4_Results/ECD_Comparison.png) |
| **Fluorescence** | **Circularly polarized luminescence** |
| ![Fluorescence](05_Fluorescence_CPL/Fluorescence_Comparison.png) | ![CPL](05_Fluorescence_CPL/CPL_Comparison.png) |

## Run ChiralSpectra

Download the repository via **Code → Download ZIP**, extract it, and open a terminal in the extracted repository root. Install Python 3.10 or newer with Tkinter support.

```sh
python -m pip install -r requirements.txt
python 07_ChiralSpectra/ChiralSpectra.py --check
python 07_ChiralSpectra/ChiralSpectra.py
```

The application supports five spectral modes, adjustable Gaussian broadening, enantiomer selection, transition sticks, 3D molecular views, frontier-orbital images and data export. It reads the archived ORCA output files and emission CSV. The desktop GUI runs locally; GitHub hosts the source and data.

## Repository organization

| Directory | Contents |
| --- | --- |
| [01_Molecular_Structures](01_Molecular_Structures) | Avogadro/PyMOL models and initial coordinates |
| [02_Ground_State_DFT](02_Ground_State_DFT) | ORCA single-point and geometry optimization inputs, outputs and trajectories |
| [03_Frontier_Orbitals](03_Frontier_Orbitals) | Orbital cubes and visualizations |
| [04_Absorption_ECD](04_Absorption_ECD) | Full TD-DFT outputs, Python script, spectra and transition datasets |
| [05_Fluorescence_CPL](05_Fluorescence_CPL) | Emission data, Python reconstructions and dissymmetry analysis |
| [06_Literature_Validation](06_Literature_Validation) | Scientific references and data provenance |
| [07_ChiralSpectra](07_ChiralSpectra) | Interactive Python application |
| [09_Research_Report](09_Research_Report) | Research documentation |

## Reproduce the spectral analysis

From the repository root:

```sh
python 04_Absorption_ECD/Phase4_Spectroscopy.py
python 05_Fluorescence_CPL/Emission_Spectroscopy.py
python 05_Fluorescence_CPL/Dissymmetry_Analysis.py
```

The scripts read their inputs relative to their own locations and save results in the respective directories.

## Computational methodology

Avogadro 2.1 and PyMOL were used for molecular construction, reflection and visualization. ORCA 6.1.1 was used for independent ground-state r2SCAN-3c calculations and full CAM-B3LYP/def2-TZVP TD-DFT calculations. Python reconstructs electronic spectra using Gaussian broadening (default FWHM 0.20 eV).

For rerunning ORCA jobs, install ORCA separately and place each referenced XYZ file alongside its input in a separate working directory. Initial A/B coordinates are in `01_Molecular_Structures`; optimized coordinates are in `02_Ground_State_DFT`. Binary checkpoints and temporary files are kept locally.

## Data provenance and limitations

Emission modelling uses Abbate et al. (2014), Table 1, for P-[6]helicene, with M-[6]helicene values derived by parity symmetry. A converged independent excited-state optimization is not included. The absolute P/M assignment of the computed A/B structures has not been verified. Electronic broadening omits vibronic structure; frequency analysis was not performed to confirm ground-state minima. Dissymmetry magnitudes remain provisional.

## References

See [References.md](06_Literature_Validation/References.md) for the three scientific references and access links.
