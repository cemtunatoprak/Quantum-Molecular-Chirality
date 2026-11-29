# Quantum Mechanical Modelling of Molecular Chirality

**ChiralSpectra — an interactive [6]helicene spectroscopy explorer**

A TKS Build investigating how molecular handedness influences electronic structure and optical response. The model system is the pair of mirror-related [6]helicene (C26H16) enantiomers.

## Research findings

- Independently optimized ground-state structures have nearly identical electronic energies and a HOMO–LUMO gap of approximately 2.924 eV.
- Full TD-DFT calculations yield 20 singlet electronic transitions per enantiomer. All 20 paired ECD rotatory strengths reverse sign; the largest paired excitation-energy difference is 0.000028 eV.
- Literature-based electronic fluorescence and CPL reconstructions illustrate coincident ordinary emission and opposite circular polarization.
- The emission dissymmetry estimate is provisional and depends on rounded transition dipoles and the assumed magnetic-moment unit convention.

## Run ChiralSpectra

Install Python 3.10 or newer with Tkinter support. From the repository root:

```sh
python -m pip install -r requirements.txt
python 08_ChiralSpectra/ChiralSpectra.py --check
python 08_ChiralSpectra/ChiralSpectra.py
```

The application supports five spectral modes, adjustable Gaussian broadening, enantiomer selection, transition sticks, 3D molecular views, frontier-orbital images and data export. The application reads the archived ORCA output and emission CSV.

## Repository organization

| Directory | Contents |
| --- | --- |
| `01_Molecular_Structures` | Avogadro/PyMOL models and initial coordinates |
| `02_Ground_State_DFT` | ORCA single-point and geometry optimization inputs, outputs and trajectories |
| `03_Frontier_Orbitals` | Orbital cubes and visualizations |
| `04_Absorption_ECD` | Full TD-DFT outputs, Python script, spectra and transition datasets |
| `05_Excited_State_Analysis` | Excited-state optimization attempt and limitations |
| `06_Fluorescence_CPL` | Emission data, Python reconstructions and dissymmetry analysis |
| `07_Literature_Validation` | References and comparison |
| `08_ChiralSpectra` | Interactive Python application |
| `09_Research_Report` | Research documentation |

## Reproduce the spectral analysis

From the repository root:

```sh
python 04_Absorption_ECD/Phase4_Spectroscopy.py
python 06_Fluorescence_CPL/Emission_Spectroscopy.py
python 06_Fluorescence_CPL/Dissymmetry_Analysis.py
```

The original absorption/ECD script may contain a machine-specific path. If so, set its input directory to the directory containing the script (`Path(__file__).resolve().parent`) before running it.

## Computational methodology and provenance

Avogadro 2.1 and PyMOL were used for molecular construction, reflection, and visualization. ORCA 6.1.1 was used for independent ground-state r2SCAN-3c calculations and full CAM-B3LYP/def2-TZVP TD-DFT calculations. Python reconstructs spectra using Gaussian broadening (default FWHM 0.20 eV).

For rerunning ORCA jobs, install ORCA separately and place each referenced XYZ file alongside its input in a separate working directory. Initial A/B coordinates are in `01_Molecular_Structures`; optimized coordinates are in `02_Ground_State_DFT`. Binary checkpoints and temporary files are kept locally.

The excited-state optimization attempt is unconverged in the verified snapshots. Emission modelling uses Abbate et al. (2014), Table 1, for P-[6]helicene, with M-[6]helicene values derived by parity symmetry. Absolute P/M assignment of the independently computed A/B structures has not been verified. Electronic broadening does not model full vibronic structure; frequency analysis was not performed to confirm ground-state minima.

## References

See [references](07_Literature_Validation/References.md).
