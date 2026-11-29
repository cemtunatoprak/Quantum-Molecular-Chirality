# ChiralSpectra

**Quantum Mechanical Modelling of Molecular Chirality: A Computational Investigation of Electronic Circular Dichroism and Circularly Polarized Luminescence**

This TKS Build examines how the handedness of [6]helicene (C₂₆H₁₆) affects its electronic structure and optical response. The study combines ground-state DFT, TD-DFT, molecular orbital analysis and electronic spectral modelling.

## Results

| Quantity | Helicene A | Helicene B |
| --- | ---: | ---: |
| Optimized electronic energy (Eh) | −1000.219741465215 | −1000.219741490554 |
| HOMO energy (eV) | −5.2427 | −5.2426 |
| LUMO energy (eV) | −2.3188 | −2.3188 |
| HOMO–LUMO gap (eV) | 2.9239 | 2.9238 |
| Singlet transitions | 20 | 20 |

All 20 paired ECD transitions have opposite rotatory-strength signs. The largest excitation-energy difference is 0.000028 eV, and the largest oscillator-strength difference is 0.00004342. The ordinary absorption spectra overlap. The emission model gives coincident fluorescence bands and opposite CPL bands at 372 nm [1].

| Absorption | Electronic circular dichroism |
| --- | --- |
| ![Absorption](04_Absorption_ECD/Phase4_Results/Absorption_Comparison.png) | ![ECD](04_Absorption_ECD/Phase4_Results/ECD_Comparison.png) |
| **Fluorescence [1]** | **Circularly polarized luminescence [1]** |
| ![Fluorescence](05_Fluorescence_CPL/Fluorescence_Comparison.png) | ![CPL](05_Fluorescence_CPL/CPL_Comparison.png) |

## Run the application

Download **Code → Download ZIP**, extract the archive and open a terminal in the extracted repository. Python 3.10 or later with Tkinter is required.

```sh
python -m pip install -r requirements.txt
python 07_ChiralSpectra/ChiralSpectra.py --check
python 07_ChiralSpectra/ChiralSpectra.py
```

ChiralSpectra provides five spectral modes, adjustable Gaussian broadening, enantiomer selection, transition sticks, rotatable optimized structures, orbital images and PNG/PDF/CSV exports. It runs as a local desktop application using the archived data.

## Repository

| Directory | Contents |
| --- | --- |
| [01_Molecular_Structures](01_Molecular_Structures) | Initial XYZ structures, Avogadro model and PyMOL session |
| [02_Ground_State_DFT](02_Ground_State_DFT) | ORCA inputs, outputs, optimized geometries and trajectories |
| [03_Frontier_Orbitals](03_Frontier_Orbitals) | Orbital cubes and images |
| [04_Absorption_ECD](04_Absorption_ECD) | TD-DFT calculations, spectra and transition tables |
| [05_Fluorescence_CPL](05_Fluorescence_CPL) | Emission spectra and dissymmetry analysis |
| [06_Literature_Validation](06_Literature_Validation) | References, experimental comparison and unit conventions |
| [07_ChiralSpectra](07_ChiralSpectra) | Interactive application |
| [08_Research_Report](08_Research_Report) | Research report and original supporting document |

Read the [research report](08_Research_Report/Research_Report.md) and [quantitative comparison](06_Literature_Validation/Validation.md).

## Reproduction

```sh
python 04_Absorption_ECD/Phase4_Spectroscopy.py
python 05_Fluorescence_CPL/Emission_Spectroscopy.py
python 05_Fluorescence_CPL/Dissymmetry_Analysis.py
python tests/verify_repository.py
```

The spectral scripts use paths relative to their own directories. To repeat the ORCA calculations, install ORCA 6.1.1 and copy each input and its referenced XYZ into a separate working directory. Initial coordinates are in directory 01; optimized coordinates are in directory 02. Run ORCA on the corresponding input file.

## Methods

Avogadro 2.1 and PyMOL were used for structure construction, reflection and visualisation. Ground-state calculations use r2SCAN-3c; vertical transitions use full CAM-B3LYP/def2-TZVP TD-DFT with RIJCOSX and def2/J. Electronic spectra use Gaussian broadening with a default FWHM of 0.20 eV.

Emission parameters: Abbate et al. [1], Table 1, molecule 2; the M counterpart follows parity symmetry. The dissymmetry estimate is conditional on the magnetic-moment convention described in [Validation.md](06_Literature_Validation/Validation.md). The A/B absolute configuration, ground-state vibrational stability and independent relaxed S₁ geometry remain unverified. The electronic model omits vibronic structure [2,3].

## References

[1–3] [Bibliography](06_Literature_Validation/References.md).
