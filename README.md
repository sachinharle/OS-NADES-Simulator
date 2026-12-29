# EutecticSolvent · OS-NADES Simulator

[![Open the online demo](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://os-nades.streamlit.app) [![PyPI](https://img.shields.io/pypi/v/osnades)](https://pypi.org/project/osnades/) [![tests](https://github.com/sachinharle/OS-NADES-Simulator/actions/workflows/tests.yml/badge.svg)](https://github.com/sachinharle/OS-NADES-Simulator/actions/workflows/tests.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25402594.svg)](https://doi.org/10.5281/zenodo.25402594) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/LICENSE) [![Website: sachinharle.github.io](https://img.shields.io/badge/website-sachinharle.github.io-0b7a72)](https://sachinharle.github.io)

Predicts how well a solid dissolves in conventional solvents and in **(natural) deep eutectic solvents**, designs solvent
mixtures, and computes their melting diagrams, starting from molecular structure. It combines ORCA quantum chemistry with
openCOSMO-RS, in a web app and a command line tool.

## Choose your installation

| | **A. Online** | **B. Local** | **C. Full** |
|---|---|---|---|
| Best for | first-time users | regular use with the bundled compounds | computing your own molecules |
| Install | nothing | Python | Python, ORCA, xTB |
| | **[Launch the simulator](https://os-nades.streamlit.app)** | [Quick start](#quick-start) | [ORCA setup](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/ORCA_SETUP.md) |

| Capability | Online | Local | Full |
|---|:---:|:---:|:---:|
| Precomputed compound library | ✓ | ✓ | ✓ |
| Solubility prediction | ✓ | ✓ | ✓ |
| Binary and ternary phase diagrams | ✓ | ✓ | ✓ |
| NADES optimisation | ✓ | ✓ | ✓ |
| Your own compound library, kept between sessions | – | ✓ | ✓ |
| Import existing `.orcacosmo` files | – | ✓ | ✓ |
| Command line | – | ✓ | ✓ |
| Compute new molecules (σ-surfaces) | – | – | ✓ |

**Most features do not need ORCA.** You can start with A or B and add ORCA later.

<p align="center">
  <img src="https://raw.githubusercontent.com/sachinharle/OS-NADES-Simulator/main/docs/figures/eutectic_thymol_menthol.png" width="49%"
       alt="Predicted solid–liquid phase diagram of thymol + menthol with its eutectic at x = 0.39 and −1 °C">
  <img src="https://raw.githubusercontent.com/sachinharle/OS-NADES-Simulator/main/benchmarks/figures/parity.png" width="49%"
       alt="Predicted against measured solubility for 6119 ThermoML points, openCOSMO-RS next to the ideal solution">
</p>
<p align="center"><sub>Left: predicted phase diagram of the hydrophobic eutectic solvent thymol + menthol.
Right: predicted against measured solubility for 6119 points from NIST ThermoML (dashed lines: a factor of 10);
see <a href="#validation-and-limitations">Validation</a>.</sub></p>

## How it works

```
 Option C only (ORCA)                               Options A, B and C
┌───────────────────────────────────────────┐      ┌──────────────────────────────────────────────┐
│ SMILES or XYZ                             │      │ Compound library (precomputed σ-surfaces)    │
│   ↓ RDKit      3D structure               │      │   ↓ openCOSMO-RS   activity coefficients     │
│   ↓ xTB        optimised geometry         │ ───► │   ↓ + fusion data  solid–liquid equilibrium  │
│   ↓ ORCA       COSMO σ-surface            │      │ Solubility · phase diagrams · NADES design   │
└───────────────────────────────────────────┘      └──────────────────────────────────────────────┘
```

With the bundled compounds you start directly on the right. OPI passes the calculations to ORCA, which starts xTB, and
Open MPI if several cores are used. Streamlit provides the web app. The method is described in [THEORY.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/THEORY.md).

## Quick start

This is Option B, for Linux and macOS with Python 3.11 or newer (`python3 --version`). For Micromamba, installation from
GitHub, Windows or a missing Python, see [INSTALLATION.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/INSTALLATION.md).

**1. Install**

```bash
python3 -m venv ~/osnades-env
```
```bash
source ~/osnades-env/bin/activate
```
```bash
python -m pip install osnades
```

**2. Check**

```bash
osnades solubility ibuprofen -s Water -T 298.15
```

The row for Water should show `x` = 1.2103e-05 and `g_per_kg` = 0.13858.

**3. Predict a solubility in a NADES**

```bash
osnades solubility paracetamol -s "Reline (ChCl:Urea 1:2)" -s Ethanol -T 298.15
```

**4. Open the app**

```bash
osnades app
```

It opens at <http://localhost:8501>. Choose **NADES workflow** in the sidebar and follow the
[tutorial](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/USER_GUIDE.md#tutorial-design-a-nades). In a new terminal, repeat the `source` line first.

**5. Compute your own molecules (optional).** Install ORCA as described in [ORCA_SETUP.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/ORCA_SETUP.md), then:

```bash
osnades setup --orca-home ~/orca_6_1_1 --ncores 1
```
```bash
osnades status --test
```

The [verification table](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/INSTALLATION.md#verify-the-installation) shows what each check proves.

## What you need

| Software | Purpose | Needed for |
|---|---|---|
| Python ≥ 3.11 (3.12 recommended) | runs the application | Local, Full |
| ORCA 6.1.x (6.1.1 recommended) | quantum chemistry, COSMO surfaces | Full |
| xTB ≥ 6.7.1 | geometry optimisation; included in some ORCA packages for Linux | Full |
| Open MPI, the version named by your ORCA build | ORCA on several cores | Full, optional |
| Docker | Linux ORCA on a Mac | Full, optional |

`pip` installs everything else, including openCOSMO-RS, OPI, RDKit and Streamlit
([full list](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/INSTALLATION.md#software-requirements)).

## Features

* **NADES workflow**: from a solute and candidate components to the best composition, step by step, with a check that the
  solvent stays liquid over your temperature range.
* **Solubility** in many solvents at once, at one temperature or over a range, with optional added water.
* **Phase diagrams** of two or three components, with the eutectic point and the liquid region.
* **26 preset NADES**, and a builder for your own mixtures.
* **Compound library** with σ-surfaces, σ-profiles, a 3D viewer and measured fusion data. New compounds from SMILES, XYZ
  or `.orcacosmo` files.
* **Fusion data lookup** from Cheméo and the NIST WebBook, with the reference stored.
* **Export** as CSV and PNG.

All features are described in the [user guide](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/USER_GUIDE.md#all-features).

## Example calculations

```bash
osnades solubility paracetamol -s Ethanol -s Acetone --water 10 --csv out.csv                  # screening, 10 wt% water added
osnades curves paracetamol --tmin 0 --tmax 80 -o paracetamol                                   # solubility against temperature
osnades eutectic thymol menthol -T 298.15 -o thymol_menthol                                    # binary phase diagram
osnades design paracetamol -c thymol -c menthol -c "decanoic acid" --phase-diagram -o design   # best mixture
```

![Paracetamol solubility vs temperature](https://raw.githubusercontent.com/sachinharle/OS-NADES-Simulator/main/results/paracetamol_solubility_vs_T.png)

> **Units:** on the command line ΔH_fus is in **J/mol**, in the app in **kJ/mol**. Multiply published kJ/mol values by 1000
> for the command line. T_m is in K. See [units and fusion data](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/USER_GUIDE.md#units-and-fusion-data), which also covers
> polymorphs, decomposition and missing ΔCp.

## Validation and limitations

Compared with 6119 measured solubilities (NIST ThermoML, 126 papers, 32 solutes) and 97 measured phase diagrams:

| Prediction | Typical error |
|---|---|
| Solubility in conventional solvents | a factor of 2.5, usually too high; 94% within a factor of 10 |
| Ranking of pure solvents for one solute | moderate (median Spearman ρ 0.40) |
| Phase diagrams of two solid-formers, including type V | 1–5 K for most |
| Drugs, acids and fatty acids crystallising from alcohols | 5–40 K too low |
| Choline chloride mixtures | **not reliable**, 80–250 K too low |
| Solubility **in** NADES | **not benchmarked**: no measured data for these compounds in ThermoML |

Use the results to choose what to test, not in place of a measurement. Details: [accuracy](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/THEORY.md#accuracy) and
[model limits](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/THEORY.md#model-notes-and-limits), with the full reports on
[solubility](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/benchmarks/REPORT.md), [phase diagrams](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/benchmarks/EUTECTICS.md) and
[tuned parameters](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/benchmarks/REFIT.md).

## Documentation

| Document | Contents |
|---|---|
| [INSTALLATION.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/INSTALLATION.md) | all installation methods, verification, settings, file locations, upgrade and backup |
| [ORCA_SETUP.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/ORCA_SETUP.md) | ORCA, xTB, Open MPI and Docker |
| [USER_GUIDE.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/USER_GUIDE.md) | tutorial, units and fusion data, command line, all features |
| [TROUBLESHOOTING.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/TROUBLESHOOTING.md) | error messages and solutions |
| [THEORY.md](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs/THEORY.md) | equations, assumptions, accuracy |

## Source layout

```
osnades/        application: app (Streamlit), cli, thermo, eutectic, designer, library, orca, diagnose, docker/
docs/           documentation
install/        environment.yml for conda/Micromamba, exact dependency versions
data/library/   precomputed compounds (index.json + .orcacosmo)
benchmarks/     comparison with measured data
tests/          automated tests
tutorial/       script version of the FACCTs openCOSMO-RS notebook this project started from
results/        paracetamol screen and temperature curves
```

## Citation

If you use this software, please cite it:

> Harle, S. *EutecticSolvent (OS-NADES Simulator): solubility and eutectic phase diagrams in natural
> deep eutectic solvents with ORCA and openCOSMO-RS*. Zenodo. https://doi.org/10.5281/zenodo.25402594

This DOI always points to the latest version; each release also has its own DOI (v0.1.12:
[10.5281/zenodo.25718048](https://doi.org/10.5281/zenodo.25718048), v0.1.11:
[10.5281/zenodo.25621861](https://doi.org/10.5281/zenodo.25621861), v0.1.10:
[10.5281/zenodo.25620305](https://doi.org/10.5281/zenodo.25620305), v0.1.9:
[10.5281/zenodo.25618042](https://doi.org/10.5281/zenodo.25618042), v0.1.8:
[10.5281/zenodo.25594897](https://doi.org/10.5281/zenodo.25594897), v0.1.7:
[10.5281/zenodo.25479270](https://doi.org/10.5281/zenodo.25479270), v0.1.6:
[10.5281/zenodo.25471954](https://doi.org/10.5281/zenodo.25471954), v0.1.5:
[10.5281/zenodo.25466568](https://doi.org/10.5281/zenodo.25466568), v0.1.4:
[10.5281/zenodo.25453256](https://doi.org/10.5281/zenodo.25453256), v0.1.3:
[10.5281/zenodo.25435135](https://doi.org/10.5281/zenodo.25435135), v0.1.2:
[10.5281/zenodo.25423781](https://doi.org/10.5281/zenodo.25423781), v0.1.1:
[10.5281/zenodo.25420368](https://doi.org/10.5281/zenodo.25420368), v0.1.0:
[10.5281/zenodo.25402595](https://doi.org/10.5281/zenodo.25402595)). GitHub's "Cite this repository"
button gives BibTeX and APA formats.

Please also cite ORCA, which computed the molecule data. Its licence requires this in scientific publications:

> Neese, F. Software Update: The ORCA Program System—Version 6.0. *WIREs Comput. Mol. Sci.* **2025**, *15*, e70019.
> https://doi.org/10.1002/wcms.70019

## Author

OS-NADES Simulator is written by [Sachin Harle](https://sachinharle.github.io) (MIT World Peace University, Pune; ORCID [0000-0001-5572-4047](https://orcid.org/0000-0001-5572-4047)). More of my software, publications and contact details are on my website, [sachinharle.github.io](https://sachinharle.github.io).

## License

- **Source code:** MIT, see [LICENSE](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/LICENSE).
- **Bundled molecule data:** computed with ORCA, so **not** MIT. The `.orcacosmo` files and values derived from them are for
  academic and private non-commercial use only, under the conditions of the ORCA licence. See
  [DATA_LICENSE.txt](https://github.com/sachinharle/OS-NADES-Simulator/blob/main/data/library/DATA_LICENSE.txt). This
  also applies to using the simulator with the bundled library, online demo included.
- **ORCA** is not included. Everyone who computes new molecules downloads it with their own account and accepts its licence,
  which allows academic and private non-commercial use. Commercial licences are available from FACCTs.
- openCOSMO-RS, OPI and the other dependencies have their own licences.
