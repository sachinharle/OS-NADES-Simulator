# Installation

From a fresh computer to a first prediction, with a check after every step.

- [Which option do I need?](#which-option-do-i-need)
- [Software requirements](#software-requirements)
- [Option A: online](#option-a-online-simulator)
- [Option B: local](#option-b-local-simulator)
- [Option C: full, with ORCA](#option-c-full-computational-installation)
- [Verify the installation](#verify-the-installation)
- [Settings and environment variables](#settings-and-environment-variables)
- [Where files are stored](#where-files-are-stored)
- [Reproducible installation](#reproducible-installation)
- [Upgrade, back up, uninstall](#upgrade-back-up-uninstall)

## Which option do I need?

| Capability | A. Online | B. Local | C. Full |
|---|:---:|:---:|:---:|
| Precomputed compound library | ✓ | ✓ | ✓ |
| Solubility prediction | ✓ | ✓ | ✓ |
| Binary and ternary phase diagrams | ✓ | ✓ | ✓ |
| NADES optimisation | ✓ | ✓ | ✓ |
| Your own compound library, kept between sessions | – | ✓ | ✓ |
| Import existing `.orcacosmo` files | – | ✓ | ✓ |
| Command line | – | ✓ | ✓ |
| Compute new molecules (σ-surfaces) | – | – | ✓ |

**You need ORCA only for the last row.** Start with A or B; B becomes C when you add ORCA, without reinstalling.

## Software requirements

You install these yourself:

| Software | Purpose | Needed for |
|---|---|---|
| Python ≥ 3.11 (3.12 recommended) | runs the application | B, C |
| Git | downloads the source code | Method 3 only |
| [uv](https://docs.astral.sh/uv/getting-started/installation/) | manages Python environments | Method 3 only |
| [Micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) or conda | alternative environment manager, can also install Python | Method 2 only |
| ORCA 6.1.x | quantum chemistry and COSMO surfaces | C |
| xTB ≥ 6.7.1 | GFN2-xTB geometry optimisation | C; comes with some ORCA packages for Linux |
| Open MPI, the version named by your ORCA build | ORCA on several cores | C, optional |
| Docker | runs a Linux ORCA build on a Mac | C, optional |

`pip` installs these automatically; no separate commands are needed:

| Package | Purpose |
|---|---|
| OPI (`orca-pi` 2.x) | Python interface to ORCA |
| openCOSMO-RS (`opencosmorspy`) | activity coefficients |
| RDKit | SMILES and 3D geometries |
| Streamlit | web interface |
| NumPy, SciPy, pandas | numerical calculations |
| Matplotlib, Plotly, py3Dmol | plots and 3D viewer |
| certifi | secure connections for the fusion-data lookup |

## Option A: online simulator

Open **[os-nades.streamlit.app](https://os-nades.streamlit.app)**. There is nothing to install. It uses the precomputed
compounds and is read-only. If the page says the app is asleep, press the button to wake it; it takes about a minute.

## Option B: local simulator

Choose **one** method. The commands are for a Linux or macOS terminal.

First check Python:

```bash
python3 --version
```

It should print 3.11 or newer. If not, install Python from [python.org](https://www.python.org/downloads/), or use
Method 2, which installs Python for you.

### Method 1: standard Python

```bash
python3 -m venv ~/osnades-env
```
```bash
source ~/osnades-env/bin/activate
```
```bash
python -m pip install --upgrade pip
```
```bash
python -m pip install osnades
```
```bash
osnades app
```

On Debian or Ubuntu, if the first command fails, run `sudo apt install python3-venv` and repeat it.

### Method 2: Micromamba

Use this if you have no suitable Python, or if conda's solver gives you errors.

```bash
micromamba create -n osnades -c conda-forge python=3.12 pip -y
```
```bash
micromamba activate osnades
```
```bash
python -m pip install osnades
```
```bash
osnades app
```

From a source checkout, [`install/environment.yml`](../install/environment.yml) does the first and third step in one go:
`micromamba env create -f install/environment.yml` (or `conda env create -f install/environment.yml`).

### Method 3: from GitHub

For working on the code, or to use changes that are not released yet. Install Git and
[uv](https://docs.astral.sh/uv/getting-started/installation/) first.

```bash
git clone https://github.com/sachinharle/OS-NADES-Simulator.git
```
```bash
cd OS-NADES-Simulator
```
```bash
uv venv --python 3.12 .venv
```
```bash
source .venv/bin/activate
```
```bash
uv pip install -e ".[dev]"
```
```bash
osnades app
```

### Check it

`osnades app` opens the simulator at <http://localhost:8501>. Stop it with Ctrl+C. Then try the command line:

```bash
osnades solubility ibuprofen -s Water -T 298.15
```

Expected (the first run can take longer):

```
solvent      T          x          w  g_per_kg  ln_gamma  ln_gamma_inf  x_ideal note
  Water 298.15 1.2103e-05 0.00013857   0.13858    9.7821        9.7841  0.21439
```

The same numbers mean that the compound library and openCOSMO-RS work. **Option B is complete.**

> **Every new terminal** needs the environment activated again: `source ~/osnades-env/bin/activate`,
> `micromamba activate osnades`, or `source .venv/bin/activate` in the project folder.

### Windows

Use [WSL2](https://learn.microsoft.com/windows/wsl/install) (Linux inside Windows) and follow the Linux instructions.
Neither WSL2 nor a direct Windows installation has been tested with this project yet;
[reports are welcome](https://github.com/sachinharle/OS-NADES-Simulator/issues).

## Option C: full computational installation

Complete Option B first, then follow **[ORCA_SETUP.md](ORCA_SETUP.md)** for ORCA, xTB, Open MPI and Docker.

## Verify the installation

Go through the levels in order. Each builds on the one before, so the first failure shows where the problem is.

| Level | Command | What it proves | Option |
|---|---|---|---|
| 1. Application | `osnades --help` | the program is installed and the environment is active | B, C |
| 2. Thermodynamics | `osnades solubility ibuprofen -s Water -T 298.15` | compound library and openCOSMO-RS work | B, C |
| 3. ORCA found | `osnades status` | ORCA, xTB and Docker or Open MPI are found | C |
| 4. Calculations | `osnades status --test` | ORCA, xTB, the COSMO surface and parallel runs work | C |
| 5. New molecule | `osnades add test_water …` (below) | the whole route from SMILES to library | C |

`osnades status --test` needs version 0.1.8 or newer for the xTB, COSMO and parallel tests; version 0.1.7 runs only the
first ORCA test. A successful run ends like this:

```
[ ok ] Test 1, ORCA on one core: E = -75.960984 Eh (1 s)
[ ok ] Test 2, xTB optimisation: geometry optimised (1 s)
[ ok ] Test 3, COSMO surface: cosmo.solute.orcacosmo written (5 s)
[ ok ] Test 4, parallel ORCA: 4 cores (6 s)
```

Test 4 runs only if more than one core is set. A line marked `[FAIL]` is followed by what to do. The app shows the same
checks under **Settings → Check installation** and **Run full test**. With Option B, `osnades status` reports that ORCA
was not found; that is expected.

Level 5, a small molecule from start to finish:

```bash
osnades add test_water --smiles "O" --optimizer xtb --conformers 1 --no-fusion-lookup
```
```bash
osnades list
```

`test_water` should be in the list with source `orca`, and its surface in `library/test_water/conf0.orcacosmo`
(see [where files are stored](#where-files-are-stored)). Remove it again:

```bash
osnades remove test_water
```

## Settings and environment variables

Settings are saved by `osnades setup` or the app's **Settings** page. An environment variable overrides the saved value.

| Variable | Purpose |
|---|---|
| `OSNADES_HOME` | folder for settings, compounds and jobs |
| `OSNADES_ORCA_HOME` | ORCA folder |
| `OSNADES_ORCA_MODE` | `auto`, `native` or `docker` |
| `OSNADES_NCORES` | cores per ORCA job |
| `OSNADES_DOCKER_IMAGE` | Docker runtime image |
| `OSNADES_DEMO` | `1` makes the app read-only, as online |
| `ORCA_HOME` | ORCA folder, used only if none is saved and `OSNADES_ORCA_HOME` is not set |
| `XTBEXE` | full path of the xTB program ORCA should use (native mode only). Leave it unset to use ORCA's own |
| `OPI_MPI` | Open MPI folder (the one containing `bin` and `lib`), if it is not on `PATH` (native mode only) |

An `export` command lasts until you close the terminal. To keep it, add the line to `~/.bashrc` (most Linux systems) or
`~/.zshrc` (macOS) and open a new terminal.

## Where files are stored

| | From GitHub (Method 3) | From PyPI (Methods 1 and 2) |
|---|---|---|
| Settings | `data/osnades.toml` | `~/.osnades/osnades.toml` |
| Compound library | `data/library/` | `~/.osnades/library/` |
| Your solvents | `data/library/solvents.json` | `~/.osnades/library/solvents.json` |
| ORCA jobs | `data/jobs/` | `~/.osnades/jobs/` |

`OSNADES_HOME` replaces `data/` or `~/.osnades/`. `osnades status` prints the folder in use (`home`).

Each job has its own folder, for example `jobs/lutein_20261223-130228/conf0/`, with the xTB optimisation in `opt/` and
the COSMO calculation in `cosmo/`. If a job fails, look at the `.out` and `.err` files there. Finished jobs can be
deleted to free space: the library keeps its own copy of each surface.

## Reproducible installation

[`install/requirements-lock.txt`](../install/requirements-lock.txt) lists an exact version of every dependency. To install
those versions, from a source checkout:

```bash
python -m pip install osnades -c install/requirements-lock.txt
```

For a publication, also note the simulator version, the ORCA version, the openCOSMO-RS parameter set and the source of
the fusion data.

## Upgrade, back up, uninstall

**Back up** your compounds and settings (PyPI installation):

```bash
tar -czf osnades-backup.tar.gz -C ~ .osnades/library .osnades/osnades.toml
```

If you have never saved settings, leave out `.osnades/osnades.toml`.

**Upgrade** from PyPI:

```bash
python -m pip install --upgrade osnades
```

For a source checkout, run `git pull` and then `uv pip install -e ".[dev]"`. An upgrade leaves your library alone, so
compounds newly bundled with a release do not appear in an existing `~/.osnades/library`. To see them, use a new, empty
folder: `OSNADES_HOME=~/osnades-new osnades list`.

**Uninstall:** `python -m pip uninstall osnades`, then delete the environment folder (`~/osnades-env`) or run
`micromamba env remove -n osnades`. Your compounds stay in `~/.osnades`; delete that folder only if you no longer need
them. If you used Docker, `docker image rm osnades/orca-runtime:latest` removes the runtime image.
