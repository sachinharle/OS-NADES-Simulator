# Installation

From a fresh computer to a first prediction, with a check after every step.

- [Software requirements](#software-requirements)
- [Install the simulator](#install-the-simulator)
- [Add ORCA and compute the molecules](#add-orca-and-compute-the-molecules)
- [Verify the installation](#verify-the-installation)
- [Settings and environment variables](#settings-and-environment-variables)
- [Where files are stored](#where-files-are-stored)
- [Reproducible installation](#reproducible-installation)
- [Upgrade, back up, uninstall](#upgrade-back-up-uninstall)

The simulator comes without molecule data, because the ORCA licence limits how data made with ORCA may be shared. You
compute them once with your own copy of ORCA, which is free for academic use. Predictions then run without ORCA.

## Software requirements

You install these yourself:

| Software | Purpose | Needed for |
|---|---|---|
| Python ≥ 3.11 (3.12 recommended) | runs the application | everything |
| Git | downloads the source code | Method 3 only |
| [uv](https://docs.astral.sh/uv/getting-started/installation/) | manages Python environments | Method 3 only |
| [Micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) or conda | alternative environment manager, can also install Python | Method 2 only |
| ORCA 6.1.x | quantum chemistry and COSMO surfaces | new molecules |
| xTB ≥ 6.7.1 | GFN2-xTB geometry optimisation | new molecules; comes with some ORCA packages for Linux |
| Open MPI, the version named by your ORCA build | ORCA on several cores | optional |
| Docker | runs a Linux ORCA build on a Mac | optional |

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

## Install the simulator

Choose **one** method. The commands are for a Linux or macOS terminal.

### Installer (easiest)

Download the installer, then run it:

```bash
curl -fsSLO https://raw.githubusercontent.com/sachinharle/OS-NADES-Simulator/main/install.sh
```
```bash
sh install.sh
```

It is a readable script. It creates a private Python environment in `~/.local/share/osnades`, installs the newest version
from PyPI, and adds the command `~/.local/bin/osnades` and an app: **OS-NADES Simulator** in `~/Applications` on a Mac, or
in the applications menu on Linux. It needs no administrator rights and does not change your shell settings. If there is no
Python 3.11 to 3.13, it offers to download one for this program only.

The app opens a terminal window and your browser. Closing the terminal window stops it. On the first start, the **Setup**
page connects your own copy of ORCA, which the installer neither includes nor downloads.

| To | Run |
|---|---|
| update | `sh install.sh` again |
| remove the program | `sh install.sh --uninstall` (compounds and settings in `~/.osnades` stay) |
| see all options | `sh install.sh --help` |

If you used the installer, continue with [Add ORCA](#add-orca-and-compute-the-molecules). In the commands of this guide,
write `~/.local/bin/osnades` if `osnades` is not found.

For the methods below, first check Python:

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

`osnades app` opens the simulator at <http://localhost:8501>. Stop it with Ctrl+C. The compound library is still empty.

> **Every new terminal** needs the environment activated again: `source ~/osnades-env/bin/activate`,
> `micromamba activate osnades`, or `source .venv/bin/activate` in the project folder.

### Windows

Use [WSL2](https://learn.microsoft.com/windows/wsl/install) (Linux inside Windows) and follow the Linux instructions.
Neither WSL2 nor a direct Windows installation has been tested with this project yet;
[reports are welcome](https://github.com/sachinharle/OS-NADES-Simulator/issues).

## Add ORCA and compute the molecules

**In the app** (version 0.1.13 or newer): start `osnades app` and follow the **Setup** page, which opens by itself while the
library is empty.

1. **Get ORCA**: download it with your own registration and confirm that you use it under its licence. The simulator
   neither includes nor downloads ORCA, and never asks for your ORCA login.
2. **Connect ORCA**: choose the folder it found, or type another one, and the number of cores. One core always works.
3. **Test it**: water is computed with ORCA, xTB and COSMO. If you change the folder or the cores later, test again.
4. **Compute the first molecules**: the starter set (7), the preset solvents (24) or everything (76). You can stop after
   any molecule and continue later. The starter set took about two minutes on a recent Mac with four cores.

**With commands:**

Follow **[ORCA_SETUP.md](ORCA_SETUP.md)** for ORCA, xTB, Open MPI and Docker. Then compute the first molecules:

```bash
osnades bootstrap Water Ethanol --species paracetamol
```
```bash
osnades solubility paracetamol -s Water -s Ethanol -T 298.15
```

| Command | Computes |
|---|---|
| `osnades bootstrap` | the species of the 26 preset solvents |
| `osnades bootstrap --all` | all 76 species of the benchmarks, with their published fusion data |

Molecules already in the library are skipped, so you can stop and repeat the command. Results can differ a little from the
published benchmarks, because the shape of a flexible molecule can come out differently.

## Verify the installation

Go through the levels in order. Each builds on the one before, so the first failure shows where the problem is.

| Level | Command | What it proves |
|---|---|---|
| 1. Application | `osnades --help` | the program is installed and the environment is active |
| 2. ORCA found | `osnades status` | ORCA, xTB and Docker or Open MPI are found |
| 3. Calculations | `osnades status --test` | ORCA, xTB, the COSMO surface and parallel runs work |
| 4. New molecule | `osnades add test_water …` (below) | the whole route from SMILES to library |
| 5. Thermodynamics | `osnades solubility paracetamol -s Water -T 298.15` | the library and openCOSMO-RS work (after `osnades bootstrap`) |

`osnades status --test` needs version 0.1.8 or newer for the xTB, COSMO and parallel tests; version 0.1.7 runs only the
first ORCA test. A successful run ends like this:

```
[ ok ] Test 1, ORCA on one core: E = -75.960984 Eh (1 s)
[ ok ] Test 2, xTB optimisation: geometry optimised (1 s)
[ ok ] Test 3, COSMO surface: cosmo.solute.orcacosmo written (5 s)
[ ok ] Test 4, parallel ORCA: 4 cores (6 s)
```

Test 4 runs only if more than one core is set. A line marked `[FAIL]` is followed by what to do. The app shows the same
checks under **Settings → Check installation** and **Run full test**. A new
installation also reports an empty compound library until you run `osnades bootstrap`.

Level 4, a small molecule from start to finish:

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

**Upgrade** with the installer: run `sh install.sh` again. From PyPI:

```bash
python -m pip install --upgrade osnades
```

For a source checkout, run `git pull` and then `uv pip install -e ".[dev]"`. An upgrade from PyPI leaves your
library alone. **Before you update a source checkout from version 0.1.12 or earlier**, copy `data/library` to another folder:
those versions kept the molecules in Git, and `git pull` removes them. Copy them back afterwards.

**Uninstall:** with the installer, `sh install.sh --uninstall`. Otherwise `python -m pip uninstall osnades`, then delete the environment folder (`~/osnades-env`) or run
`micromamba env remove -n osnades`. Your compounds stay in `~/.osnades`; delete that folder only if you no longer need
them. If you used Docker, `docker image rm osnades/orca-runtime:latest` removes the runtime image.
