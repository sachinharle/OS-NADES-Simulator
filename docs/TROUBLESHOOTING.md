# Troubleshooting

Start with this command. It checks each part and says how to fix what is missing (add `--test` to run calculations too):

```bash
osnades status
```

## Installation and app

| Message | Likely cause | What to do |
|---|---|---|
| `osnades: command not found` | the environment is not active, or osnades is not installed in it | activate it (`source ~/osnades-env/bin/activate` or `micromamba activate osnades`), then `python -m pip show osnades` |
| `No matching distribution found for osnades` | Python older than 3.11 | check `python --version`; use [Method 2](INSTALLATION.md#method-2-micromamba) |
| `externally-managed-environment` | pip was run outside an environment | create one first, as in [Method 1](INSTALLATION.md#method-1-standard-python) |
| conda: `libmamba` solver not recognised or broken | broken conda installation | use [Micromamba](INSTALLATION.md#method-2-micromamba), or add `--solver classic` to the conda command |
| conda: packages not found, with a note that `use_only_tar_bz2` is enabled | an old conda setting hides newer packages | `conda config --set use_only_tar_bz2 false`, or use Micromamba |
| `Port 8501 is not available` or already in use | another program uses the port you chose | leave out `--port`: the app then takes the next free one (versions up to 0.1.13: `osnades app --port 8502`) |

## ORCA

| Message | Likely cause | What to do |
|---|---|---|
| `ORCA binary not found` | wrong folder, or ORCA is not installed | `osnades setup --orca-home /path/to/orca_folder`: the folder that contains the file `orca` |
| `holds a Linux build, which cannot run natively here` | Linux ORCA on a Mac in native mode | `osnades setup --mode docker`, or install ORCA for macOS |
| `otool_xtb not available`, `xTB not found` | ORCA has no xTB program | [install xTB](ORCA_SETUP.md#3-check-xtb) |
| `Environment variable XTBEXE for xtb has been set!` and then `WARNING:  not available` | `XTBEXE` is set but blank or wrong | `unset XTBEXE`, or set it to the full path of xTB. Remove the line from `~/.bashrc` or `~/.zshrc` too |
| `mpirun: not found`, or a job fails right after `Calling Command: mpirun` | Open MPI is missing or the wrong version | `osnades setup --ncores 1` works at once; then [install the matching version](ORCA_SETUP.md#5-use-several-cores-native-mode) |
| the ORCA test passes but molecules fail | the ORCA test alone uses one core and no xTB | `osnades status --test` runs all four tests |
| failures with an ORCA older than 6.1 | not supported by OPI 2.x | install [ORCA 6.1.1](ORCA_SETUP.md#1-install-orca) |

## Docker

| Message | Likely cause | What to do |
|---|---|---|
| `Docker CLI not found` | Docker is not installed | install Docker Desktop |
| `Docker daemon is not running`, `Cannot connect to the Docker daemon` | Docker is stopped | start Docker Desktop, wait until it is ready, retry the job |
| `Dockerfile not found` | version 0.1.7 from PyPI | upgrade to 0.1.8 or newer, or [install from GitHub](INSTALLATION.md#method-3-from-github) |
| `Runtime image … is missing` | the image was not built or was deleted | `osnades setup --mode docker` |

## Compounds and results

| Message | Likely cause | What to do |
|---|---|---|
| missing ΔH_fus or T_m | no published data were found | enter literature or estimated values ([units](USER_GUIDE.md#units-and-fusion-data)) |
| `The solute must be a single neutral molecule` | the SMILES is a salt or has several parts | use the neutral form (capric acid is `CCCCCCCCCC(=O)O`), or add each ion separately |
| `SMILES has several fragments` | same | same |
| solubility far too high or low | often a unit error | ΔH_fus is in J/mol on the command line and kJ/mol in the app |

## Reading a failed job

The app's **Jobs** page gives the reason and the output file. Every job folder is kept
([where](INSTALLATION.md#where-files-are-stored)); `opt/` holds the xTB step, `cosmo/` the COSMO step. This prints the
error files of the newest job of a PyPI installation:

```bash
tail -n 30 "$(ls -td ~/.osnades/jobs/*/ | head -1)"conf0/*/*.err
```

Still stuck? [Open an issue](https://github.com/sachinharle/OS-NADES-Simulator/issues) with the output of
`osnades status --test`, your operating system and the ORCA file name. The output contains folder names, which can include
your user name; remove them if you prefer.
