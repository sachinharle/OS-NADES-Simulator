# ORCA setup

ORCA is needed only to **compute new molecules**. Complete [Option B](INSTALLATION.md#option-b-local-simulator) first and
keep its environment active.

The route: install ORCA → check xTB → run on **one core** → test → add Open MPI for more cores.

## Choose a backend

| Computer | Backend | You need | Tested |
|---|---|---|---|
| Linux x86-64 | native | ORCA for Linux; Open MPI for several cores | yes, full test with ORCA 6.1.1 on one and four cores; ibuprofen on four |
| Mac with Apple silicon | native | ORCA for macOS arm64, xTB for macOS arm64 | yes, full test with ORCA 6.1.1 on one and four cores; ibuprofen on four |
| Mac with Apple silicon, Linux ORCA | Docker | ORCA for Linux x86-64, Docker Desktop | yes, ORCA 6.1.0 |
| Windows | WSL2, as for Linux | ORCA for Linux | not yet |

Native is several times faster than Docker emulation. `--mode auto`, the default, uses Docker when it finds a Linux ORCA
on a Mac, and native otherwise.

## 1. Install ORCA

1. Register at the [ORCA forum](https://orcaforum.kofo.mpg.de) (free for academic use).
2. In its download section, choose **ORCA 6.1.1** for your operating system and processor. `uname -m` prints the
   processor: `x86_64`, or `arm64` on Apple silicon.
3. Note the Open MPI version in the file name: `orca_6_1_1_linux_x86-64_shared_openmpi418.run` needs Open MPI 4.1.8.
4. Run the installer, using your file's name:

```bash
chmod u+x ~/Downloads/orca_6_1_1_linux_x86-64_shared_openmpi418.run
```
```bash
~/Downloads/orca_6_1_1_linux_x86-64_shared_openmpi418.run -- -p "$HOME/orca_6_1_1"
```

Install the complete package: the simulator also needs `orca_2json` and the other programs next to `orca`. If a macOS
package lacks `openCOSMORS`, that is fine: ORCA runs it last, for a value the simulator does not use.

**On a Mac**, ORCA may start but stop in its first step (`error termination in GUESS`) because macOS blocks the programs
of a folder downloaded with a browser. If you downloaded ORCA from the official site, remove the download mark; macOS then
no longer checks these files:

```bash
xattr -dr com.apple.quarantine "$HOME/orca_6_1_1"
```

**Which version?** The simulator uses OPI 2.x, which is made for ORCA 6.1 (officially 6.1.1 or newer).

| ORCA | Status |
|---|---|
| 6.0 and older | not supported by OPI |
| 6.1.0 | works; it lacks the `--version` option, so the simulator turns OPI's version check off (`version_check = false` in `osnades.toml`) |
| 6.1.1 | recommended |
| 7.x | not tested; OPI's developers pair it with OPI 3, which the simulator does not use yet |

Because the version check is off, an unsupported ORCA is not refused; it fails during the tests in step 4.

## 2. Tell the simulator where ORCA is

Use your own folder:

```bash
export ORCA_HOME="$HOME/orca_6_1_1"
```
```bash
ls -l "$ORCA_HOME/orca" "$ORCA_HOME/orca_2json"
```

Both files must be listed. To use ORCA outside the simulator as well, add it to your path with
`export PATH="$ORCA_HOME:$PATH"` and check with `command -v orca`. On a Linux desktop, `/usr/bin/orca` is a screen reader,
not this program.

## 3. Check xTB

New molecules are first optimised with GFN2-xTB (`! XTB2 Opt`), for which ORCA starts a separate program, `otool_xtb`.
Some ORCA packages for Linux include it, others do not:

```bash
"$ORCA_HOME/otool_xtb" --version
```

This should report version 6.7.1 or newer. (With a Linux ORCA on a Mac this command cannot run; check with
`ls -l "$ORCA_HOME/otool_xtb"` instead.)

**If it is there but may not run** (`Permission denied`), allow it with `chmod +x "$ORCA_HOME/otool_xtb"`.

**If it is missing**, download xTB ≥ 6.7.1 for your system from the
[xTB releases](https://github.com/grimme-lab/xtb/releases), unpack it, and do one of these:

- copy its `bin/xtb` into the ORCA folder and name it `otool_xtb` (works in both modes); or
- point `XTBEXE` at it (native mode only):

```bash
export XTBEXE="/full/path/to/xtb"
```
```bash
"$XTBEXE" --version
```

On Linux x86-64, these commands install xTB 6.8.0 (tested); the third must print `OK`:

```bash
XTB=xtb-6.8.0-linux-x86_64-ifx-mkl.tar.xz
```
```bash
curl -LO "https://github.com/grimme-lab/xtb/releases/download/v6.8.0/$XTB"
```
```bash
echo "db090333361749ae0d9ccf0ce7c0035c0000f2ebad0847f6d77191d1954f4d68  $XTB" | sha256sum -c
```
```bash
mkdir -p xtb-6.8.0 && tar -xf "$XTB" -C xtb-6.8.0 --strip-components=1
```
```bash
cp xtb-6.8.0/bin/xtb "$ORCA_HOME/otool_xtb"
```

On a Mac with conda, this installs a native build (tested with xTB 6.8.0):

```bash
conda create -n xtb -c conda-forge xtb
```

The program is then `envs/xtb/bin/xtb` in the folder that `conda info --base` prints.

ORCA uses `XTBEXE` first, before its own xTB. If `XTBEXE` is set but blank or wrong, ORCA stops with
"`Please set the XTBEXE environment variable`". If you don't need it, remove it with `unset XTBEXE`. From version 0.1.8
on, the simulator ignores a blank value and names a wrong one before it starts ORCA.

Without xTB you can still add molecules with `--optimizer mmff`, which uses RDKit's force-field geometry instead.

## 4. Set up and test on one core

### Native

```bash
osnades setup --orca-home "$ORCA_HOME" --mode native --ncores 1
```
```bash
osnades status --test
```

### Docker (Linux ORCA on a Mac)

Install and start [Docker Desktop](https://www.docker.com/products/docker-desktop/), then check that it is running:

```bash
docker info
```
```bash
osnades setup --orca-home "$ORCA_HOME" --mode docker --ncores 4
```
```bash
osnades status --test
```

`setup` builds a small Linux image with Open MPI inside, so you can use several cores at once and skip step 5. ORCA is
**not** copied into the image: your ORCA folder is mounted read-only at run time and stays covered by its own licence.

> Version 0.1.7 from PyPI lacks the Dockerfile and reports "Dockerfile not found". Use version 0.1.8 or newer, or
> [install from GitHub](INSTALLATION.md#method-3-from-github).

All tests should show `[ ok ]`. Then compute your first molecule:

```bash
osnades add vanillin_test --smiles "COc1cc(C=O)ccc1O"
```

## 5. Use several cores (native mode)

On one core, ORCA needs no Open MPI. On several, it needs the version named in your ORCA file name. A different one is
the most common reason for a job that works on one core and fails on four.

```bash
mpirun --version
```

If the version is missing or different, build the right one in your home folder. This needs C and
Fortran compilers (`sudo apt install build-essential gfortran` on Ubuntu; `xcode-select --install` and `brew install gcc`
on a Mac). Without Fortran, small molecules work on several cores but larger ones fail with `MPI_Type_match_size`. A Linux
distribution's own package is often another version: use it only if the number matches exactly. For 4.1.8:

```bash
curl -LO https://download.open-mpi.org/release/open-mpi/v4.1/openmpi-4.1.8.tar.bz2
```
```bash
tar -xjf openmpi-4.1.8.tar.bz2
```
```bash
cd openmpi-4.1.8 && ./configure --prefix="$HOME/openmpi-4.1.8-install" && make -j 4 && make install
```

Check the version, and that the Fortran compiler is not `none`:

```bash
"$HOME/openmpi-4.1.8-install/bin/mpirun" --version
```
```bash
"$HOME/openmpi-4.1.8-install/bin/ompi_info" | grep "Fort compiler:"
```

Tell the simulator where it is, and add the same line to `~/.bashrc` or `~/.zshrc`:

```bash
export OPI_MPI="$HOME/openmpi-4.1.8-install"
```

Then raise the number of cores and test again; Test 4 is the parallel run:

```bash
osnades setup --ncores 4
```
```bash
osnades status --test
```

If Test 4 fails, go back to `osnades setup --ncores 1`: everything works on one core, only more slowly.

Test 4 uses a small molecule. To check a drug-sized one, compute ibuprofen under a test name (one to two minutes on
four cores):

```bash
osnades add ibuprofen_test --smiles "CC(C)Cc1ccc(C(C)C(=O)O)cc1" --dh-fus 25500 --t-fus 347
```
```bash
osnades solubility ibuprofen_test -s ethanol -s water -T 298.15
```

Expected mole fractions `x`, with ORCA 6.1.1 and xTB 6.8.0:

| Solvent | Linux x86-64 | Mac with Apple silicon |
|---|---|---|
| Ethanol | 0.4180 | 0.4187 |
| Water | 1.105e-05 | 1.109e-05 |

Do not compare with the `ibuprofen` of the bundled library: it was computed for another shape of the molecule and has
slightly different fusion data, so its values differ by up to about 20 %. For flexible molecules, `--conformers 4`
averages over several shapes; it takes about four times as long.

Remove the test molecule afterwards:

```bash
osnades remove ibuprofen_test
```

## Problems?

See [TROUBLESHOOTING.md](TROUBLESHOOTING.md). Official sources: the
[ORCA 6.1 installation tutorial](https://www.faccts.de/docs/orca/6.1/tutorials/first_steps/install.html), the
[ORCA 6.1 manual](https://www.faccts.de/docs/orca/6.1/manual/contents/quickstartguide/installation.html), its
[xTB section](https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/semiempirical.html), and
[OPI](https://github.com/faccts/opi).
