"""Installation checks for ``osnades status``, ``osnades setup`` and the Settings page.

Each check reports what was found and, if something is wrong, how to fix it. The calculations are optional:
``test="serial"`` runs one small ORCA job; ``test="full"`` also runs the two steps every new molecule needs
(xTB optimisation, COSMO surface) and, if more than one core is set, a parallel job.
"""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

from . import orca
from .config import Settings, _is_linux_elf
from .structures import parse_xyz

WATER = "3\n\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n"
DOCS = "https://github.com/sachinharle/OS-NADES-Simulator/blob/main/docs"


@dataclass
class Check:
    name: str
    ok: bool
    detail: str
    fix: str = ""

    def __str__(self) -> str:
        return f"{'[ ok ]' if self.ok else '[FAIL]'} {self.name}: {self.detail}" + (f"\n       → {self.fix}" if self.fix else "")


def passed(checks: list[Check]) -> bool:
    return all(c.ok for c in checks)


def _first_line(cmd: list[str], contains: str = "") -> str | None:
    """First output line of a command that contains ``contains``; None if the command cannot run."""
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return None
    lines = [ln.strip(" *") for ln in (p.stdout + p.stderr).splitlines() if contains in ln and ln.strip(" -*")]
    return lines[0] if p.returncode == 0 and lines else None


def check_library(settings: Settings) -> list[Check]:
    """The part that works without ORCA: the compound library and openCOSMO-RS."""
    from .library import Library
    from .thermo import Engine, SolventSystem

    lib = Library(settings)
    n = len(lib.all())
    if not n:
        return [Check("Compound library", False, f"empty ({lib.dir})", "Set up ORCA, then run: osnades bootstrap (or restore a backup).")]
    out = [Check("Compound library", True, f"{n} species in {lib.dir}")]
    if lib.has("ibuprofen") and lib.has("ethanol"):
        try:
            row = Engine(lib).screen("ibuprofen", [SolventSystem.parse("ethanol", lib)], 298.15,
                                     dh_fus=25500.0, t_fus=347.0).iloc[0]
            out.append(Check("openCOSMO-RS", True, f"test solubility computed (x = {row['x']:.3g})"))
        except Exception as exc:  # noqa: BLE001
            out.append(Check("openCOSMO-RS", False, f"test solubility failed: {exc}", "Reinstall osnades."))
    return out


def check_orca(settings: Settings) -> list[Check]:
    """ORCA, xTB and what they need to run (Docker or Open MPI), without starting a calculation."""
    home, mode = settings.orca_home, settings.resolved_mode
    if home is None or not (Path(home) / "orca").is_file():
        return [Check("ORCA", False, f"ORCA binary not found (ORCA folder: {home or 'not set'})",
                      "Only needed to compute new molecules. Run: osnades setup --orca-home /path/to/orca_folder")]
    home = Path(home)
    if mode == "native" and platform.system() != "Linux" and _is_linux_elf(home / "orca"):
        return [Check("ORCA", False, f"{home} holds a Linux build, which cannot run natively here",
                      "Use --mode docker, or install the ORCA build for this computer.")]
    out = [Check("ORCA", True, f"{home} ({mode} mode)")]
    if not (home / "orca_2json").is_file():
        out.append(Check("orca_2json", False, f"missing from {home}", "Install the complete ORCA package."))
    try:
        xtb = orca.find_xtb(settings)
        if mode == "native":
            v = _first_line([str(xtb), "--version"], "version")
            out.append(Check("xTB", True, f"{xtb} ({v.partition(' compiled by')[0]})") if v else
                       Check("xTB", False, f"{xtb} does not run", "Install an xTB build for this computer."))
        else:
            out.append(Check("xTB", True, str(xtb)))
    except orca.OrcaError as exc:
        out.append(Check("xTB", False, str(exc)))
    return out + (_check_docker(settings) if mode == "docker" else _check_mpi(settings))


def _check_docker(settings: Settings) -> list[Check]:
    if shutil.which("docker") is None:
        return [Check("Docker", False, "Docker CLI not found", "Install Docker Desktop (or Docker Engine).")]
    try:
        info = subprocess.run(["docker", "info", "--format", "{{.ServerVersion}}"], capture_output=True, text=True,
                              timeout=60)
    except subprocess.TimeoutExpired:
        info = None
    if info is None or info.returncode != 0:
        return [Check("Docker", False, "Docker daemon is not running", "Start Docker Desktop and try again.")]
    out = [Check("Docker", True, f"version {info.stdout.strip()}")]
    img = subprocess.run(["docker", "image", "inspect", settings.docker_image], capture_output=True, text=True)
    out.append(Check("Runtime image", True, settings.docker_image) if img.returncode == 0 else
               Check("Runtime image", False, f"{settings.docker_image} is missing",
                     "Build it with: osnades setup --mode docker (or the button on the Settings page)"))
    return out


def _check_mpi(settings: Settings) -> list[Check]:
    if settings.ncores <= 1:
        return [Check("Open MPI", True, "not needed (1 core per ORCA job)")]
    mpi = os.environ.get("OPI_MPI")
    exe = shutil.which("mpirun", path=str(Path(mpi).expanduser() / "bin") if mpi else None)
    version = _first_line([exe, "--version"]) if exe else None
    if version is None:
        return [Check("Open MPI", False, f"no working mpirun found, but {settings.ncores} cores per job are set",
                      "Set 1 core (osnades setup --ncores 1), or install the Open MPI version your ORCA build names.")]
    fortran = _first_line([str(Path(exe).with_name("ompi_info"))], "Fort compiler:")
    if platform.system() == "Darwin" and fortran and fortran.split(":")[-1].strip() == "none":
        # the water test is too small to need it, so it would pass and larger molecules would fail
        return [Check("Open MPI", False, f"{exe} was built without Fortran support, which ORCA needs for larger molecules",
                      "Set 1 core (osnades setup --ncores 1), or rebuild Open MPI with gfortran installed.")]
    return [Check("Open MPI", True, f"{exe}: {version} (must be the version your ORCA build was made for)")]


def run_tests(settings: Settings, full: bool = True) -> list[Check]:
    """Small calculations on water. Stops at the first failure, because the later steps depend on it."""
    work = settings.jobs_dir / f"check_{time.strftime('%Y%m%d-%H%M%S')}"
    geom = parse_xyz(WATER)
    quiet = lambda s: None  # noqa: E731

    def serial():
        return f"E = {orca.single_point_energy(settings, geom, work / 'serial'):.6f} Eh"

    def xtb():
        orca.xtb_optimize(settings, geom, work / "xtb", "opt", ncores=1, log=quiet)
        return "geometry optimised"

    def cosmo():
        return orca.cosmors_orcacosmo(settings, geom, work / "cosmo", "cosmo", ncores=1, log=quiet).name + " written"

    def parallel():
        orca.single_point_energy(settings, geom, work / "parallel", ncores=settings.ncores)
        return f"{settings.ncores} cores"

    steps = [("Test 1, ORCA on one core", serial, "")]
    if full:
        steps += [("Test 2, xTB optimisation", xtb, ""), ("Test 3, COSMO surface", cosmo, "")]
        if settings.ncores > 1:
            steps.append(("Test 4, parallel ORCA", parallel,
                          "One core works, so you can use: osnades setup --ncores 1"))
    out: list[Check] = []
    for name, fn, fix in steps:
        t = time.time()
        try:
            out.append(Check(name, True, f"{fn()} ({time.time() - t:.0f} s)"))
        except Exception as exc:  # noqa: BLE001
            out.append(Check(name, False, str(exc), fix or f"See {DOCS}/TROUBLESHOOTING.md"))
            break
    return out


def diagnose(settings: Settings, test: str | None = None) -> list[Check]:
    """All checks; ``test`` is None, "serial" or "full"."""
    backend = check_orca(settings)
    if test and passed(backend):
        backend += run_tests(settings, full=test == "full")
    return check_library(settings) + backend
