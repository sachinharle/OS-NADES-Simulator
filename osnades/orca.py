"""ORCA execution through OPI.

Two backends:

* ``native`` – ORCA binary runs directly on the host.
* ``docker`` – a Linux x86-64 ORCA build is run inside a small amd64 container
  (``osnades/docker/Dockerfile``). OPI is pointed at ``orca_shim/`` whose ``orca`` and
  ``orca_2json`` entries forward to ``docker run`` with the ORCA folder and the job
  directory bind-mounted at identical paths.
"""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
import time
from pathlib import Path
from typing import Callable

from .config import SHIM_DIR, Settings
from .structures import Geometry, parse_xyz

Log = Callable[[str], None]


class OrcaError(RuntimeError):
    pass


def configure_environment(settings: Settings) -> None:
    """Export the environment variables OPI (and the Docker shim) read."""
    if settings.orca_home is None:
        raise OrcaError("ORCA installation not found. Set orca_home in Settings or OSNADES_ORCA_HOME.")
    home = Path(settings.orca_home).expanduser()
    if settings.resolved_mode == "docker":
        os.environ["OPI_ORCA"] = str(SHIM_DIR)
        os.environ["OSNADES_ORCA_HOME"] = str(home)
        os.environ["OSNADES_DOCKER_IMAGE"] = settings.docker_image
        os.environ.pop("OPI_MPI", None)
    else:
        os.environ["OPI_ORCA"] = str(home)
        if not os.environ.get("XTBEXE", "x").strip():  # ORCA stops if XTBEXE is set but blank
            del os.environ["XTBEXE"]
        if platform.system() == "Darwin":
            _share_mpi_library()


def _share_mpi_library() -> None:
    """Tell mpirun where its library is, for ORCA's parallel programs on a Mac.

    They look for ``libmpi`` by name only, and macOS drops DYLD_LIBRARY_PATH from the shell in which ORCA starts
    mpirun. Open MPI itself can hand the variable to the programs it starts.
    """
    mpi = os.environ.get("OPI_MPI")
    exe = shutil.which("mpirun", path=str(Path(mpi).expanduser() / "bin") if mpi else None)
    if exe is None:
        return
    lib = Path(exe).parent.parent / "lib"
    if (lib / "libmpi.dylib").exists():
        os.environ.setdefault("OMPI_MCA_mca_base_env_list", f"DYLD_LIBRARY_PATH={lib}")


def build_docker_image(settings: Settings, log: Log = print) -> None:
    dockerfile_dir = Path(__file__).resolve().parent / "docker"
    if not (dockerfile_dir / "Dockerfile").exists():
        raise OrcaError(f"Dockerfile not found in {dockerfile_dir}")
    if shutil.which("docker") is None:
        raise OrcaError("Docker CLI not found: install Docker Desktop (or Docker Engine).")
    log(f"Building {settings.docker_image} ...")
    proc = subprocess.run(
        ["docker", "build", "--platform", "linux/amd64", "-t", settings.docker_image, str(dockerfile_dir)],
        capture_output=True, text=True,
    )
    if proc.returncode != 0:
        raise OrcaError(proc.stderr[-2000:])
    log("Docker image ready.")


def find_xtb(settings: Settings) -> Path:
    """The xTB program ORCA will use for the geometry optimisation; OrcaError says what to do if there is none.

    ORCA looks at $XTBEXE first, then for ``otool_xtb`` in its own folder, then for ``xtb`` on PATH.
    """
    home = Path(settings.orca_home).expanduser() if settings.orca_home else Path()
    if settings.resolved_mode == "docker":  # the container sees the ORCA folder only, and no XTBEXE
        if (home / "otool_xtb").is_file():
            return home / "otool_xtb"
        raise OrcaError(f"xTB not found: copy a Linux x86-64 xtb program to {home / 'otool_xtb'}.")
    if exe := os.environ.get("XTBEXE", "").strip():
        if found := shutil.which(exe):
            return Path(found)
        raise OrcaError(f"XTBEXE is set to {exe!r}, which is not a program that can be run. "
                        "Correct it, or remove it with: unset XTBEXE")
    for found in (shutil.which(home / "otool_xtb"), shutil.which("xtb")):
        if found:
            return Path(found)
    raise OrcaError(f"xTB not found: put it at {home / 'otool_xtb'}, or set XTBEXE to the full path of xtb.")


def failure_message(outfile: Path) -> str:
    """Why an ORCA run failed: the reason first (the app shows only the start), then the end of both outputs."""
    errfile = outfile.with_suffix(".err")
    out = outfile.read_text(errors="ignore") if outfile.exists() else ""
    err = errfile.read_text(errors="ignore").strip() if errfile.exists() else ""
    if "Cannot connect to the Docker daemon" in err:
        reason = "Docker is not running: start Docker Desktop and retry."
    elif "XTBEXE environment variable to the XTB executable" in out:
        reason = "xTB was not found: put it in the ORCA folder as otool_xtb, or set XTBEXE to its full path."
    elif "MPI_Type_match_size" in err:
        reason = ("this Open MPI was built without Fortran support, which ORCA needs for larger molecules on several "
                  "cores. Set the cores to 1, or rebuild Open MPI with a Fortran compiler (gfortran) installed.")
    elif "Calling Command: mpirun" in out[-1500:]:
        first = next((ln.strip() for ln in err.splitlines() if ln.strip(" -")), "no message")
        reason = (f"the parallel run could not be started or stopped early (mpirun: {first[:120]}). Set the cores "
                  "to 1, or install the OpenMPI version your ORCA build needs.")
    else:
        lines = [ln.strip() for ln in (out + "\n" + err).splitlines()
                 if ln.strip(" -=*") and "aborting the run" not in ln.lower()]
        reason = " ".join(lines[-3:])[-250:] if lines else "no output was written."
    return (f"ORCA failed: {reason}\nOutput file: {outfile}\n\n--- {errfile.name}\n{err[-1500:] or '(empty)'}"
            f"\n\n--- end of {outfile.name}\n{out[-1500:] or '(empty)'}")


def _run(
    settings: Settings, workdir: Path, basename: str, geom: Geometry, charge: int, mult: int,
    keywords: str, ncores: int | None = None, log: Log = print,
):
    from opi.core import Calculator
    from opi.input.structures.structure import Structure

    configure_environment(settings)
    workdir.mkdir(parents=True, exist_ok=True)
    xyz_path = workdir / f"{basename}.xyz"
    xyz_path.write_text(geom.to_xyz())
    calc = Calculator(basename=basename, working_dir=workdir, version_check=settings.version_check)
    calc.structure = Structure.from_xyz(xyz_path, charge=charge, multiplicity=mult)
    calc.input.add_arbitrary_string(keywords)
    n = ncores or settings.ncores
    if n and n > 1 and geom.symbols.__len__() > 1:
        calc.input.ncores = n
    calc.write_input()
    log(f"ORCA [{basename}] {keywords} (charge {charge}, mult {mult}, {n} cores)")
    t = time.time()
    calc.run()
    out = calc.get_output()
    outfile = workdir / f"{basename}.out"
    if not outfile.exists() or "ORCA TERMINATED NORMALLY" not in outfile.read_text(errors="ignore"):
        raise OrcaError(failure_message(outfile))
    log(f"ORCA [{basename}] finished in {time.time() - t:.0f} s")
    return out


def single_point_energy(settings: Settings, geom: Geometry, workdir: Path, ncores: int = 1) -> float:
    _run(settings, workdir, "check", geom, 0, 1, "! HF def2-SVP", ncores=ncores, log=lambda s: None)
    for line in (workdir / "check.out").read_text().splitlines():
        if line.startswith("FINAL SINGLE POINT ENERGY"):
            return float(line.split()[-1])
    raise OrcaError("Energy not found")


def xtb_optimize(
    settings: Settings, geom: Geometry, workdir: Path, basename: str, charge: int = 0, mult: int = 1,
    solvation: str | None = "water", ncores: int | None = None, log: Log = print,
) -> Geometry:
    """GFN2-xTB geometry optimisation (ORCA + bundled xtb), optional ALPB solvation."""
    if len(geom.symbols) == 1:
        return geom
    find_xtb(settings)  # say what is missing now, not after ORCA has started
    kw = "! XTB2 Opt" + (f" ALPB({solvation})" if solvation else "")
    _run(settings, workdir, basename, geom, charge, mult, kw, ncores=ncores, log=log)
    xyz = workdir / f"{basename}.xyz"
    return parse_xyz(xyz.read_text())


def _only_opencosmors_missing(settings: Settings, outfile: Path, surface: Path) -> bool:
    """True if ORCA wrote the complete σ-surface and stopped only because its openCOSMORS program is not installed.

    Some ORCA packages for macOS lack it. ORCA starts it last, for a solvation energy that is not used here.
    """
    return (not (Path(settings.orca_home).expanduser() / "openCOSMORS").exists()
            and outfile.exists() and "error termination in OpenCOSMO-RS" in outfile.read_text(errors="ignore")
            and surface.exists() and "#COSMO_corrected" in surface.read_text(errors="ignore"))


def cosmors_orcacosmo(
    settings: Settings, geom: Geometry, workdir: Path, basename: str, charge: int = 0, mult: int = 1,
    ncores: int | None = None, log: Log = print,
) -> Path:
    """Run ORCA's COSMO-RS protocol (BP86/def2-TZVPD gas + CPCM) and return the solute .orcacosmo file."""
    f = workdir / f"{basename}.solute.orcacosmo"
    try:
        _run(settings, workdir, basename, geom, charge, mult, f"!COSMORS({settings.cosmors_solvent})",
             ncores=ncores, log=log)
    except OrcaError:
        if not _only_opencosmors_missing(settings, workdir / f"{basename}.out", f):
            raise
        log(f"ORCA [{basename}] wrote the σ-surface; its own openCOSMORS step was skipped (not installed, not needed)")
    if not f.exists():
        raise OrcaError(f"Expected {f} was not produced")
    return f
