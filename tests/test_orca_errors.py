"""A failed ORCA run must report its reason first: the app shows only the start of the message."""
import os

import pytest

from osnades import orca
from osnades.config import Settings
from osnades.orca import failure_message


def test_mpi_failure_is_named(tmp_path):
    (tmp_path / "opt.out").write_text("banner\n" * 400 + "Calling Command: mpirun -np 4  orca_util_mpi opt\n  .... aborting the run\n")
    (tmp_path / "opt.err").write_text("sh: 1: mpirun: not found\n")
    start = failure_message(tmp_path / "opt.out")[:300]
    assert "mpirun: not found" in start and "cores to 1" in start


def test_docker_and_other_failures(tmp_path):
    out = tmp_path / "opt.out"
    assert "no output was written" in failure_message(out)
    out.write_text("banner\nUNRECOGNIZED KEYWORD: FOO\n-----\n")
    assert "UNRECOGNIZED KEYWORD: FOO" in failure_message(out)[:300]
    (tmp_path / "opt.err").write_text("Cannot connect to the Docker daemon at unix:///x\n")
    assert "Docker is not running" in failure_message(out)[:300]


@pytest.mark.parametrize("stop, installed, surface, ok", [
    ("OpenCOSMO-RS", False, "#COSMO_corrected", True),
    ("OpenCOSMO-RS", False, "#COSMO", False),  # incomplete σ-surface
    ("OpenCOSMO-RS", True, "#COSMO_corrected", False),  # openCOSMORS is there but failed
    ("SCF", False, "#COSMO_corrected", False),  # e.g. a σ-surface left by an earlier run
])
def test_missing_opencosmors_is_accepted(tmp_path, monkeypatch, stop, installed, surface, ok):
    def run(*a, **k):
        (tmp_path / "c.out").write_text(f"ORCA finished by error termination in {stop}\n")
        (tmp_path / "c.solute.orcacosmo").write_text(surface)
        raise orca.OrcaError("stopped")

    monkeypatch.setattr(orca, "_run", run)
    if installed:
        (tmp_path / "openCOSMORS").touch()
    args = Settings(home=tmp_path, orca_home=tmp_path), None, tmp_path, "c"
    if ok:
        assert orca.cosmors_orcacosmo(*args, log=lambda s: None).name == "c.solute.orcacosmo"
    else:
        with pytest.raises(orca.OrcaError):
            orca.cosmors_orcacosmo(*args, log=lambda s: None)


def test_mac_mpi_library_is_shared(tmp_path, monkeypatch):
    for f in ("bin/mpirun", "lib/libmpi.dylib"):
        (tmp_path / f).parent.mkdir(exist_ok=True)
        (tmp_path / f).touch(mode=0o755)
    monkeypatch.setattr(orca.platform, "system", lambda: "Darwin")
    monkeypatch.setenv("OPI_MPI", str(tmp_path))
    monkeypatch.setenv("OPI_ORCA", "")  # restored after the test
    monkeypatch.setenv("OMPI_MCA_mca_base_env_list", "")
    del os.environ["OMPI_MCA_mca_base_env_list"]
    orca.configure_environment(Settings(home=tmp_path, orca_home=tmp_path, orca_mode="native"))
    assert os.environ["OMPI_MCA_mca_base_env_list"] == f"DYLD_LIBRARY_PATH={tmp_path / 'lib'}"


def test_open_mpi_without_fortran_is_named(tmp_path):
    (tmp_path / "c.out").write_text("Calling Command: mpirun -np 4  orca_leanscf_mpi c\n")
    (tmp_path / "c.err").write_text("[Mac:1] *** An error occurred in MPI_Type_match_size\n")
    assert "without Fortran support" in failure_message(tmp_path / "c.out")[:300]
