"""Installation checks: a missing or broken xTB, ORCA or Open MPI must be named before ORCA is started."""
import os
from pathlib import Path

import pytest

from osnades import diagnose, orca
from osnades.config import Settings

ROOT = Path(__file__).resolve().parent.parent


def program(path: Path, text: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"#!/bin/sh\necho '{text}'\n")
    path.chmod(0o755)
    return path


@pytest.fixture
def native(tmp_path, monkeypatch):
    """A fake native ORCA folder without xTB, and nothing useful on PATH."""
    for v in ("XTBEXE", "OPI_MPI", "OPI_ORCA"):
        monkeypatch.setenv(v, "x")  # restored after the test, also when the code itself changes it
        monkeypatch.delenv(v)
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    home = tmp_path / "orca"
    for name in ("orca", "orca_2json"):
        program(home / name)
    return Settings(home=tmp_path / "data", orca_home=home, orca_mode="native", ncores=1)


def test_find_xtb(native, tmp_path, monkeypatch):
    with pytest.raises(orca.OrcaError, match="xTB not found"):
        orca.find_xtb(native)
    bundled = program(native.orca_home / "otool_xtb", "* xtb version 6.7.1")
    assert orca.find_xtb(native) == bundled
    monkeypatch.setenv("XTBEXE", str(tmp_path / "missing"))
    with pytest.raises(orca.OrcaError, match="unset XTBEXE"):
        orca.find_xtb(native)
    own = program(tmp_path / "xtb")
    monkeypatch.setenv("XTBEXE", str(own))
    assert orca.find_xtb(native) == own
    monkeypatch.setenv("XTBEXE", " ")  # blank: ORCA would stop, so it is removed before a run
    assert orca.find_xtb(native) == bundled
    orca.configure_environment(native)
    assert "XTBEXE" not in os.environ


def test_xtb_is_checked_before_orca_starts(native, tmp_path, monkeypatch):
    monkeypatch.setattr(orca, "_run", lambda *a, **k: pytest.fail("ORCA was started"))
    with pytest.raises(orca.OrcaError, match="xTB not found"):
        orca.xtb_optimize(native, orca.parse_xyz(diagnose.WATER), tmp_path / "w", "opt")


def test_check_orca(native, tmp_path, monkeypatch):
    checks = {c.name: c for c in diagnose.check_orca(native)}
    assert checks["ORCA"].ok and not checks["xTB"].ok and checks["Open MPI"].ok
    program(native.orca_home / "otool_xtb", "* xtb version 6.7.1")
    native.ncores = 4
    checks = {c.name: c for c in diagnose.check_orca(native)}
    assert "6.7.1" in checks["xTB"].detail and not checks["Open MPI"].ok and "--ncores 1" in checks["Open MPI"].fix
    program(tmp_path / "mpi" / "bin" / "mpirun", "mpirun (Open MPI) 4.1.6")
    monkeypatch.setenv("OPI_MPI", str(tmp_path / "mpi"))
    assert diagnose.passed(diagnose.check_orca(native))
    native.orca_home = tmp_path / "nowhere"
    assert not diagnose.passed(diagnose.check_orca(native))


def test_tests_stop_at_the_first_failure(native, monkeypatch):
    def fail(*a, **k):
        raise orca.OrcaError("no")

    monkeypatch.setattr(orca, "single_point_energy", lambda *a, **k: -75.0)
    monkeypatch.setattr(orca, "xtb_optimize", fail)
    assert [c.ok for c in diagnose.run_tests(native)] == [True, False]


def test_dockerfile_is_in_the_package():
    assert (Path(orca.__file__).parent / "docker" / "Dockerfile").is_file()


def test_settings_page_diagnostic(monkeypatch, tmp_path):
    pytest.importorskip("streamlit")
    monkeypatch.delenv("OSNADES_DEMO", raising=False)
    monkeypatch.setenv("OSNADES_HOME", str(ROOT / "data"))
    monkeypatch.setenv("OSNADES_ORCA_HOME", str(tmp_path))  # no ORCA here
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "osnades" / "app.py"), default_timeout=120).run()
    at.radio(key="nav").set_value("Settings").run()
    at.button(key="set_check").click().run()
    assert not at.exception, at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "ORCA binary not found" in text and "test solubility computed" in text
