"""Setup page: opens on the first start, goes through its steps in order, and never needs ORCA to be bundled."""
import threading
import time
from pathlib import Path

import pytest

from osnades import config, diagnose
from osnades.config import Settings, load_settings
from osnades.jobs import JobManager
from osnades.library import Library
from osnades.thermo import STARTER_SPECIES, benchmark_species, preset_systems, recipe_args

ROOT = Path(__file__).resolve().parent.parent


def fake_orca(folder: Path) -> Path:
    folder.mkdir(parents=True)
    for name in ("orca", "orca_2json", "otool_xtb"):
        (folder / name).write_text("#!/bin/sh\necho 'xtb version 6.7.1'\n")
        (folder / name).chmod(0o755)
    return folder


@pytest.fixture
def clean(tmp_path, monkeypatch):
    """A new user: empty home and data folders, and no ORCA in the environment or on PATH."""
    for v in ("OSNADES_ORCA_HOME", "ORCA_HOME", "OSNADES_ORCA_MODE", "OSNADES_NCORES", "OSNADES_DEMO", "XTBEXE", "OPI_MPI"):
        monkeypatch.delenv(v, raising=False)
    home = tmp_path / "me"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("PATH", "/usr/bin:/bin")
    monkeypatch.setenv("OSNADES_HOME", str(tmp_path / "data"))
    return home


def test_find_orca(clean, monkeypatch):
    reader = clean / "bin"  # the Linux screen reader is also called orca
    reader.mkdir()
    (reader / "orca").write_text("#!/bin/sh\n")
    (reader / "orca").chmod(0o755)
    monkeypatch.setenv("PATH", f"{reader}:/usr/bin:/bin")
    assert reader not in config.find_orca()
    old, new = fake_orca(clean / "orca_6_1_0"), fake_orca(clean / "Apps" / "orca_6_1_1")
    found = config.find_orca()
    assert old in found and new in found and reader not in found
    monkeypatch.setenv("ORCA_HOME", str(new))
    assert config.find_orca()[0] == new


def test_setup_state_is_saved(clean):
    s = Settings(orca_home=clean / "orca", ncores=2, orca_terms=True)
    s.orca_tested = s.backend_id
    s.save()
    again = load_settings()
    assert again.orca_terms is True and again.orca_tested == again.backend_id
    again.ncores = 1
    assert again.orca_tested != again.backend_id  # changed settings have to be tested again


def test_recipes_cover_every_set():
    names = {*STARTER_SPECIES, *(c for y in preset_systems() for c in y.species)}
    assert names <= set(benchmark_species()) and len(benchmark_species()) == 76
    kw = recipe_args("paracetamol")
    assert kw["smiles"] and kw["dh_fus"] and kw["lookup_fusion"] is False


def test_cancel_queued_keeps_the_running_job():
    jobs, go, ran = JobManager(), threading.Event(), []

    def work(name, log):
        go.wait(10)
        ran.append(name)

    first, second = jobs.submit("a", work, "a"), jobs.submit("b", work, "b")
    while first.status == "queued":
        time.sleep(0.01)
    assert jobs.cancel_queued() == 1
    third = jobs.submit("c", work, "c")
    go.set()
    while third.status in ("queued", "running"):
        time.sleep(0.01)
    assert (first.status, second.status, third.status) == ("done", "cancelled", "done") and ran == ["a", "c"]


def app():
    from streamlit.testing.v1 import AppTest

    return AppTest.from_file(str(ROOT / "osnades" / "app.py"), default_timeout=120).run()


def keys(at) -> set:
    return {b.key for b in at.button}


def test_setup_page(clean, monkeypatch):
    pytest.importorskip("streamlit")
    monkeypatch.setattr(config, "find_orca", lambda: [])  # an ORCA installed on this computer must not matter
    at = app()
    assert not at.exception, at.exception
    assert at.radio(key="nav").value == "Setup"
    assert not at.checkbox(key="su_terms").value and "su_test" not in keys(at) and "su_go" not in keys(at)

    folder = fake_orca(clean / "orca_6_1_1")
    monkeypatch.setattr(config, "find_orca", lambda: [folder])
    at.checkbox(key="su_terms").check().run()
    assert not at.exception, at.exception
    assert load_settings().orca_terms and "su_test" not in keys(at)
    at.selectbox(key="su_home").set_value(str(folder))
    (folder / "orca").rename(folder / "moved")
    next(b for b in at.button if b.label == "Save and check").click().run()
    assert any("no program `orca`" in e.value for e in at.error) and "su_test" not in keys(at)
    (folder / "moved").rename(folder / "orca")
    at.number_input(key="su_cores").set_value(4)
    next(b for b in at.button if b.label == "Save and check").click().run()
    assert not at.exception, at.exception
    assert "su_one" in keys(at) and "su_test" not in keys(at)  # no Open MPI here: offer one core
    at.button(key="su_one").click().run()
    assert not at.exception, at.exception
    assert load_settings().ncores == 1 and at.number_input(key="su_cores").value == 1 and "su_test" in keys(at)

    monkeypatch.setattr(diagnose, "run_tests", lambda s: [diagnose.Check("Test 1", False, "no licence to compute")])
    at.button(key="su_test").click().run()
    assert "su_go" not in keys(at) and any("no licence to compute" in m.value for m in at.markdown)
    monkeypatch.setattr(diagnose, "run_tests", lambda s: [diagnose.Check("Test 1", True, "fine")])
    at.button(key="su_test").click().run()
    assert not at.exception, at.exception
    assert at.button(key="su_go").label == f"Compute {len(STARTER_SPECIES)} molecules"

    computed, go = [], threading.Event()

    def compute(self, name, log=print, **kw):
        go.wait(20)
        computed.append(name)

    monkeypatch.setattr(Library, "compute", compute)
    at.button(key="su_go").click().run()
    assert not at.exception, at.exception
    assert at.button(key="su_go").disabled and "su_stop" in keys(at)  # no second click while it runs
    go.set()
    for _ in range(200):
        if len(computed) == len(STARTER_SPECIES):
            break
        time.sleep(0.05)
    assert computed == list(STARTER_SPECIES)


def test_not_in_the_demo(clean, monkeypatch):
    pytest.importorskip("streamlit")
    monkeypatch.setenv("OSNADES_DEMO", "1")
    at = app()
    assert not at.exception, at.exception
    assert "Setup" not in at.radio(key="nav").options
