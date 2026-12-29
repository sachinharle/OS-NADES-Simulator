"""The online demo (OSNADES_DEMO=1) must never change the shared library."""
import shutil

import pytest

from osnades.config import Settings, read_only
from osnades.library import Library, ReadOnlyLibrary


@pytest.fixture
def demo_lib(tmp_path, monkeypatch):
    home = tmp_path / "data"
    (home / "library").mkdir(parents=True)
    shutil.copy("data/library/index.json", home / "library" / "index.json")
    monkeypatch.setenv("OSNADES_DEMO", "1")
    return Library(Settings(home=home))


def test_read_only_flag(monkeypatch):
    monkeypatch.delenv("OSNADES_DEMO", raising=False)
    assert not read_only()
    monkeypatch.setenv("OSNADES_DEMO", "1")
    assert read_only()


@pytest.mark.parametrize("change", [
    lambda lib: lib.update("ethanol", notes="changed"),
    lambda lib: lib.add_solvent("my ethanol", {"ethanol": 1.0}),
    lambda lib: lib.remove("ethanol"),
    lambda lib: lib.compute("methane", smiles="C"),
    lambda lib: lib.import_orcacosmo("x", []),
])
def test_demo_library_is_read_only(demo_lib, change):
    before = demo_lib.index_path.read_bytes()
    with pytest.raises(ReadOnlyLibrary):
        change(demo_lib)
    assert demo_lib.index_path.read_bytes() == before
    assert demo_lib.has("ethanol")


DEMO_CHECK = '''
import sys
from streamlit.testing.v1 import AppTest

at = AppTest.from_file("streamlit_app.py", default_timeout=60)
def shown():
    at.run()
    assert not at.exception, at.exception
    return [m.value for m in at.markdown]

first = shown()
same = shown()
assert same == first, (first, same)          # unchanged files: modules and caches kept
open("osnades/mod.py", "w").write("VALUE = 2\\n")
import os, time
t = time.time_ns() + 10**9
os.utime("osnades/mod.py", ns=(t, t))
after = shown()
assert after[0] == "value 2", after          # changed module is re-imported
assert after[1] != first[1], (first, after)  # and the caches holding its objects are cleared
print("ok")
'''


def test_demo_reloads_changed_modules(tmp_path):
    """Streamlit Cloud updates the files under a running demo: changed osnades modules must be re-imported."""
    import subprocess
    import sys

    pytest.importorskip("threadpoolctl")
    shutil.copy("streamlit_app.py", tmp_path / "streamlit_app.py")
    pkg = tmp_path / "osnades"
    pkg.mkdir()
    (pkg / "__init__.py").write_text("")
    (pkg / "mod.py").write_text("VALUE = 1\n")
    (pkg / "app.py").write_text(
        "import streamlit as st\n"
        "from osnades.mod import VALUE\n\n"
        "@st.cache_resource\n"
        "def token():\n"
        "    return object()\n\n"
        "st.markdown(f'value {VALUE}')\n"
        "st.markdown(f'cache {id(token())}')\n")
    # a separate process with the fake package first on the path, so the real osnades is not touched
    r = subprocess.run([sys.executable, "-c", DEMO_CHECK], cwd=tmp_path, capture_output=True, text=True,
                       env={**__import__("os").environ, "PYTHONPATH": str(tmp_path)}, timeout=120)
    assert r.returncode == 0 and r.stdout.strip().endswith("ok"), r.stdout + r.stderr


def test_orca_data_carry_their_licence_notice():
    """The ORCA licence (clause 3d) requires this notice, with its warranty disclaimer, wherever the data go."""
    import tomllib
    from pathlib import Path

    text = " ".join(Path("data/library/DATA_LICENSE.txt").read_text(encoding="utf-8").split())
    for part in ("Copyright (c)", "End User License Agreement (EULA) for the ORCA software",
                 "NOT covered by the MIT licence", "There is no warranty for SOFTWARE"):
        assert part in text
    project = tomllib.loads(Path("pyproject.toml").read_text(encoding="utf-8"))
    assert "*.txt" in project["tool"]["setuptools"]["package-data"]["osnades._library"]
