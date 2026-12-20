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
