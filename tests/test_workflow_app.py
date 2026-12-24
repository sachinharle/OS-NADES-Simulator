"""NADES workflow page: adding a component by SMILES must select it (no Streamlit widget-state error)."""
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent


def test_add_component_by_smiles(monkeypatch):
    pytest.importorskip("streamlit")
    monkeypatch.delenv("OSNADES_DEMO", raising=False)  # the full app: adding is turned off in the demo
    monkeypatch.setenv("OSNADES_HOME", str(ROOT / "data"))
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "osnades" / "app.py"), default_timeout=120).run()
    at.radio(key="nav").set_value("NADES workflow").run()
    at.session_state["wf"]["step"] = 1
    at.run()
    before = list(at.multiselect(key="wf_comps").value)
    at.text_input(key="wf_new_comp_name").set_value("test polyol").run()
    at.text_input(key="wf_new_comp_smi").set_value("OCC(O)CCO").run()
    at.button(key="wf_new_comp_add").click().run()
    assert not at.exception, at.exception
    assert not at.error, [e.value for e in at.error]
    assert at.multiselect(key="wf_comps").value == [*before, "test polyol"]
    assert at.session_state["wf"]["components"] == [*before, "test polyol"]
