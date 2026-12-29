"""NADES workflow page: adding a component by SMILES must select it (no Streamlit widget-state error)."""
from pathlib import Path

import pytest

from conftest import HOME, needs_library

ROOT = Path(__file__).resolve().parent.parent


@needs_library
def test_add_component_by_smiles(monkeypatch):
    pytest.importorskip("streamlit")
    monkeypatch.delenv("OSNADES_DEMO", raising=False)  # the full app: adding is turned off in the demo
    monkeypatch.setenv("OSNADES_HOME", str(HOME))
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


@needs_library
@pytest.mark.parametrize("demo, wf_time, te_time, cv_label, cv_fast", [
    ("0", "≈ 70 s", "≈ 30 s", "Compute 27 curves (≈ 75 s)", "Compute 27 curves (≈ 20 s)"),
    ("1", "≈ 2 min", "≈ 60 s", "Compute 11 curves (≈ 70 s)", "Compute 11 curves (≈ 15 s)"),
])
def test_time_estimates(monkeypatch, demo, wf_time, te_time, cv_label, cv_fast):
    """Estimates follow the measured run times (ChCl + glycerol + urea) and allow for the demo's slower server."""
    pytest.importorskip("streamlit")
    monkeypatch.setenv("OSNADES_DEMO", demo)
    monkeypatch.setenv("OSNADES_HOME", str(HOME))
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "osnades" / "app.py"), default_timeout=120).run()
    at.radio(key="nav").set_value("NADES workflow").run()
    at.session_state["wf"].update(step=3, solute="paracetamol", components=["choline chloride", "glycerol", "urea"],
                                  bounds={})
    at.run()
    assert not at.exception, at.exception
    text = [c.value for c in at.caption if "estimated time" in c.value]
    assert len(text) == 1 and "66 compositions" in text[0] and wf_time in text[0], text
    at.radio(key="nav").set_value("NADES designer").run()
    at.radio(key="eu_kind").set_value("3 (ternary)").run()
    assert not at.exception, at.exception
    text = [c.value for c in at.caption if "Estimated time" in c.value]
    assert len(text) == 1 and te_time in text[0], text
    at.radio(key="nav").set_value("Temperature curves").run()
    assert not at.exception, at.exception
    assert at.button(key="cv_go").label == cv_label
    at.radio(key="cv_method").set_value("infinite_dilution").run()
    assert at.button(key="cv_go").label == cv_fast
