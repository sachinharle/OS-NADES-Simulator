"""Entry point of the online demo on Streamlit Community Cloud.

Runs the app read-only on the library in OSNADES_HOME (paused while that is empty): visitors cannot change the
library, and no ORCA jobs are started. Run the full app locally with ``osnades app``.
"""
import os
import runpy
import sys
from pathlib import Path

import streamlit as st
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
os.environ["OSNADES_DEMO"] = "1"
os.environ.setdefault("OSNADES_HOME", str(ROOT / "data"))
# Cloud containers report all of the host's CPUs but allow only one or two, so numpy's maths library
# starts far more threads than it can use, which made calculations several times slower.
# Streamlit has already loaded numpy here, so the limit is set at run time.
threadpool_limits(1)

# Streamlit Cloud pulls new commits into the running server, which reruns this script but keeps the osnades
# modules it has already imported, so app.py (run fresh below) could meet an older osnades.thermo. When any
# module file has changed since the last run, drop them and the caches that hold their objects.
_stamp = tuple(sorted((str(p), p.stat().st_mtime_ns) for p in (ROOT / "osnades").rglob("*.py")))
if getattr(sys, "_osnades_stamp", None) != _stamp:
    for _name in [m for m in sys.modules if m == "osnades" or m.startswith("osnades.")]:
        del sys.modules[_name]
    st.cache_resource.clear()
    st.cache_data.clear()
    sys._osnades_stamp = _stamp
runpy.run_path(str(ROOT / "osnades" / "app.py"), run_name="__main__")
