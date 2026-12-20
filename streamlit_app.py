"""Entry point of the online demo on Streamlit Community Cloud.

Runs the app read-only on the bundled library of precomputed σ-surfaces: visitors cannot change the
library, and no ORCA jobs are started. Run the full app locally with ``osnades app``.
"""
import os
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parent
os.environ["OSNADES_DEMO"] = "1"
os.environ.setdefault("OSNADES_HOME", str(ROOT / "data"))
runpy.run_path(str(ROOT / "osnades" / "app.py"), run_name="__main__")
