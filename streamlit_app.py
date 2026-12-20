"""Entry point of the online demo on Streamlit Community Cloud.

Runs the app read-only on the bundled library of precomputed σ-surfaces: visitors cannot change the
library, and no ORCA jobs are started. Run the full app locally with ``osnades app``.
"""
import os
import runpy
from pathlib import Path

from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
os.environ["OSNADES_DEMO"] = "1"
os.environ.setdefault("OSNADES_HOME", str(ROOT / "data"))
# Cloud containers report all of the host's CPUs but allow only one or two, so numpy's maths library
# starts far more threads than it can use, which made calculations several times slower.
# Streamlit has already loaded numpy here, so the limit is set at run time.
threadpool_limits(1)
runpy.run_path(str(ROOT / "osnades" / "app.py"), run_name="__main__")
