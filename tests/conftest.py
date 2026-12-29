"""ORCA data are not part of the repository (ORCA licence), so tests that need σ-surfaces use your own:

* ``OSNADES_TEST_SURFACES``: folder with water, ethanol and paracetamol ``.orcacosmo`` files of the FACCTs tutorial
* ``OSNADES_TEST_HOME``: data folder whose ``library`` holds the preset species

Without them those tests are skipped.
"""
import os
from pathlib import Path

import pytest

SURFACES = Path(os.environ.get("OSNADES_TEST_SURFACES") or Path(__file__).parent / "fixtures")
HOME = Path(os.environ.get("OSNADES_TEST_HOME") or Path(__file__).resolve().parent.parent / "data")

needs_surfaces = pytest.mark.skipif(not (SURFACES / "paracetamol.orcacosmo").is_file(),
                                    reason="needs ORCA surfaces (OSNADES_TEST_SURFACES)")
needs_library = pytest.mark.skipif(not (HOME / "library" / "index.json").is_file(),
                                   reason="needs a computed library (OSNADES_TEST_HOME)")
