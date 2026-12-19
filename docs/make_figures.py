"""Front-page figure for the README, made with the app's own solver and plotting code
(the second front-page figure is benchmarks/figures/parity.png from the accuracy benchmark).

    .venv/bin/python docs/make_figures.py
"""
from pathlib import Path

from osnades.cli import _lib
from osnades.eutectic import EutecticSolver, matplotlib_png, resolve_component
from osnades.thermo import Engine

OUT = Path(__file__).parent / "figures"
OUT.mkdir(exist_ok=True)
lib = _lib()[1]
eng = Engine(lib, "openCOSMORS24a")

# binary phase diagram of a hydrophobic (type V) eutectic solvent
pd_ = EutecticSolver(eng, resolve_component("thymol", lib), resolve_component("menthol", lib)).solve(n=41)
(OUT / "eutectic_thymol_menthol.png").write_bytes(matplotlib_png(pd_, 298.15))

print("wrote", *sorted(p.name for p in OUT.glob("*.png")))
