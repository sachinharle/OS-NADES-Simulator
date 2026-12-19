"""Binary solid–liquid equilibrium (eutectic phase diagram) data from the NIST/TRC ThermoML Archive.

ThermoML stores a liquidus point as the property "Solid-liquid equilibrium temperature" of the
liquid phase, at a given liquid-phase mole (or mass) fraction, with the crystal phase that coexists
with it named by component. A point is kept when

* the data set has exactly two components, both in the library (choline chloride → choline⁺ + Cl⁻),
* exactly one crystal phase is named and it is a pure component (no co-crystal, solid solution or
  "intercomponent compound"),
* the composition is a mole or mass fraction of the liquid phase.

"Eutectic temperature" data sets are kept as well (one row per value, composition if given).
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

from benchmarks.thermoml import NS, _compounds, _num, _t

LIQUIDUS = {"Solid-liquid equilibrium temperature, K", "Temperature, K", "Liquidus temperature, K",
            "Upper temperature of solid-liquid coexistence, K"}
EUTECTIC = {"Eutectic temperature, K"}


def _crystal_phases(ds) -> list[tuple[str, int | None]]:
    out = []
    for ph in ds.findall("t:PhaseID", NS):
        name = _t(ph, "t:ePhase", "") or ""
        if name.startswith("Crystal") or name.startswith("Solid"):
            reg = ph.find("t:RegNum/t:nOrgNum", NS)
            out.append((name, int(reg.text) if reg is not None else None))
    return out


def parse(path: Path, mapping) -> tuple[list[dict], dict]:
    """Liquidus and eutectic points of one ThermoML file. ``mapping(compound) -> (name, M) | None``."""
    root = ET.parse(path).getroot()
    cit = root.find("t:Citation", NS)
    doi = _t(cit, "t:sDOI", path.stem)
    comps = _compounds(root)
    rows, skipped = [], {}

    def skip(why):
        skipped[why] = skipped.get(why, 0) + 1

    for ds in root.findall("t:PureOrMixtureData", NS):
        members = [int(c.text) for c in ds.findall("t:Component/t:RegNum/t:nOrgNum", NS)]
        if len(members) != 2:
            continue
        props = {}
        for pr in ds.findall("t:Property", NS):
            name = _t(pr, ".//t:ePropName", "")
            if name in LIQUIDUS | EUTECTIC:
                props[int(_t(pr, "t:nPropNumber"))] = "eutectic" if name in EUTECTIC else "liquidus"
        if not props:
            continue
        names = {o: mapping(comps.get(o)) for o in members}
        known = [o for o in members if names[o] is not None]
        if not known:
            continue
        if len(known) < 2:
            o = [o for o in members if names[o] is None][0]
            skip("component not in the library")
            c = comps.get(o)
            skip(f"missing: {min(c.names, key=len) if c and c.names else o}")
            continue
        crystals = _crystal_phases(ds)
        kind = next(iter(props.values()))
        crystal = None
        if kind == "liquidus":
            pure = [(n, o) for n, o in crystals if o in members and "compound" not in n.lower()]
            if len(crystals) != 1 or len(pure) != 1:
                skip("crystal phase is not one pure component")
                continue
            crystal = names[pure[0][1]][0]
        # composition: variable or constraint, mole or mass fraction of one component in the liquid
        spec, var = None, {}
        for el, tag in [(c, "t:ConstraintID") for c in ds.findall("t:Constraint", NS)] + \
                       [(v, "t:VariableID") for v in ds.findall("t:Variable", NS)]:
            cid = el.find(tag, NS)
            comp = cid.find(".//t:eComponentComposition", NS)
            if comp is None:
                continue
            reg = cid.find("t:RegNum/t:nOrgNum", NS)
            k = {"Mole fraction": "x", "Mass fraction": "w"}.get(comp.text.strip())
            if k is None or reg is None:
                spec = "bad"
                break
            if tag == "t:ConstraintID":
                spec = (k, int(reg.text), _num(el, "t:nConstraintValue"), None)
            else:
                spec = (k, int(reg.text), None, int(_t(el, "t:nVarNumber")))
        if spec == "bad":
            skip("unsupported composition")
            continue
        if spec is None and kind == "liquidus":
            skip("no composition")
            continue
        a, b = sorted(members, key=lambda o: names[o][0])
        for nv in ds.findall("t:NumValues", NS):
            vals = {int(_t(x, "t:nVarNumber")): float(_t(x, "t:nVarValue")) for x in nv.findall("t:VariableValue", NS)}
            for x in nv.findall("t:PropertyValue", NS):
                pn = int(_t(x, "t:nPropNumber"))
                if pn not in props:
                    continue
                T = float(_t(x, "t:nPropValue"))
                xa = None
                if spec is not None:
                    k, o, fixed, vn = spec
                    v = fixed if vn is None else vals.get(vn)
                    if v is None:
                        continue
                    if k == "w":
                        other = b if o == a else a
                        n1, n2 = v / names[o][1], (1 - v) / names[other][1]
                        v = n1 / (n1 + n2)
                    xa = v if o == a else 1 - v
                rows.append({"doi": doi, "A": names[a][0], "B": names[b][0], "x_A": xa, "T_exp": T,
                             "u_T": _num(x, ".//t:nCombExpandUncertValue"), "kind": props[pn],
                             "crystal": crystal, "dataset": int(_t(ds, "t:nPureOrMixtureDataNumber"))})
    return rows, skipped
