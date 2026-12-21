"""Benchmark of the eutectic (binary solid–liquid equilibrium) predictions against measured phase diagrams.

    .venv/bin/python -m benchmarks.eutectics harvest   # ThermoML liquidus/eutectic data → data/sle_thermoml.csv
    .venv/bin/python -m benchmarks.eutectics predict   # predicted liquidus T for every point + eutectic per system
    .venv/bin/python -m benchmarks.eutectics report    # statistics, figures, EUTECTICS.md

Measured data come from the NIST/TRC ThermoML Archive (see benchmarks/sle.py) and, optionally, from
``data/sle_literature.csv``: hand-transcribed tables from papers that ThermoML does not hold (same
columns as ``sle_thermoml.csv``; ``crystal`` names the component that crystallises at a liquidus point,
``kind`` is ``liquidus`` or ``eutectic``, ``x_A`` is the mole fraction of A = the alphabetically first
component). Predictions use exactly what the app's eutectic tab uses: ``EutecticSolver`` with the library
σ-surfaces and fusion data (choline chloride: the preset hypothetical fusion data).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from benchmarks import sle
from benchmarks import thermoml as TM
from benchmarks.accuracy import SALTS, _key, _lib, mapping_table, solutes

HERE = Path(__file__).parent
DATA = HERE / "data"
FIG = HERE / "figures"
RAW = DATA / "sle_thermoml.csv"
LIT = DATA / "sle_literature.csv"
PRED = DATA / "sle_predictions.csv"
EUT = DATA / "sle_eutectics.csv"
COLS = ["doi", "A", "B", "x_A", "T_exp", "u_T", "kind", "crystal", "dataset"]
IONIC = {"choline chloride", "betaine"}
DILUTE = 0.1  # crystallising component below this mole fraction: a solubility point, liquidus nearly flat


# --------------------------------------------------------------------------- harvest
def cmd_harvest():
    lib = _lib()
    table = mapping_table(lib)

    def mapping(c):
        return table.get(TM.first_block(c.inchikey)) if c is not None else None

    keys = dict(solutes(lib))
    keys.update({s: _key(smi) for s, (smi, _) in SALTS.items()})
    dois: set[str] = set()
    for name, key in keys.items():
        try:
            found = TM.search_dois(key)
        except Exception as exc:  # noqa: BLE001
            print(f"  search failed for {name}: {exc}")
            continue
        dois |= set(found)
    rows, skipped, missing = [], {}, {}
    for doi in sorted(dois):
        try:
            r, s = sle.parse(TM.fetch(doi), mapping)
        except Exception as exc:  # noqa: BLE001
            print(f"  {doi}: {exc}")
            continue
        rows += r
        for k, v in s.items():
            if k.startswith("missing: "):
                missing.setdefault(k[9:], set()).add(doi)
            else:
                skipped[k] = skipped.get(k, 0) + v
    df = pd.DataFrame(rows, columns=COLS).drop_duplicates(["A", "B", "x_A", "T_exp", "kind"])
    DATA.mkdir(exist_ok=True)
    df.to_csv(RAW, index=False)
    top = sorted(missing.items(), key=lambda kv: -len(kv[1]))[:15]
    info = {"records": len(dois), "skipped": skipped, "missing_components": {k: len(v) for k, v in top}}
    (DATA / "sle_harvest_info.json").write_text(json.dumps(info, indent=1))
    print(f"{len(df)} points from {df.doi.nunique()} papers ({len(dois)} ThermoML records); skipped {skipped}")
    print(df.groupby(["A", "B", "kind"]).agg(points=("T_exp", "size"), papers=("doi", "nunique")).to_string())


def load_measured() -> pd.DataFrame:
    """Measured points of systems whose components all have fusion data. A component kept in the library
    only as a solvent (acetic acid: no fusion data, so it is not a benchmark solute) cannot enter the eutectic
    solver; its systems are solubility data of the other component and are scored in REPORT.md instead."""
    parts = [pd.read_csv(RAW).assign(source="ThermoML")]
    if LIT.exists():
        lit = pd.read_csv(LIT, comment="#")
        if len(lit):
            parts.append(lit.assign(source="literature"))
    df = pd.concat(parts, ignore_index=True)
    lib = _lib()
    no_fus = {c for c in set(df.A) | set(df.B)
              if c not in SALTS and not (lib.has(c) and lib.get(c).dh_fus and lib.get(c).t_fus)}
    df = df[~(df.A.isin(no_fus) | df.B.isin(no_fus))]
    # a liquidus point at which the crystallising component is absent (a pure-component melting point filed
    # under the other solid) is not a measurement of this mixture
    absent = (df.kind == "liquidus") & (((df.crystal == df.A) & (df.x_A == 0)) | ((df.crystal == df.B) & (df.x_A == 1)))
    return df[~absent].reset_index(drop=True)


# --------------------------------------------------------------------------- predict
def category(a: str, b: str) -> str:
    if IONIC & {a, b}:
        return "ionic HBA (ChCl, betaine)"
    if "water" in (a, b):
        return "aqueous"
    return "non-ionic"


def cmd_predict(parameterization="openCOSMORS24a", pred_path: Path = PRED, eut_path: Path = EUT):
    from osnades.eutectic import EutecticSolver, _t_from_lna, resolve_component
    from osnades.thermo import Engine, SolventSystem

    lib = _lib()
    eng = Engine(lib, parameterization)
    df = load_measured()
    out, eut = [], []
    t0 = time.time()
    for (a, b), g in df.groupby(["A", "B"]):
        A, B = resolve_component(a, lib), resolve_component(b, lib)
        sol = EutecticSolver(eng, A, B)
        T_lo = max(100.0, 0.3 * min(A.t_fus, B.t_fus))
        for i, r in g.iterrows():
            rec = {"idx": i, "T_pred": np.nan, "T_ideal": np.nan, "note": ""}
            if r["kind"] == "liquidus" and np.isfinite(r["x_A"]):
                which = 0 if r["crystal"] == a else 1
                T, note, bound = sol.liquidus(float(r["x_A"]), which, T_lo)
                lna = sol.ln_a_ideal(float(r["x_A"]), which)
                rec.update(T_pred=T, T_ideal=_t_from_lna(lna, (A, B)[which]),
                           note=f"below {bound:.0f} K" if note == "below" else note)
                x_c = r["x_A"] if which == 0 else 1 - r["x_A"]
                rec["region"] = "dilute" if x_c < DILUTE else "concentrated"
                if x_c < DILUTE and r["crystal"] not in IONIC:
                    other = b if which == 0 else a
                    s = eng.solubility(r["crystal"], SolventSystem(other, {other: 1.0}), float(r["T_exp"]))
                    rec.update(x_cryst=x_c, x_cryst_pred=s.x, x_cryst_ideal=s.x_ideal)
            out.append(rec)
        pdg = sol.solve(n=41, T_lo=T_lo)
        meas = g[g["kind"] == "eutectic"]
        eut.append({"A": a, "B": b, "category": category(a, b), "x_A_e_pred": pdg.x_e, "T_e_pred": pdg.T_e,
                    "T_e_upper": pdg.T_e_upper, "x_A_e_ideal": pdg.x_e_ideal, "T_e_ideal": pdg.T_e_ideal,
                    "T_e_exp": meas["T_exp"].median() if len(meas) else np.nan,
                    "T_e_exp_values": "; ".join(f"{t:.1f} ({d})" for t, d in zip(meas["T_exp"], meas["doi"])),
                    "x_A_e_exp": meas["x_A"].dropna().median() if meas["x_A"].notna().any() else np.nan,
                    "T_min_liquidus_exp": g.loc[g.kind == "liquidus", "T_exp"].min(),
                    "notes": " | ".join(pdg.notes),
                    "curve": json.dumps({"x": pdg.data.x_A.round(5).tolist(),
                                         "TA": pdg.data.T_A.round(3).tolist(), "TB": pdg.data.T_B.round(3).tolist(),
                                         "IA": pdg.data.T_ideal_A.round(3).tolist(),
                                         "IB": pdg.data.T_ideal_B.round(3).tolist()})})
        print(f"  {a} + {b}: {len(g)} points ({time.time() - t0:.0f} s)", flush=True)
    p = pd.DataFrame(out).set_index("idx")
    res = df.join(p)
    res["category"] = [category(a, b) for a, b in zip(res.A, res.B)]
    res.to_csv(pred_path, index=False)
    pd.DataFrame(eut).to_csv(eut_path, index=False)
    print(f"predicted {len(res)} points, {len(eut)} systems in {time.time() - t0:.0f} s")


# --------------------------------------------------------------------------- report
def _stats(g: pd.DataFrame) -> dict:
    e, ei = g["T_pred"] - g["T_exp"], g["T_ideal"] - g["T_exp"]
    return {"points": len(g), "papers": g.doi.nunique(), "AAD_K": e.abs().mean(), "bias_K": e.mean(),
            "within_10K": (e.abs() <= 10).mean(), "AAD_ideal_K": ei.abs().mean(),
            "better_than_ideal": (e.abs() < ei.abs()).mean()}


def figures(liq: pd.DataFrame, eut: pd.DataFrame, meas: pd.DataFrame) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    FIG.mkdir(exist_ok=True)
    systems = list(eut.itertuples())
    n = len(systems)
    cols = 3
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 3.4 * rows), squeeze=False)
    for ax, s in zip(axes.flat, systems):
        c = json.loads(s.curve)
        x = np.array(c["x"])
        for key, ls, col, lab in [("TA", "-", "#1f5fa8", f"{s.A} crystallises"), ("TB", "-", "#c0392b", f"{s.B} crystallises"),
                                  ("IA", ":", "#1f5fa8", None), ("IB", ":", "#c0392b", None)]:
            ax.plot(x, np.array(c[key], float), ls, color=col, lw=1.4 if ls == "-" else 1.0, label=lab)
        g = meas[(meas.A == s.A) & (meas.B == s.B)]
        for cr, col, mk in [(s.A, "#1f5fa8", "o"), (s.B, "#c0392b", "s")]:
            h = g[g.crystal == cr]
            ax.plot(h.x_A, h.T_exp, mk, mfc="none", color=col, ms=5)
        if np.isfinite(s.T_e_exp):
            ax.axhline(s.T_e_exp, color="0.4", lw=0.8, ls="--")
        ax.set_title(f"{s.A} + {s.B}", fontsize=9)
        ax.set_xlabel(f"x ({s.A})", fontsize=8)
        ax.set_ylabel("T / K", fontsize=8)
        curves = np.array(c["TA"] + c["TB"], float)
        vals = np.concatenate([curves, g.T_exp.to_numpy(float), [s.T_e_exp, s.T_e_pred]])
        vals = vals[np.isfinite(vals)]
        if len(vals):
            ax.set_ylim(max(vals.min() - 20, 100), vals.max() + 10)
        ax.tick_params(labelsize=7)
        ax.legend(fontsize=6, loc="best")
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    fig.suptitle("Measured liquidus (symbols), openCOSMO-RS (solid), ideal (dotted), measured eutectic (dashed)",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / "sle_diagrams.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    for cat, col in [("ionic HBA (ChCl, betaine)", "#c0392b"), ("non-ionic", "#1f5fa8"), ("aqueous", "#27ae60")]:
        h = liq[liq.category == cat]
        ax.plot(h.T_exp, h.T_pred, "o", ms=4, alpha=0.8, color=col, label=cat)
    lim = [liq[["T_exp", "T_pred"]].min().min() - 10, liq[["T_exp", "T_pred"]].max().max() + 10]
    ax.plot(lim, lim, "k-", lw=0.8)
    for d in (10, -10):
        ax.plot(lim, [lim[0] + d, lim[1] + d], "k:", lw=0.6)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("measured liquidus T / K")
    ax.set_ylabel("predicted liquidus T / K")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "sle_parity.png", dpi=130)
    plt.close(fig)
    return ["sle_diagrams.png", "sle_parity.png"]


def _type_v(liq_all: pd.DataFrame) -> str:
    """Headline bullet for the hand-transcribed (literature) phase diagrams: type V mixtures."""
    lit = liq_all[(liq_all.source == "literature") & (liq_all.category != "ionic HBA (ChCl, betaine)")]
    if not len(lit):
        return ""
    e, ei = lit.T_pred - lit.T_exp, lit.T_ideal - lit.T_exp
    per = (pd.DataFrame({"sys": lit.A + " + " + lit.B, "e": e.abs(), "ei": ei.abs()})
           .groupby("sys").agg(n=("e", "size"), aad=("e", "mean"), ideal=("ei", "mean")))
    parts = ", ".join(f"{k} {r.aad:.1f} K (ideal {r.ideal:.1f}, {int(r.n)} point{'s' if r.n > 1 else ''})" for k, r in per.iterrows())
    return (f"* **Type V (non-ionic) mixtures from the literature: {len(lit)} liquidus points of thymol, menthol, "
            f"fatty acids, coumarin, lidocaine, trioctylphosphine oxide and drugs, {np.isfinite(lit.T_pred).sum()} predicted; mean absolute error "
            f"{e.abs().mean():.1f} K (bias {e.mean():+.1f} K), ideal solution {ei.abs().mean():.1f} K.** By system: "
            f"{parts}.")


def cmd_report():
    res = pd.read_csv(PRED)
    eut = pd.read_csv(EUT)
    info = json.loads((DATA / "sle_harvest_info.json").read_text())
    liq_all = res[res.kind == "liquidus"]
    liq = liq_all[np.isfinite(liq_all.T_pred)].copy()
    below = liq_all[liq_all.note.fillna("").str.startswith("below")]
    failed = liq_all[~np.isfinite(liq_all.T_pred) & ~liq_all.index.isin(below.index)]
    figs = figures(liq, eut, liq_all)
    conc = liq[liq.region == "concentrated"]
    dil = liq_all[(liq_all.region == "dilute") & np.isfinite(liq_all.get("x_cryst_pred", np.nan))].copy()
    dil["err_x"] = np.log10(dil.x_cryst_pred / dil.x_cryst)
    dil["err_x_ideal"] = np.log10(dil.x_cryst_ideal / dil.x_cryst)
    S = _stats(conc[conc.category != "ionic HBA (ChCl, betaine)"])
    by_cat = pd.DataFrame({c: _stats(g) for c, g in conc.groupby("category")}).T
    by_sys = liq.groupby(["A", "B", "region"]).apply(lambda g: pd.Series(_stats(g)), include_groups=False)
    by_sys["crystals"] = liq.groupby(["A", "B", "region"]).crystal.agg(lambda s: ", ".join(sorted(set(s))))
    by_sys.to_csv(DATA / "sle_stats_by_system.csv")
    ion = liq_all[liq_all.category == "ionic HBA (ChCl, betaine)"]
    ion_below = ion.note.fillna("").str.extract(r"^below (\d+)", expand=False).astype(float)
    n_demix = int(ion.note.fillna("").str.contains("demixing").sum())
    io = ion[np.isfinite(ion.T_pred) & (ion.crystal != "choline chloride")]
    ion_other = (io.T_pred - io.T_exp).abs()

    def f(v, d=1):
        return "–" if not np.isfinite(v) else f"{v:.{d}f}"

    L = ["# Eutectic (solid–liquid equilibrium) benchmark\n",
         "Predicted liquidus temperatures of binary mixtures compared with measured phase diagrams. "
         "Generated by `.venv/bin/python -m benchmarks.eutectics all`; predictions use the same solver, "
         "σ-surfaces and fusion data as the app's eutectic tab (openCOSMORS24a, ideal solid phases).\n",
         "## Headline\n",
         f"* **{len(liq_all)} measured liquidus points** and {int((res.kind == 'eutectic').sum())} eutectic "
         f"temperatures from **{res.doi.nunique()} papers**, {res.groupby(['A', 'B']).ngroups} binary systems "
         f"({res[res.source == 'ThermoML'].doi.nunique()} papers from ThermoML"
         + (f", {res[res.source == 'literature'].doi.nunique()} hand-transcribed" if (res.source == "literature").any() else "")
         + ").",
         f"* **Choline chloride mixtures (ionic HBA): {len(ion)} liquidus points, {int(np.isfinite(ion.T_pred).sum())} "
         f"predicted inside the solver's range; {int(ion_below.notna().sum())} others are predicted more than "
         f"{(ion.T_exp - ion_below).min():.0f} K too low"
         + (f" and {n_demix} to demix into two liquids" if n_demix else "")
         + "**. Where the other component crystallises the predictions inside the range are closer (mean error "
         f"{ion_other.mean():.0f} K on {len(ion_other)} points, e.g. lidocaine + ChCl), "
         "but no predicted ChCl eutectic lies within 100 K of the measured one. COSMO-RS with the salt "
         "split into ions over-stabilises these liquids: the app's ChCl eutectics show that a mixture is deep, "
         "not at what temperature it freezes.",
         f"* Non-ionic and aqueous mixtures in the eutectic region (crystallising component ≥ {DILUTE:g} mole "
         f"fraction): **{S['points']} points**, mean absolute error **{S['AAD_K']:.1f} K** (bias {S['bias_K']:+.1f} K), "
         f"{S['within_10K']:.0%} within 10 K; ideal solution {S['AAD_ideal_K']:.1f} K.",
         _type_v(liq_all),
         (f"* Dilute points (a solid below {DILUTE:g} mole fraction, i.e. solubility data): {len(dil)} points; the "
          "liquidus is so flat there that temperature errors look large (mean "
          f"{(dil.T_pred - dil.T_exp).abs().mean():.0f} K where predicted), so they are scored as solubility: "
          f"mean |log₁₀ x_pred/x_exp| = {dil.err_x.abs().mean():.2f} (factor {10 ** dil.err_x.abs().mean():.1f}), "
          f"ideal {dil.err_x_ideal.abs().mean():.2f}." if len(dil) else ""),
         (f"* {len(failed)} point{'s' if len(failed) != 1 else ''} had no prediction ({', '.join(sorted(set(failed.note.fillna('').replace('', 'no root'))))})."
          if len(failed) else ""),
         "",
         f"## Eutectic region by type of mixture (crystallising component ≥ {DILUTE:g})\n",
         "| type | points | papers | MAE / K | bias / K | within 10 K | ideal MAE / K | better than ideal |",
         "|---|---:|---:|---:|---:|---:|---:|---:|",
         *[f"| {c} | {int(r.points)} | {int(r.papers)} | {r.AAD_K:.1f} | {r.bias_K:+.1f} | {r.within_10K:.0%} | "
           f"{r.AAD_ideal_K:.1f} | {r.better_than_ideal:.0%} |" for c, r in by_cat.iterrows()],
         f"| ionic HBA, predicted below range | {int((~np.isfinite(ion.T_pred)).sum())} | {ion.doi.nunique()} | "
         "> 80 | < −80 | 0% | – | 0% |",
         "",
         "## By system\n",
         "Points predicted inside the solver's range only.\n",
         "| system | region | crystallising | points | MAE / K | bias / K | ideal MAE / K |",
         "|---|---|---|---:|---:|---:|---:|",
         *[f"| {a} + {b} | {reg} | {r.crystals} | {int(r.points)} | {r.AAD_K:.1f} | {r.bias_K:+.1f} | {r.AAD_ideal_K:.1f} |"
           for (a, b, reg), r in by_sys.sort_values("AAD_K").iterrows()],
         "",
         "## Points predicted below the solver's range\n",
         "openCOSMO-RS finds the mixture still liquid at the lowest temperature the solver checks (or does "
         "not converge below it), so the predicted liquidus lies below that bound and the error is at least "
         "the difference shown. Apart from two dilute paracetamol points, these are all choline chloride "
         "mixtures.\n",
         "| system | x_A | crystallising | measured T / K | ideal T / K | predicted T / K | error at least / K | source |",
         "|---|---:|---|---:|---:|---:|---:|---|",
         *[f"| {r.A} + {r.B} | {r.x_A:.3f} | {r.crystal} | {r.T_exp:.1f} | {f(r.T_ideal)} | < {r.note.split()[1]} | "
           f"−{r.T_exp - float(r.note.split()[1]):.0f} | {r.doi} |" for r in below.sort_values(["A", "B", "x_A"]).itertuples()],
         "",
         "## Eutectic points\n",
         "Measured eutectic temperatures (ThermoML \"Eutectic temperature\" records; several values = several papers) "
         "against the predicted eutectic of the full diagram. Where no eutectic was reported, the lowest measured "
         "liquidus temperature is an upper bound of the true eutectic.\n",
         "| system | measured T_e / K | lowest measured liquidus / K | predicted T_e / K (x_A) | ideal T_e / K (x_A) |",
         "|---|---|---:|---:|---:|",
         *[f"| {r.A} + {r.B} | {r.T_e_exp_values if isinstance(r.T_e_exp_values, str) and r.T_e_exp_values else '–'} | "
           f"{f(r.T_min_liquidus_exp)} | "
           + (f"{f(r.T_e_pred)} ({f(r.x_A_e_pred, 2)})" if np.isfinite(r.T_e_pred)
              else (f"< {f(r.T_e_upper, 0)}" if np.isfinite(r.T_e_upper) else "none found"))
           + f" | {f(r.T_e_ideal)} ({f(r.x_A_e_ideal, 2)}) |" for r in eut.itertuples()],
         "",
         f"![phase diagrams](figures/{figs[0]})\n",
         f"![parity](figures/{figs[1]})\n",
         "## Caveats\n",
         "* **Choline chloride's fusion data are not measured** (it decomposes before melting): the preset "
         "ΔH_fus = 4.3 kJ/mol and T_m = 597 K were fitted to eutectic data (Fernandez et al. 2017, Pontes et al. "
         "2017). Points where choline chloride crystallises therefore test the fit as much as the model; points "
         "where the partner crystallises are an independent test.",
         "* **Choline chloride as one ion pair does not help** (tested December 2026). Choline chloride was "
         "computed as a single neutral ion pair (Cl⁻ hydrogen-bonded to the OH, after GFN2-xTB optimisation; "
         "two other Cl⁻ positions were 4 and 13 kJ/mol higher and gave the same result) with the same fusion "
         "data, and scored on the same 19 ChCl liquidus points: 2 points were predicted in range (urea-rich side, "
         "11 and 26 K too low) instead of 1, and the other 17 were still predicted below 100–122 K, i.e. "
         "106–229 K too low. Because the error is as large where urea or ethylene glycol crystallises (points "
         "that do not depend on ChCl's fusion data), the cause is the model's interaction energies, not the "
         "split-ion treatment or the fitted fusion data. The ideal solution remains the better estimate for ChCl "
         "freezing temperatures.",
         "* **No openCOSMO-RS 24a parameter fixes it either** (tested December 2026). Each activity-coefficient "
         "parameter was scaled over a range that keeps the solubility benchmark usable — hydrogen-bond strength "
         "`hb_c` ×0.4–0.8, hydrogen-bond threshold `hb_sigma_thresh` ×1.2–1.4, misfit `mf_alpha` ×0.6–1.5, "
         "contact area `a_eff` ×0.8–1.25, combinatorial `comb_sg_a_std` ×0.5 — and the 19 ChCl points were "
         "solved again: at most 3 came into range and the median stayed 120–140 K too low. Even hydrogen bonds "
         "at 40 % strength leave the error, so it is not simply too-strong chloride hydrogen bonds; the "
         "salt is over-stabilised in a way the contact model's global parameters cannot correct. "
         "Script and numbers: benchmarks/REFIT.md.",
         "* Betaine's ΔH_fus is a group-contribution estimate (see the library entry).",
         "* Mixtures that do not crystallise (glass formers such as ChCl + glycerol or ethylene glycol on the "
         "HBD-rich side) are not in the data; only measured liquidus points are compared.",
         "* **Coverage:** ThermoML holds few NADES phase diagrams. The type V (non-ionic) systems the app is often "
         "used for are published in journals ThermoML does not index, so their numerical tables were transcribed "
         "by hand into `benchmarks/data/sle_literature.csv` (December 2026): thymol + menthol (Abranches et al., "
         "Chem. Commun. 2019; Alhadid et al., Cryst. Growth Des. 2021), thymol and menthol + decanoic acid "
         "(Martins et al., ACS Sustainable Chem. Eng. 2018), thymol + aspirin, ibuprofen, ketoprofen and "
         "paracetamol (Martins et al., Eur. J. Pharm. Sci. 2021) and one salicylic acid + menthol point. Values "
         "read off figures were not used. Thymol + menthol forms 1:3 and 3:2 cocrystals (Alhadid et al.), which "
         "the model does not know, so Alhadid's points with x_thymol 0.33–0.75 are left out; Abranches' points "
         "there are kept as published (thymol assigned as the solid). Betaine systems are still missing.",
         "* Most frequent components that would add ThermoML data sets if added to the library: "
         + ", ".join(f"{k} ({v})" for k, v in list(info.get("missing_components", {}).items())[:10]) + ".",
         ""]
    (HERE / "EUTECTICS.md").write_text("\n".join(x for x in L if x is not None) + "\n")
    print(by_cat.to_string())
    print(by_sys.to_string())
    print(eut[["A", "B", "T_e_exp", "T_min_liquidus_exp", "T_e_pred", "x_A_e_pred", "T_e_upper", "T_e_ideal"]].to_string())
    print(f"report: {HERE / 'EUTECTICS.md'}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    if cmd in ("harvest", "all"):
        cmd_harvest()
    if cmd in ("predict", "all"):
        cmd_predict()
    if cmd in ("report", "all"):
        cmd_report()
