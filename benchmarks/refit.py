"""Re-fitting openCOSMO-RS 24a parameters to the ThermoML solubility benchmark (exploratory).

Fitting with the full iterative SLE solve is too slow (~3 min per pass over 2305 points), so the fit uses
the standard shortcut for SLE data: every measurement gives an "experimental" activity coefficient,

    ln γ_exp = ln x_ideal(T) − ln x_exp      (ideal-solid SLE, the same fusion data as Engine.solubility)

and the model's ln γ of the solute is evaluated at the *measured* composition and temperature. Two Newton
steps of the SLE condition ln x + ln γ(x) = ln x_ideal, started at x_exp, give the error of the full solve,

    Δ1 = (ln γ_exp − ln γ_model(x_exp)) / (1 + s),   Δ2 = Δ1 − (Δ1 + ln γ_model(x_exp e^Δ1) − ln γ_exp) / (1 + s),
    log10 x_pred − log10 x_exp ≈ Δ2 / ln 10,

with the slope s = ∂ln γ/∂ln x from a second job at a 2 % higher solute fraction. All points of one solute/solvent
species set go into a single openCOSMO-RS call, and the sets run in parallel.

Final numbers for any parameter set must come from Engine.solubility (see CLAUDE.md), not from here.

    .venv/bin/python -m benchmarks.refit check      # shortcut vs. the benchmark's full predictions
    .venv/bin/python -m benchmarks.refit fit        # fit all solutes → benchmarks/data/refit.json
    .venv/bin/python -m benchmarks.refit cv         # held-out check by solute → benchmarks/data/refit_cv.csv
    .venv/bin/python -m benchmarks.refit predict    # full Engine.solubility benchmark with the fitted values
    .venv/bin/python -m benchmarks.refit eutectics  # eutectic benchmark with the fitted values (not used in the fit)

Name parameters after the command to fit only those, e.g. ``fit comb_sg_a_std``; the outputs then carry their
names (benchmarks/data/refit_comb_sg_a_std.json, ...) so they do not overwrite the five-parameter results.
Add ``eutectics`` to the names (e.g. ``fit eutectics``, ``cv comb_sg_a_std eutectics``) to fit the solubilities
and the measured liquidus points of the non-ionic eutectic systems together (outputs ``refit..._eut``).
A liquidus point is an SLE point of its crystallising component dissolved in the other one at the measured
temperature, so it enters the same shortcut; each (system, crystal) counts like one solute. Choline chloride
and betaine systems are left out. ``check-eutectics`` compares the shortcut with the full eutectic benchmark.
``chcl-scan`` scales one parameter at a time and solves the choline chloride liquidus points again.
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from benchmarks.accuracy import PRED, RAW, _lib, solvent_system, species_per_unit
from osnades.thermo import Engine, ideal_rhs

LN10 = np.log(10.0)
# activity-coefficient parameters of openCOSMO-RS 24a (the solvation-energy tau/eta/omega do not enter ln γ)
NAMES = ["a_eff", "mf_alpha", "hb_c", "hb_sigma_thresh", "comb_sg_a_std"]


def parameterization(values: dict[str, float] | None = None):
    """openCOSMO-RS 24a with some parameters replaced."""
    from opencosmorspy.parameterization import openCOSMORS24a

    par = openCOSMORS24a()
    for k, v in (values or {}).items():
        if not hasattr(par, k):
            raise KeyError(k)
        setattr(par, k, float(v))
    par.name = "24a-refit" if values else "24a"
    return par


def load_points() -> pd.DataFrame:
    """Benchmark points with their COSMO species, composition (species basis) and ln γ_exp."""
    lib = _lib()
    eng = Engine(lib)
    df = pd.read_csv(RAW)
    rows = []
    for i, r in df.iterrows():
        comp = json.loads(r["composition"])
        if abs(species_per_unit(comp, r["solute"]) - 1) > 1e-9:
            raise NotImplementedError("salt-containing solvents are not in the solubility benchmark")
        sysm = solvent_system(comp, r["solute"])
        sp = lib.get(r["solute"])
        rhs = ideal_rhs(float(r["T"]), sp.dh_fus, sp.t_fus, sp.dcp_fus or 0.0)
        x = float(r["x_exp"])
        if rhs >= 0 or not 0 < x < 1:
            continue
        species = (r["solute"], *sysm.species)
        rows.append({"row": i, "doi": r["doi"], "solute": r["solute"], "T": float(r["T"]), "x_exp": x,
                     "species": species,
                     "paths": tuple(str(eng.conformer(s)) for s in species),
                     "X": (x, *((1 - x) * sysm.fractions)),
                     "lng_exp": rhs - np.log(x)})
    return pd.DataFrame(rows)


def load_eutectic_points() -> pd.DataFrame:
    """Measured liquidus points of the non-ionic eutectic benchmark as SLE points of the crystallising
    component; ``solute`` labels the group, "<crystal> from <other>"."""
    from benchmarks import eutectics as E

    lib = _lib()
    eng = Engine(lib)
    df = E.load_measured()
    df = df[(df.kind == "liquidus") & df.x_A.notna()]
    rows = []
    for i, r in df.iterrows():
        if E.IONIC & {r.A, r.B}:
            continue
        c = r.crystal
        o = r.B if c == r.A else r.A
        x = float(r.x_A) if c == r.A else 1 - float(r.x_A)
        sp = lib.get(c)
        rhs = ideal_rhs(float(r.T_exp), sp.dh_fus, sp.t_fus, sp.dcp_fus or 0.0)
        if rhs >= 0 or not 0 < x < 1:
            continue
        rows.append({"row": i, "doi": r.doi, "solute": f"{c} from {o}", "T": float(r.T_exp), "x_exp": x,
                     "species": (c, o), "paths": (str(eng.conformer(c)), str(eng.conformer(o))),
                     "X": (x, 1 - x), "lng_exp": rhs - np.log(x)})
    return pd.DataFrame(rows)


H = 0.02  # relative step in x for ∂ln γ/∂ln x


def _with_solute(X: np.ndarray, x0: np.ndarray) -> np.ndarray:
    """Compositions X with the solute fraction changed to x0 and the solvent rescaled."""
    out = X.copy()
    out[:, 0] = x0
    out[:, 1:] = X[:, 1:] / (1 - X[:, :1]) * (1 - x0[:, None])
    return out


def _group_err(args) -> np.ndarray:
    """Error in ln x of the SLE solution for all points of one species set (two Newton steps from x_exp)."""
    paths, X, T, lng_exp, values = args
    from opencosmorspy.cosmors import COSMORS

    crs = COSMORS(par=parameterization(values))
    for p in paths:
        crs.add_molecule([p])
    X = np.asarray(X, float)
    T = np.asarray(T, float)
    pure = np.zeros(len(paths))
    pure[0] = 1.0
    n = len(T)

    def lng(*Xs):  # solute ln γ, pure-liquid reference, for each composition set
        crs.clear_jobs()
        for XX in Xs:
            for x, t in zip(XX, T):
                crs.add_job(x / x.sum(), float(t), refst="cosmo")
        for t in T:
            crs.add_job(pure, float(t), refst="cosmo")
        g = np.asarray(crs.calculate()["tot"]["lng"])[:, 0]
        return [g[k * n:(k + 1) * n] - g[len(Xs) * n:] for k in range(len(Xs))]

    x = X[:, 0]
    x2 = np.minimum(x * (1 + H), 0.999)
    g1, g2 = lng(X, _with_solute(X, x2))
    # damping 1 + s is kept ≥ 0.2: near a liquid-liquid split the Newton step is unreliable
    damp = np.maximum(1 + (g2 - g1) / np.log(x2 / x), 0.2)
    d1 = np.clip((lng_exp - g1) / damp, np.log(1e-12 / x), np.log(0.999 / x))
    (gn,) = lng(_with_solute(X, x * np.exp(d1)))
    return d1 - (d1 + gn - lng_exp) / damp


class Objective:
    """Residuals in log10 x for a parameter set, evaluated in parallel over species sets."""

    def __init__(self, points: pd.DataFrame, workers: int | None = None):
        self.points = points
        self.groups = list(points.groupby("paths").indices.items())
        self.pool = ProcessPoolExecutor(max_workers=workers or max(1, (os.cpu_count() or 2) - 2))
        self.calls = 0

    def residuals(self, values: dict[str, float] | None = None) -> np.ndarray:
        self.calls += 1
        p = self.points
        jobs = [(paths, np.stack(p["X"].values[idx]), p["T"].values[idx], p["lng_exp"].values[idx], values)
                for paths, idx in self.groups]
        res = np.empty(len(p))
        for (_, idx), err in zip(self.groups, self.pool.map(_group_err, jobs)):
            res[idx] = err / LN10
        return res

    def close(self):
        self.pool.shutdown()


def cmd_check():
    """How well the shortcut reproduces the full benchmark with the published 24a parameters."""
    t = time.time()
    pts = load_points()
    print(f"{len(pts)} points, {pts.paths.nunique()} species sets ({time.time() - t:.0f} s to load)")
    obj = Objective(pts)
    t = time.time()
    r = obj.residuals()
    print(f"one evaluation: {time.time() - t:.1f} s")
    obj.close()
    full = pd.read_csv(PRED)
    err = np.log10(full["x_pred"]) - np.log10(full["x_exp"])
    e_full = err.values[pts["row"].values]
    ok = np.isfinite(e_full)
    print(f"AAD log10: shortcut {np.mean(np.abs(r)):.3f}, full {np.mean(np.abs(e_full[ok])):.3f}")
    print(f"bias:      shortcut {np.mean(r):+.3f}, full {np.mean(e_full[ok]):+.3f}")
    print(f"correlation of per-point errors: {np.corrcoef(r[ok], e_full[ok])[0, 1]:.3f}")


def cmd_check_eutectics():
    """Shortcut error in log10 x of the crystallising component vs the full benchmark's temperature error."""
    from benchmarks import eutectics as E

    pts = load_eutectic_points()
    obj = Objective(pts)
    r = obj.residuals()
    obj.close()
    full = pd.read_csv(E.PRED)  # same row order as load_measured
    dT = (full.T_pred - full.T_exp).to_numpy()[pts.row.to_numpy()]
    ok = np.isfinite(dT)
    print(f"{len(pts)} points, {pts.solute.nunique()} groups; full solve in range for {ok.sum()}")
    print(f"correlation of shortcut log10 x error with full T error: {np.corrcoef(r[ok], dT[ok])[0, 1]:.3f}")
    d = pd.DataFrame({"group": pts.solute, "log10 x err": r, "T err (K)": dT})
    print(d.groupby("group").agg(["size", "mean"]).round(2).to_string())


CHCL_SCAN = [("hb_c", (0.8, 0.6, 0.4)), ("hb_sigma_thresh", (1.2, 1.4)), ("mf_alpha", (0.6, 1.5)),
             ("a_eff", (0.8, 1.25)), ("comb_sg_a_std", (0.5,))]


def cmd_chcl_scan():
    """Choline chloride liquidus (full eutectic solver) and the solubility benchmark (shortcut) with one
    activity-coefficient parameter scaled at a time."""
    from benchmarks import eutectics as E
    from osnades.eutectic import EutecticSolver, resolve_component

    lib = _lib()
    d = pd.read_csv(E.PRED)
    c = d[d.category.str.startswith("ionic") & (d.kind == "liquidus") & d.x_A.notna()]
    obj = Objective(load_points())
    base = parameterization()
    grid = [({}, "24a")] + [({k: getattr(base, k) * f}, f"{k} ×{f}") for k, fs in CHCL_SCAN for f in fs]
    for vals, label in grid:
        eng = Engine(lib, parameterization(vals))
        errs, inr = [], 0
        for (a, b), g in c.groupby(["A", "B"]):
            A, B = resolve_component(a, lib), resolve_component(b, lib)
            sol = EutecticSolver(eng, A, B)
            T_lo = max(100.0, 0.3 * min(A.t_fus, B.t_fus))
            for r in g.itertuples():
                T, _, bound = sol.liquidus(float(r.x_A), 0 if r.crystal == a else 1, T_lo)
                inr += bool(np.isfinite(T))
                if np.isfinite(T) or np.isfinite(bound):  # a bound is an upper limit; none if liquids demix
                    errs.append((T if np.isfinite(T) else bound) - r.T_exp)
        rs = obj.residuals(vals or None)
        print(f"{label:22s} ChCl: {inr}/{len(c)} in range, median error {np.median(errs):+.0f} K | "
              f"solubility AAD {np.mean(np.abs(rs)):.3f}, bias {np.mean(rs):+.3f}", flush=True)
    obj.close()


def fit(pts: pd.DataFrame, names: list[str] = NAMES, log=print) -> dict[str, float]:
    """Least-squares fit of ``names`` (as multipliers of the 24a values, within ±50 %), every solute weighted
    equally: each residual is divided by the square root of its solute's number of points."""
    from scipy.optimize import least_squares

    base = parameterization()
    w = 1 / np.sqrt(pts.groupby("solute")["solute"].transform("size").to_numpy())
    obj = Objective(pts)

    def f(u):
        vals = {n: getattr(base, n) * np.exp(ui) for n, ui in zip(names, u)}
        r = obj.residuals(vals)
        log(f"  eval {obj.calls}: " + ", ".join(f"{n} ×{np.exp(ui):.3f}" for n, ui in zip(names, u))
            + f" → AAD {np.mean(np.abs(r)):.3f}, bias {np.mean(r):+.3f}")
        return r * w

    lim = np.log(1.5)
    sol = least_squares(f, np.zeros(len(names)), bounds=(-lim, lim), diff_step=0.02, x_scale=0.1,
                        max_nfev=40)
    obj.close()
    return {n: getattr(base, n) * float(np.exp(ui)) for n, ui in zip(names, sol.x)}


DATA = Path(__file__).parent / "data"
FIT_NAMES = NAMES  # parameters to fit; set from the command line
TAG = "refit"      # output name: "refit" for all five, "refit_<names>" otherwise


def _out(stem: str, ext: str) -> Path:
    """benchmarks/data/<stem with "refit" replaced by TAG>.<ext>"""
    return DATA / f"{stem.replace('refit', TAG)}.{ext}"


JOINT = False  # also fit the eutectic liquidus points; set from the command line


def fit_points() -> pd.DataFrame:
    """Points of the fit: the solubilities, plus the eutectic liquidus points when JOINT."""
    pts = load_points()
    if JOINT:
        pts = pd.concat([pts.assign(set="solubility"), load_eutectic_points().assign(set="eutectic")],
                        ignore_index=True)
    return pts


def cmd_fit():
    """Fit all solutes and write the parameter multipliers to benchmarks/data/refit.json."""
    pts = fit_points()
    vals = fit(pts, FIT_NAMES, log=lambda m: print(m, flush=True))
    base = parameterization()
    out = {n: {"value": v, "factor": v / getattr(base, n)} for n, v in vals.items()}
    _out("refit", "json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


def refit_parameterization():
    """24a with the fitted values from benchmarks/data/refit.json (or the TAG file)."""
    return parameterization({n: v["value"] for n, v in json.loads(_out("refit", "json").read_text()).items()})


def cmd_predict():
    """Full benchmark (Engine.solubility, iterative SLE) with the refitted parameters, compared with 24a."""
    from benchmarks.accuracy import cmd_predict as predict

    predict(refit_parameterization(), _out("predictions_refit", "csv"))
    a, b = pd.read_csv(PRED), pd.read_csv(_out("predictions_refit", "csv"))
    rows = []
    for name, d in (("24a", a), ("refit", b)):
        e = np.log10(d.x_pred) - np.log10(d.x_exp)
        rows.append({"parameters": name, "AAD": e.abs().mean(), "bias": e.mean(),
                     "within x10": (e.abs() <= 1).mean(), "solute-mean AAD": e.abs().groupby(d.solute).mean().mean()})
    print(pd.DataFrame(rows).round(3).to_string(index=False))
    ea, eb = (np.log10(d.x_pred) - np.log10(d.x_exp) for d in (a, b))
    print(pd.DataFrame({"n": ea.groupby(a.solute).size(), "bias 24a": ea.groupby(a.solute).mean(),
                        "bias refit": eb.groupby(b.solute).mean(), "AAD 24a": ea.abs().groupby(a.solute).mean(),
                        "AAD refit": eb.abs().groupby(b.solute).mean()}).round(3).to_string())


def cmd_eutectics():
    """Eutectic (SLE) benchmark with the refitted parameters: data the fit did not use."""
    from benchmarks import eutectics as E

    pred = _out("sle_predictions_refit", "csv")
    E.cmd_predict(refit_parameterization(), pred, _out("sle_eutectics_refit", "csv"))
    rows = []
    for name, path in (("24a", E.PRED), ("refit", pred)):
        d = pd.read_csv(path)
        d = d[(d.kind == "liquidus") & d.T_pred.notna()]
        for cat, g in [("all", d), *d.groupby("category")]:
            e = g.T_pred - g.T_exp
            rows.append({"parameters": name, "category": cat, "points": len(g), "AAD_K": e.abs().mean(),
                         "bias_K": e.mean(), "AAD_ideal_K": (g.T_ideal - g.T_exp).abs().mean()})
    print(pd.DataFrame(rows).round(1).to_string(index=False))


def cmd_cv(k: int = 4):
    """Held-out check: solutes in k groups; fit on k−1 groups, measure the error on the left-out group."""
    pts = fit_points()
    sols = sorted(pts.solute.unique())
    fold = {s: i % k for i, s in enumerate(sols)}
    rows = []
    for f in range(k):
        test = [s for s in sols if fold[s] == f]
        print(f"fold {f + 1}/{k}: held out {', '.join(test)}", flush=True)
        vals = fit(pts[~pts.solute.isin(test)].reset_index(drop=True), FIT_NAMES, log=lambda m: None)
        print("  fitted " + ", ".join(f"{n} ×{v / getattr(parameterization(), n):.3f}" for n, v in vals.items()),
              flush=True)
        held = pts[pts.solute.isin(test)].reset_index(drop=True)
        obj = Objective(held)
        r0, r1 = obj.residuals(), obj.residuals(vals)
        obj.close()
        for s in test:
            m = (held.solute == s).to_numpy()
            rows.append({"solute": s, "n": int(m.sum()), "fold": f + 1,
                         "bias_24a": r0[m].mean(), "bias_refit": r1[m].mean(),
                         "aad_24a": np.abs(r0[m]).mean(), "aad_refit": np.abs(r1[m]).mean()})
            print(f"  {s}: AAD {rows[-1]['aad_24a']:.3f} → {rows[-1]['aad_refit']:.3f}, "
                  f"bias {rows[-1]['bias_24a']:+.3f} → {rows[-1]['bias_refit']:+.3f}", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(_out("refit_cv", "csv"), index=False)
    n = d.n.to_numpy()
    print(f"held-out, points weighted: AAD {np.average(d.aad_24a, weights=n):.3f} → "
          f"{np.average(d.aad_refit, weights=n):.3f}; solutes weighted: {d.aad_24a.mean():.3f} → {d.aad_refit.mean():.3f}")


if __name__ == "__main__":
    args = set(sys.argv[2:])
    JOINT = "eutectics" in args
    args.discard("eutectics")
    if args:
        bad = args - set(NAMES)
        if bad:
            sys.exit(f"unknown parameters {sorted(bad)}; choose from {NAMES} (and 'eutectics')")
        FIT_NAMES = [n for n in NAMES if n in args]
        if FIT_NAMES != NAMES:
            TAG = "refit_" + "-".join(FIT_NAMES)
    if JOINT:
        TAG += "_eut"
    {"check-eutectics": cmd_check_eutectics, "chcl-scan": cmd_chcl_scan, "check": cmd_check, "fit": cmd_fit, "cv": cmd_cv, "predict": cmd_predict, "eutectics": cmd_eutectics}[sys.argv[1] if len(sys.argv) > 1 else "check"]()
