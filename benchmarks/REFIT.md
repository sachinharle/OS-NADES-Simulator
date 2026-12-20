# Re-fitting openCOSMO-RS 24a to the solubility benchmark

Exploratory refit of the openCOSMO-RS 24a activity-coefficient parameters against the 2305 ThermoML solubilities
of [REPORT.md](REPORT.md) (December 2026). Script: [refit.py](refit.py). The result is offered in the app and
CLI as the optional parameter set **"24a, solubility-tuned (experimental)"** (`openCOSMORS24a_sol`); 24a stays
the default.

**Result: only the combinatorial area parameter `comb_sg_a_std` carries a correction that holds on unseen
solutes.** Scaling it by ×0.745 (41.62 → 31.00) lowers 24a's over-prediction of solubility and brings eutectics
of aqueous mixtures closer, but makes paracetamol under-predicted.

## Method

* Fitted parameters: those that enter ln γ: `a_eff`, `mf_alpha`, `hb_c`, `hb_sigma_thresh`, `comb_sg_a_std`
  (as multipliers within ±50 %). `tau`/`eta`/`omega` only affect solvation energies.
* Objective: log10 solubility error, each solute weighted equally. To make a fit affordable it uses the
  experimental activity coefficient ln γ_exp = ln x_ideal − ln x_exp and two Newton steps of the SLE condition
  started at the measured composition; this reproduces the full iterative errors with correlation 0.96.
* Held-out check: the 14 solutes in 4 groups; fit on 3 groups, score the 4th, so every solute is scored once by
  parameters that never saw it.
* Final numbers below come from `Engine.solubility` (full iterative solve) and the eutectic benchmark of
  [EUTECTICS.md](EUTECTICS.md), which the fit did not use.

## Five parameters: over-fitted

| | 24a | five-parameter refit |
|---|---|---|
| in-sample AAD (log10, full solve) | 0.403 | 0.336 |
| held-out AAD (shortcut), points / solutes weighted | 0.367 / 0.330 | 0.364 / 0.336 |
| eutectic liquidus points predicted | 156 | 149 |

The in-sample gain disappears on held-out solutes, and the fitted values swing between the groups (`hb_c` ×0.73 to
×1.29, `a_eff` ×0.79 to ×1.01). Citric acid (held out: AAD 0.42 → 0.79) and paracetamol (0.13 → 0.27) got much
worse, and 11 aspirin / benzoic acid liquidus points from 2-propanol and 1-octanol fell below the solver's range
(4 others came into range).
Only `comb_sg_a_std` came out similar in every group (×0.67–0.82).

## `comb_sg_a_std` alone: the tuned set

Fitted on all solutes: ×0.745. Per group: ×0.74, ×0.86, ×0.72, ×0.75.

| | 24a | tuned |
|---|---|---|
| held-out AAD (shortcut), points weighted | 0.367 | **0.343** |
| held-out AAD (shortcut), solutes weighted | 0.330 | **0.315** |
| AAD, all points (full solve) | 0.403 | **0.357** |
| bias | +0.297 | **+0.193** |
| within a factor of 10 | 94.7 % | **96.6 %** |
| solute-mean AAD | 0.390 | **0.362** |
| eutectic liquidus AAD, 156 points (K) | 27.3 | **22.1** |
| — aqueous (48) | 39.2 | **26.7** |
| — non-ionic (107) | 21.9 | **19.9** |

Per solute (full solve, AAD 24a → tuned): ketoprofen 0.745 → 0.386, benzoic acid 0.477 → 0.356, salicylic acid
0.327 → 0.234, aspirin 0.347 → 0.323, ibuprofen 0.216 → 0.203; worse: **paracetamol 0.139 → 0.262** (bias +0.10 →
−0.06, i.e. now spread on both sides), p-coumaric acid 0.137 → 0.209, citric acid 0.445 → 0.494. Oxalic acid,
betaine and malic acid barely change.

Eutectics: benzoic acid + water 62 → 35 K too low, aspirin + ethanol 17 → 13 K, drugs and acids from other
alcohols 8–37 K too low (24a: 10–37 K); paracetamol + water goes from 2 K to **26 K too high**. Choline chloride
mixtures are unchanged (still far too low; see EUTECTICS.md).

## Joint fit with the eutectic data

The 169 non-ionic liquidus points of [EUTECTICS.md](EUTECTICS.md) (ChCl and betaine systems left out) were
added to the fit: a liquidus point is an SLE point of its crystallising component in the other one at the
measured temperature, so it enters the same shortcut (`refit.py ... eutectics`; correlation of the shortcut
with the full eutectic temperature errors −0.955). Each of the 17 (system, crystal) groups counts like one
solute. Held-out check as above, with the 31 solute and eutectic groups in 4 folds.

| | 24a | joint, five parameters | joint, `comb_sg_a_std` only |
|---|---|---|---|
| fitted on everything | — | `a_eff` ×0.81, `mf_alpha` ×1.17, `hb_c` ×0.88, `hb_sigma_thresh` ×1.10, `comb_sg_a_std` ×0.90 | ×0.744 |
| held-out solubility AAD, points / groups weighted | 0.367 / 0.330 | 0.396 / 0.402 | **0.329 / 0.305** |
| held-out eutectic log10 x AAD, points / groups weighted | 0.314 / 0.193 | **0.226 / 0.149** | 0.252 / 0.186 |
| in-sample solubility AAD (full solve) | 0.403 | 0.331 | 0.357 |
| in-sample eutectic liquidus AAD (full solve) | 27.3 K, 156 points | 15.2 K, 173 points | 22.1 K, 156 points |

* **Five parameters, joint: still over-fitted.** The eutectic data improve the eutectics, also held out, but
  held-out solubility gets worse than 24a; citric acid goes from 0.42 to 1.85 when it is held out, and the fitted
  values still swing between folds (`a_eff` ×0.67–0.84, `hb_c` ×0.95–1.31, `hb_sigma_thresh` ×1.06–1.50).
  In-sample it looks best of all (citric acid aside: 0.445 → 0.729), which is why the held-out check matters.
* **`comb_sg_a_std` alone, joint: ×0.744**, the same as from the solubilities alone (×0.745), and ×0.73–0.76 in
  every fold. The eutectic data independently support the value of the tuned set, so it is unchanged.

## Caveats

* 14 solutes, mostly drugs and organic acids; no measured solubility in a choline chloride solvent was available.
* Only activity coefficients were tested. The tuned set has not been checked for other properties (e.g. VLE or
  solvation energies), which 24a was fitted to.
* The outputs are in `benchmarks/data/refit*.json` and `*refit*.csv`; rerun with
  `.venv/bin/python -m benchmarks.refit {fit,cv,predict,eutectics} comb_sg_a_std`.
