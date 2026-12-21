# Re-fitting openCOSMO-RS 24a to the solubility benchmark

Exploratory refit of the openCOSMO-RS 24a activity-coefficient parameters against the ThermoML solubilities
of [REPORT.md](REPORT.md) (December 2026). Script: [refit.py](refit.py). The result is offered in the app and
CLI as the optional parameter set **"24a, solubility-tuned (experimental)"** (`openCOSMORS24a_sol`); 24a stays
the default.

**Result: only the combinatorial area parameter `comb_sg_a_std` carries a correction that holds on unseen
solutes, and it is small.** The shipped value, ×0.893 (41.62 → 37.15), was fitted on all 32 solutes (6119
points) and checked on held-out solutes: it lowers 24a's over-prediction of solubility a little and brings
eutectics of aqueous mixtures closer, but makes gallic and vanillic acid, caffeine and paracetamol somewhat worse.

The work went in two stages. The sections after this one describe the first stage, on the 14 solutes (2305
points) the benchmark had then; its result, ×0.745, did not hold up when 15 more solutes were added (next section).

## 29 and more solutes: the shipped value

15 solutes were added to the library and the benchmark (succinic, adipic, glutaric, gallic, syringic, vanillic
and cinnamic acid, indomethacin, sulfadiazine, theophylline, caffeine, phenacetin, benzocaine, mefenamic acid,
salicylamide), with published fusion data. None of them was used in the first-stage fit, so they test it:

| 15 new solutes, full solve | 24a | first-stage ×0.745 |
|---|---|---|
| AAD (log10) | 0.431 | 0.452 |
| solute-mean AAD | 0.453 | 0.474 |
| bias | +0.265 | +0.137 |

×0.745 halves the bias on the new solutes but scatters them more: 7 improve, 5 get worse (gallic, vanillic and
syringic acid, sulfadiazine, caffeine). Refitted on all 29 solutes the factor was ×0.893 (4574 points). Adding toluene,
cyclohexane and acetic acid to the library later brought in 369 more points (4943; one implausible data set,
citric acid in toluene, is excluded, see REPORT.md) and moved it to ×0.896. Five more solvents (cyclohexanone, isobutanol, 1-pentanol, cyclohexanol, methyl
acetate; 5655 points) and the hand-transcribed type V phase diagrams (82 liquidus points, EUTECTICS.md) left it
at ×0.897. Nine molecules of the type V tables were then added (C8–C18 fatty acids, coumarin, lidocaine,
3-phenylpropionic acid, trioctylphosphine oxide); three of them have ThermoML solubility data (dodecanoic and
octadecanoic acid, coumarin), giving 32 solutes and 5877 points, and the fit moved to ×0.893. Five more solvents (chloroform, 1-hexanol,
isopentanol, n-heptane, THF; 6119 points) left it at **×0.893**, with ×0.888–0.896 in each of the four held-out folds (8 solutes each):

| | 24a | ×0.893 |
|---|---|---|
| held-out AAD (shortcut), points / solutes weighted | 0.370 / 0.391 | **0.362 / 0.386** |
| AAD, all 6119 points (full solve) | 0.397 | **0.388** |
| bias | +0.233 | **+0.201** |
| within a factor of 10 | 93.7 % | **94.4 %** |
| solute-mean AAD | 0.421 | **0.415** |
| eutectic liquidus AAD, 1151 points (K) | 12.5 | **11.9** |
| — aqueous (132) | 26.0 | **22.7** |
| — non-ionic (1013) | 10.5 | **10.2** |
| — type V from the literature (256) | 5.9 | 5.9 |

25 of 32 solutes improve or stay the same; ketoprofen gains most (0.736 → 0.578). Worse: gallic acid
0.611 → 0.675, vanillic acid 0.242 → 0.290, caffeine 0.938 → 0.974, paracetamol 0.159 → 0.193, sulfadiazine,
syringic acid, citric acid. Eutectics: paracetamol + water goes from 2 K to 10 K too high; drugs and acids from alcohols stay 10–37 K
too low. The first-stage result files are in the repository history (commit 7bd8b74); the files in
`benchmarks/data/` are now those of the 32-solute fit.

## Choline chloride: no parameter fixes it

openCOSMO-RS 24a predicts choline chloride liquidus points 80–250 K too low (EUTECTICS.md). To see whether a
global parameter could correct this, each activity-coefficient parameter was scaled on its own and the 28 ChCl
liquidus points (19 from ThermoML, 9 of lidocaine + ChCl) solved again with the full eutectic solver, together
with the solubility benchmark (shortcut, 6119 points). Points predicted to demix into two liquids are left out of
the median. `.venv/bin/python -m benchmarks.refit chcl-scan`:

| parameter | ChCl points in range | median ChCl error (K) | solubility AAD | bias |
|---|---|---|---|---|
| 24a | 6 / 28 | −124 | 0.370 | +0.239 |
| `hb_c` ×0.8 | 6 / 28 | −140 | 0.351 | +0.178 |
| `hb_c` ×0.6 | 7 / 28 | −137 | 0.344 | +0.120 |
| `hb_c` ×0.4 | 6 / 28 | −138 | 0.348 | +0.066 |
| `hb_sigma_thresh` ×1.2 | 7 / 28 | −137 | 0.361 | +0.216 |
| `hb_sigma_thresh` ×1.4 | 7 / 28 | −137 | 0.359 | +0.131 |
| `mf_alpha` ×0.6 | 8 / 28 | −107 | 0.376 | +0.260 |
| `mf_alpha` ×1.5 | 6 / 28 | −122 | 0.456 | +0.317 |
| `a_eff` ×0.8 | 5 / 28 | −137 | 0.362 | +0.163 |
| `a_eff` ×1.25 | 7 / 28 | −115 | 0.413 | +0.308 |
| `comb_sg_a_std` ×0.5 | 6 / 28 | −124 | 0.447 | +0.023 |

Points out of the solver's range count with the solver's lower bound, so the medians are upper limits of the
error. Nothing brings the ChCl points close: even hydrogen bonds at 40 % strength leave the median ~140 K too low,
so the salt's over-stabilisation is not a matter of one global parameter, and a fit to the ChCl data was not
attempted. (Weaker hydrogen bonds, `hb_c` ×0.6–0.8, do lower the solubility error on the shortcut, by about as
much as `comb_sg_a_std`; the first-stage five-parameter fit showed that combining them over-fits.)

## Method

* Fitted parameters: those that enter ln γ: `a_eff`, `mf_alpha`, `hb_c`, `hb_sigma_thresh`, `comb_sg_a_std`
  (as multipliers within ±50 %). `tau`/`eta`/`omega` only affect solvation energies.
* Objective: log10 solubility error, each solute weighted equally. To make a fit affordable it uses the
  experimental activity coefficient ln γ_exp = ln x_ideal − ln x_exp and two Newton steps of the SLE condition
  started at the measured composition; this reproduces the full iterative errors with correlation 0.96.
* Held-out check: the solutes in 4 groups; fit on 3 groups, score the 4th, so every solute is scored once by
  parameters that never saw it.
* Final numbers below come from `Engine.solubility` (full iterative solve) and the eutectic benchmark of
  [EUTECTICS.md](EUTECTICS.md), which the fit did not use.

## First stage (14 solutes): five parameters over-fitted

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

## First stage: `comb_sg_a_std` alone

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

## First stage: joint fit with the eutectic data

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
  every fold. (The eutectic data then covered few of the solutes that later pulled the value up to ×0.893.)

## Caveats

* 32 solutes, all drugs, organic and fatty acids and coumarin; no measured solubility in a choline chloride solvent was available,
  and the ChCl eutectics cannot be fitted (see above).
* Only activity coefficients were tested. The tuned set has not been checked for other properties (e.g. VLE or
  solvation energies), which 24a was fitted to.
* The outputs are in `benchmarks/data/refit*.json` and `*refit*.csv`; rerun with
  `.venv/bin/python -m benchmarks.refit {fit,cv,predict,eutectics} comb_sg_a_std` and `chcl-scan`.
