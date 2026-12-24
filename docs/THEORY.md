# Theory, accuracy and limits

- [Method](#method)
- [Accuracy](#accuracy)
- [Model notes and limits](#model-notes-and-limits)
- [Reproduce the tutorial](#reproduce-the-tutorial)

## Method

The method follows the FACCTs
[OPI openCOSMO-RS tutorial](https://www.faccts.de/docs/opi/nightly/docs/contents/notebooks/opencosmors.html), extended to
solvents of several components.

```
SMILES / XYZ ──RDKit 3D──► GFN2-xTB opt (ORCA) ──► ORCA !COSMORS (BP86/def2-TZVPD gas + CPCM)
      └──► .orcacosmo σ-surface ──► openCOSMO-RS 24a ──► ln γ ──► SLE solubility, screening, Gᴱ
```

1. **Geometry.** RDKit builds 3D conformers from the SMILES. GFN2-xTB optimises them with ALPB water (`! XTB2 Opt`).
2. **σ-surface.** ORCA computes each conformer in the gas phase and in a conductor (`!COSMORS`, BP86/def2-TZVPD). The
   screening charges on the molecular surface are stored in an `.orcacosmo` file.
3. **Activity coefficients.** openCOSMO-RS 24a treats a liquid as interacting surface segments and gives ln γ of every
   species at any composition and temperature.
4. **Solubility.** A pure solid in equilibrium with the liquid satisfies

   ln(x γ) = −ΔH_fus/R · (1/T − 1/T_m) + ΔCp_fus/R · (T_m/T − 1 − ln(T_m/T))

   γ depends on x, so the *iterative* method solves this self-consistently. With γ = 1 it gives the ideal solubility.
5. **Phase diagrams.** The same equation, applied to each component, gives its liquidus; the liquidus lines meet at the
   eutectic point.

Assumptions: the solid is pure (no solvates, cocrystals or solid solutions); there is one liquid phase; there is no
chemical reaction, ionisation or pH effect; salts are fully dissociated.

## Accuracy

[benchmarks/REPORT.md](../benchmarks/REPORT.md) compares predictions with every matching experimental
solubility data set in the NIST/TRC ThermoML Archive (6119 points, 126 papers, 32 solutes: drugs such as
ibuprofen, naproxen, ketoprofen, indomethacin, mefenamic acid, aspirin, paracetamol, phenacetin, caffeine,
theophylline and sulfadiazine; organic acids such as benzoic, salicylic, succinic, adipic, glutaric, gallic,
vanillic, syringic and cinnamic acid; dodecanoic and octadecanoic acid; coumarin; water, C1–C4 alcohols, acetone, acetonitrile, ethyl acetate, DMF,
dioxane, acetic acid, methyl acetate, cyclohexanone, isobutanol, isopentanol, 1-pentanol, 1-hexanol, cyclohexanol, THF,
chloroform, n-hexane, n-heptane, cyclohexane, toluene and their mixtures):

* typical error a factor of 2.5 (mean |log₁₀ x_pred/x_exp| = 0.40); 94% of points within a factor of 10;
  the ideal solution with the same fusion data is off by a factor of 3.9 (AAD 0.59);
* after removing each solute's constant offset, which comes from its fusion data, the error is a factor of 2.0;
* ranking of pure solvents for one solute is moderate (median Spearman ρ 0.40, 0.47 where the measured
  solubilities span at least a factor of 3): solvents within a factor of ~1.5 of each other (the alcohols)
  are often mis-ordered, acetone comes out ×2.5 and acetonitrile ×1.6 too good, and the non-polar solvents
  too poor (chloroform ×2.2, n-hexane ×3.1, cyclohexane ×5, n-heptane ×11, toluene ×18); acetic acid, methyl acetate,
  cyclohexanone, cyclohexanol, THF and the C4–C6 alcohols are within a factor of 2;
* solubility is over-predicted on average (bias +0.23 log units), most for oxalic acid, coumarin (×8), caffeine (×6),
  ketoprofen (×5.4, mainly in aqueous mixtures) and betaine; gallic and citric acid are under-predicted.
  Their fusion data were checked: the errors depend on the solvent, so they come from the model;
* data sets with a solvent missing from the library were skipped (105 data sets; most often
  inorganic salts and diethylene glycol), and one implausible data set (citric acid in toluene, 160× above ideal) is excluded;
* solubility **in** NADES is not covered: ThermoML has no DES solubility data for the library compounds.

Reproduce with `.venv/bin/python -m benchmarks.accuracy all`.

### Eutectic phase diagrams

[benchmarks/EUTECTICS.md](../benchmarks/EUTECTICS.md) compares the eutectic solver with every measured binary
phase diagram of library compounds in ThermoML, plus hand-transcribed tables of type V systems (1191 liquidus
points and 35 eutectic temperatures, 41 papers, 97 systems):

* **choline chloride mixtures** (urea, glycerol, ethylene glycol, citric and levulinic acid): the predicted
  liquidus is 80–250 K too low at 18 of 19 measured points, and no predicted eutectic is within 100 K of
  the measured one. The ideal solution is far closer. Use the app's ChCl eutectics to see that a mixture
  is deep, not to read a freezing temperature. Computing choline chloride as one ion pair instead of
  split ions was tested and does not help (17 of 19 points still more than 100 K too low), and neither
  does rescaling the model's hydrogen-bond, misfit or contact parameters. Lidocaine + ChCl (type V table,
  see below) shows the same: where lidocaine crystallises the liquidus is within 3–9 K, where ChCl
  crystallises it is 57 K (x_ChCl 0.9) to over 300 K too low;
* mixtures of two solid-formers (1-octanol + decanoic acid, citric acid + paracetamol, DMSO + water, adipic,
  glutaric and benzoic acid with each other, aspirin or paracetamol + caffeine, fatty acids with n-hexane or
  adipic acid): 1–4 K error in the eutectic region, about as good as the ideal solution; glutaric acid + water
  is the exception (19 K too low). Pairs of fatty acids are within 2 K or, where they form solid solutions or
  compounds (not modelled), 11–23 K off, as is the ideal solution;
* a drug or acid crystallising from an alcohol or 1-octanol (aspirin, benzoic acid, paracetamol,
  indomethacin, mefenamic acid, theophylline): liquidus 10–40 K too low, worse than the ideal solution;
  fatty acids from alcohols, acetone or DMF 4–19 K too low.
  This is the same over-predicted solubility as in the solubility benchmark, seen as a temperature. Over
  all 871 non-ionic and aqueous points in the eutectic region the mean error is 7.8 K (ideal 6.5 K);
* **type V systems** (256 points from five papers' tables, December 2026): thymol or menthol with C8–C18 fatty
  acids within 1–6 K, thymol + ibuprofen or ketoprofen and 3-phenylpropionic acid + decanoic acid within 2–5 K,
  trioctylphosphine oxide + thymol or decanoic acid 7 K (ideal solution 15–23 K); thymol + menthol 7 K too
  high (the model makes the mixture less non-ideal than measured; ideal solution 10 K), coumarin with drugs
  5–13 K, thymol + aspirin or paracetamol about 13 K. Over all of them openCOSMO-RS (5.9 K) is about as good
  as the ideal solution (6.2 K): better where hydrogen bonding makes the mixture strongly non-ideal (TOPO,
  thymol + menthol), worse for coumarin and for thymol with C12–C18 fatty acids. Thymol + menthol forms cocrystals
  between x_thymol 0.33 and 0.75, which the model does not describe. Betaine systems are still missing.

Reproduce with `.venv/bin/python -m benchmarks.eutectics all`.

### Solubility-tuned parameters (optional)

The sidebar's **Parameter set** (CLI: `--parameterization openCOSMORS24a_sol`) offers openCOSMO-RS 24a with
its combinatorial area parameter refitted to the solubility benchmark (×0.893, fitted on all 32 solutes and
checked on solutes left out of the fit). The gain is modest: solubility error a factor of 2.4 instead of 2.5
(AAD 0.388, bias +0.20, 94% within a factor of 10) and eutectic liquidus 11.9 K instead of 12.5 K off, most
for aqueous mixtures; ketoprofen improves most, while gallic and vanillic acid, caffeine and paracetamol get
somewhat worse. 24a stays the default. A first fit on 14 solutes (×0.745) did not hold up on the 15 solutes
added later, and refitting all five activity-coefficient parameters over-fitted; neither is offered. No single parameter
brings the choline chloride eutectics close either. Details: [benchmarks/REFIT.md](../benchmarks/REFIT.md).

## Model notes and limits

* Salts are split into their ions, as is usual in COSMO-RS (choline⁺ + Cl⁻). The mole fraction `x`
  counts every species. Internally, ln γ is computed against the COSMO reference and converted to
  the pure-liquid reference of the solute. This way no unphysical "pure ion" liquid is ever needed.
* The model assumes an ideal solid phase. It ignores polymorphs, solvates, solute
  ionisation/pH, and LLE (a warning is shown if several roots exist).
* ΔH_fus and T_m have a big effect on the result. Paracetamol (NIST, as in the tutorial) and
  p-coumaric acid (34.3 kJ/mol, 494.3 K, doi:10.1021/acs.jced.6b00361) ship with values. Other
  solutes get published values from the automatic lookup (needs internet), or you can enter your own.
  Check the source shown next to the values; published DSC data for the same compound can differ by
  several kJ/mol (thymol: 17.4–22.1 kJ/mol). The shipped library has measured values for every
  neutral species except two estimates: betaine (17.98 kJ/mol, 566.2 K, group contribution, Wang et
  al. 2014; it decomposes on melting) and oxalic acid (Walden's rule; it sublimes and decomposes near
  its melting point, so no DSC fusion enthalpy exists).
* "Citric acid" and "Glucose" as pure solvents are hypothetical sub-cooled liquids (both melt above
  420 K). They show how each HBD interacts with a solute on its own; real extraction media use them
  inside NADES (ChCl:Citric acid, ChCl:Glucose) or with water.
* Eutectic diagrams assume pure, immiscible solids (no co-crystals or solid solutions). For neutral
  pairs (e.g. thymol:menthol, predicted eutectic at x_thymol = 0.39, −1 °C with the library's
  fusion data) the measured diagram is matched within about 7 K, apart from the cocrystal region. Adding decanoic acid gives a predicted ternary eutectic of
  thymol:menthol:decanoic acid ≈ 1.6:2.1:1 at −13 °C, 12 K below the binary one.
  For choline chloride, openCOSMO-RS over-stabilises the salt in its mixtures, so the eutectic
  comes out far too deep (80–250 K below measured liquidus points, see
  [benchmarks/EUTECTICS.md](../benchmarks/EUTECTICS.md)) and often below the temperatures where the model
  converges, which is reported as a bound. Treating ChCl as one ion pair gives the same result, and the
  error is as large where the HBD crystallises, so neither the ion treatment nor ChCl's fitted fusion data
  is the cause. Rescaling any single openCOSMO-RS parameter (even hydrogen bonds at 40 % strength) does not
  fix it either: the predicted liquidus stays 120–140 K too low.
  Use these results to compare candidates, not as absolute melting points.
* The NADES optimiser inherits these limits. COSMO-RS strongly favours choline chloride-rich
  mixtures, which in reality are solid, so salts are bounded to 0.1–0.5 by default and the app warns
  when the optimum sits on a bound. Treat the result as a ranking of candidate compositions to test,
  and check the melting point of the chosen mixture.
* Running under Docker emulation, one species takes ~1–3 min (more for big molecules or several
  conformers).

## Reproduce the tutorial

```bash
OPI_ORCA=$PWD/osnades/orca_shim OSNADES_ORCA_HOME=~/orca_6_1_0 .venv/bin/python tutorial/run_tutorial.py
.venv/bin/python -m pytest -q
```

| Paracetamol, 298.15 K | tutorial non-iter. | this app non-iter. | tutorial iter. | this app iter. | experiment |
|---|---|---|---|---|---|
| Water   | 7.424e-4 | 7.424e-4 | 1.949e-4 | **7.670e-4** | 1.773e-3 |
| Ethanol | 1.712e-1 | 1.712e-1 | 9.117e-2 | **9.983e-2** | 7.586e-2 |

The σ-descriptors and non-iterative results match the tutorial exactly. The tutorial's iterative
values come from `fsolve` applied to `|f(x)|`, so they are not converged roots.
`tests/test_thermo.py` checks that this app's iterative answer satisfies the SLE equation to 1e-6.
