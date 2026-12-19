# OS-NADES accuracy benchmark

Predicted solid solubilities (openCOSMO-RS 24a, library σ-surfaces and fusion data, iterative SLE) compared with **every** experimental solubility data set in the NIST/TRC ThermoML Archive for the library's solid compounds whose solvent components are all in the library. Nothing was hand-picked or tuned.

## Headline

* **2305 data points** from **62 papers**, 367 solute–solvent systems, 14 solutes, 273–423 K.
* Typical error (mean |log₁₀ x_pred/x_exp|): **0.40**, i.e. a factor of **2.5**; RMSE 0.52 log units; mean bias +0.30.
* **50%** of points are within a factor of 2, **95%** within a factor of 10.
* The ideal-solution model (γ = 1, same fusion data) has AAD 0.76; openCOSMO-RS is closer than ideal for **59%** of points.
* Removing each solute's constant offset (an error in its fusion data shifts all its solvents equally) leaves AAD **0.24** (factor 1.7): this is the error of the activity-coefficient model itself, i.e. how well it ranks and scales solvents for one solute.
* Ranking of pure solvents for a given solute (what screening needs): median Spearman ρ = **0.55** over 92 solute/temperature groups with ≥ 4 solvents; **0.63** for the 83 groups whose measured solubilities span at least a factor of 3. Solvents within a factor of ~1.5 of each other (e.g. the C1–C4 alcohols) are often mis-ordered.


## What is and is not covered

* **No deep eutectic solvent was benchmarked.** ThermoML holds no solubility data of the library's compounds in choline chloride (or other) NADES: the one DES paper it lists for paracetamol (doi:10.1016/j.fluid.2018.01.017) is archived with its water data only. NADES predictions remain unvalidated by this benchmark; the known COSMO-RS over-stabilisation of salts (see README) applies.
* No binary eutectic (two solid-formers) data matched: the measured partners of thymol, menthol and decanoic acid in ThermoML are not in the library.
* Coverage is limited by the library: data sets of the benchmarked solutes were skipped when a solvent component was missing. Most frequent missing components (number of papers with data that adding them would unlock): toluene (15), acetic acid (6), cyclohexane (5), R-20 (3), 1-pentanol (3), isobutanol (3), potassium sulfate (2), diethylene glycol (2), asapic (2), succinic acid (2).
* Data per solute are uneven (benzoic acid 559, betaine 271, malic acid 249, salicylic acid 236, naproxen 179, paraCoumaric_acid 165, citric acid 164, ketoprofen 120, paracetamol 119, ibuprofen 115, thymol 48, aspirin 31, urea 25, oxalic acid 24 points); a few mixed-solvent studies contribute most points for betaine, malic and citric acid.

## By solvent type

| group | points | papers | systems | bias (log₁₀) | AAD (log₁₀) | RMSE (log₁₀) | within ×2 | within ×10 | ideal AAD | better than ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| pure organic solvent | 820 | 34 | 75 | +0.22 | 0.36 | 0.50 | 61% | 93% | 0.51 | 48% |
| water | 216 | 31 | 9 | +0.44 | 0.52 | 0.66 | 41% | 97% | 1.80 | 98% |
| organic mixtures | 654 | 6 | 108 | +0.29 | 0.35 | 0.44 | 52% | 97% | 0.28 | 40% |
| aqueous mixtures | 615 | 16 | 175 | +0.36 | 0.47 | 0.58 | 37% | 93% | 1.22 | 80% |

## By solute

| group | points | papers | systems | bias (log₁₀) | AAD (log₁₀) | RMSE (log₁₀) | within ×2 | within ×10 | ideal AAD | better than ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| urea | 25 | 5 | 14 | -0.00 | 0.04 | 0.06 | 100% | 100% | 0.38 | 92% |
| thymol | 48 | 1 | 6 | +0.05 | 0.07 | 0.09 | 100% | 100% | 0.11 | 71% |
| paraCoumaric_acid | 165 | 3 | 17 | +0.03 | 0.14 | 0.19 | 83% | 100% | 0.67 | 90% |
| paracetamol | 119 | 5 | 7 | +0.10 | 0.14 | 0.21 | 93% | 100% | 0.49 | 59% |
| ibuprofen | 115 | 5 | 35 | +0.21 | 0.22 | 0.26 | 84% | 100% | 0.60 | 26% |
| salicylic acid | 236 | 10 | 81 | +0.33 | 0.33 | 0.44 | 70% | 98% | 0.72 | 86% |
| aspirin | 31 | 1 | 3 | +0.35 | 0.35 | 0.39 | 52% | 100% | 0.10 | 6% |
| malic acid | 249 | 3 | 40 | +0.36 | 0.38 | 0.51 | 55% | 92% | 0.35 | 55% |
| naproxen | 179 | 6 | 33 | +0.33 | 0.44 | 0.56 | 36% | 94% | 0.32 | 31% |
| citric acid | 164 | 5 | 20 | -0.40 | 0.44 | 0.51 | 26% | 99% | 2.01 | 100% |
| benzoic acid | 559 | 17 | 57 | +0.38 | 0.48 | 0.58 | 47% | 94% | 0.79 | 44% |
| betaine | 271 | 2 | 27 | +0.53 | 0.53 | 0.60 | 19% | 92% | 0.45 | 53% |
| ketoprofen | 120 | 2 | 24 | +0.74 | 0.75 | 0.78 | 1% | 85% | 2.26 | 81% |
| oxalic acid | 24 | 1 | 3 | +1.18 | 1.18 | 1.28 | 0% | 33% | 0.46 | 8% |

Log₁₀ errors: AAD 0.30 = factor 2, 1.0 = factor 10. *Bias* > 0: over-predicts solubility. *Better than ideal*: share of points where openCOSMO-RS is closer to experiment than γ = 1.

### Fusion data used (they set each solute's offset)

| solute | ΔH_fus (kJ/mol) | T_m (K) | bias | source |
|---|---:|---:|---:|---|
| urea | 13.90 | 405.8 | -0.00 | NIST (Kozyro, Dalidovich, et al., 1986, 2) (via Cheméo) |
| thymol | 22.01 | 324.0 | +0.05 | NIST (Chickos, Braton, et al., 1991) (via Cheméo) |
| paraCoumaric_acid | 34.30 | 494.3 | +0.03 | doi:10.1021/acs.jced.6b00361 – Measurement and Correlation of the Solubility of p-Coumaric Acid in Nine Pure a |
| paracetamol | 27.10 | 443.6 | +0.10 | library value |
| ibuprofen | 26.65 | 348.0 | +0.21 | NIST (Gracin and Rasmuson, 2002) (via Cheméo) |
| salicylic acid | 24.60 | 431.8 | +0.33 | NIST (Rabinovich, Sheiman, et al., 1986) (via Cheméo) |
| aspirin | 31.01 | 412.7 | +0.35 | NIST (Perlovich and Bauer-Brandl, 2001) (via Cheméo) |
| malic acid | 33.52 | 402.0 | +0.36 | doi:10.1016/0040-6031(90)80082-a – Ceolin, Szwarc & Lepage, Thermochim. Acta 1990, 158, 347 (DL-malic acid, st |
| naproxen | 31.40 | 427.7 | +0.33 | doi:10.1021/je800920d – Experimental and Theoretical Investigation of the Phase Behavior of Naproxen in Superc |
| citric acid | 59.20 | 424.9 | -0.40 | doi:10.1021/acs.jced.8b00064 – Santaella et al., J. Chem. Eng. Data 2018, 63, 3252 (DSC, anhydrous citric acid |
| benzoic acid | 17.91 | 395.4 | +0.38 | doi:10.1016/j.jct.2013.11.038 – Vapour pressures of selected organic compounds down to 1 mPa, using mass-loss  |
| betaine | 17.98 | 566.2 | +0.53 | doi:10.1021/je500267w – Wang, Zhang & Wang, J. Chem. Eng. Data 2014, 59, 2511: group-contribution estimate (be |
| ketoprofen | 28.23 | 367.4 | +0.74 | NIST (Espitalier, Biscans, et al., 1995) (via Cheméo) |
| oxalic acid | 26.24 | 464.4 | +1.18 | NIST (Wilhoit and Shiao, 1964, 2); ΔH_fus estimated from T_m (Walden's rule, ΔS_fus = 56.5 J/mol/K) (via Chemé |

#### Why the four most biased solutes keep their fusion data (checked December 2026)

Better measured values were searched for; none would be more defensible than the current ones, and the remaining biases come from elsewhere:

* **Malic acid:** measured DSC data (DL-malic acid, stable form I). Water is predicted almost exactly; the bias comes from acetonitrile and DMF mixtures, i.e. from the model.
* **Citric acid:** measured DSC data (59.2 kJ/mol). A second DSC value, 43.92 kJ/mol (onset 428.4 K, RSC J. Mater. Chem. A SI d2ta09456h), would flip the bias to about +0.36 instead of fixing it. The data sets disagree with each other by up to a factor of 4 in the same solvent (ethanol), and one (doi:10.1021/je400838e) is for citric acid monohydrate, a different solid.
* **Betaine:** decomposes on melting, so no measured ΔH_fus exists; the group-contribution estimate is the one the DES literature uses (Abranches et al. 2020).
* **Oxalic acid:** the alternative literature value, 58.158 kJ/mol at 465.26 K (Omar & Ulrich, Cryst. Growth Des. 2006, as tabulated by Schröder et al., Fluid Phase Equilib. 2010, 289, 140), appears to be derived from the aqueous solubility of the dihydrate rather than measured by DSC, and would move the bias to about −0.8. With the current data the ideal solution is close (+0.16), so the +1.18 bias is the model's, mainly in acetone and ethyl acetate.
* Citric acid, oxalic acid and betaine form hydrates; the model always assumes the anhydrous solid. Hydrate solid phases would need their own data and are not modelled.

#### More conformers do not fix the over-prediction of drug solubility (tested December 2026)

openCOSMO-RS 24a takes one conformer per molecule; for species with several, the app uses the one with the lowest COSMO energy. Ketoprofen and ibuprofen (5 conformers each) and naproxen (4) were computed with ORCA and all their benchmark points re-predicted with each conformer (mean log₁₀ bias):

| drug | library (1 conformer) | lowest-energy conformer | range over conformers |
|---|---:|---:|---:|
| ketoprofen | +0.74 | +0.67 | +0.67 to +0.72 |
| ibuprofen | +0.22 | +0.27 | +0.21 to +0.29 |
| naproxen | +0.33 | +0.53 | +0.33 to +0.53 |

Every conformer over-predicts, and choosing the lowest-energy one helps ketoprofen slightly but makes ibuprofen and naproxen worse; the conformer energies lie within 0–2 kJ/mol of each other (10 kJ/mol for two naproxen conformers), i.e. within the method's uncertainty. The over-prediction therefore does not come from the molecular geometry; the per-solvent errors below (acetone and acetonitrile too good, n-hexane far too poor) points to the openCOSMO-RS 24a parameters. The conformer choice still moves predictions by up to a factor of 1.6.

![Parity](figures/parity.png)

![Errors by type](figures/error_by_category.png)

![Bias per solute](figures/bias_by_solute.png)

## Error per pure solvent (solute offsets removed)

Mean log₁₀ error per solvent after subtracting each solute's mean error, so that fusion-data errors cancel: a positive value means the model makes this solvent look like a better solvent than it is.

| solvent | solutes | points | mean centred error | factor |
|---|---:|---:|---:|---:|
| acetone | 8 | 103 | +0.26 | ×1.83 |
| acetonitrile | 5 | 32 | +0.24 | ×1.74 |
| water | 9 | 216 | +0.18 | ×1.50 |
| 2-propanol | 10 | 117 | +0.14 | ×1.39 |
| ethyl acetate | 7 | 86 | +0.09 | ×1.23 |
| 1-octanol | 1 | 5 | -0.01 | ×0.98 |
| ethanol | 12 | 179 | -0.06 | ×0.88 |
| dioxane | 2 | 14 | -0.07 | ×0.86 |
| 1-propanol | 10 | 94 | -0.08 | ×0.84 |
| methanol | 8 | 82 | -0.08 | ×0.83 |
| 1-butanol | 9 | 97 | -0.11 | ×0.78 |
| ethylene glycol | 1 | 1 | -0.37 | ×0.42 |
| n-hexane | 2 | 10 | -1.12 | ×0.08 |

## Largest systematic deviations (mean log₁₀ error per solute + solvent family)

| solute | solvent | points | T (K) | bias | source |
|---|---|---:|---|---:|---|
| oxalic acid | ethyl acetate | 8 | 288–323 | +1.61 | doi:10.1016/j.jct.2014.05.009 |
| naproxen | acetone | 11 | 278–320 | +1.53 | doi:10.1021/acs.jced.8b00536 |
| oxalic acid | acetone | 8 | 288–323 | +1.40 | doi:10.1016/j.jct.2014.05.009 |
| betaine | 2-propanol | 10 | 283–328 | +1.38 | doi:10.1021/je2011659 |
| betaine | 1-butanol | 10 | 283–328 | +1.16 | doi:10.1021/je2011659 |
| citric acid | 1-propanol | 3 | 294–313 | -1.03 | doi:10.1016/j.fluid.2013.05.014 |
| betaine | 1-propanol | 10 | 283–328 | +1.01 | doi:10.1021/je2011659 |
| benzoic acid | ethanol + water | 46 | 278–341 | +1.01 | doi:10.1016/j.fluid.2014.09.013 |
| malic acid | acetonitrile | 7 | 303–333 | +0.98 | doi:10.1016/j.fluid.2011.09.033 |
| salicylic acid | methanol + water | 4 | 298–298 | +0.89 | doi:10.1021/je800475d |
| benzoic acid | water | 81 | 273–366 | +0.86 | doi:10.1016/j.fluid.2012.06.010 |
| benzoic acid | 1-propanol + water | 12 | 304–333 | +0.86 | doi:10.1021/je800507m |

## Best-predicted systems (≥ 3 points)

| solute | solvent | points | T (K) | bias | source |
|---|---|---:|---|---:|---|
| paraCoumaric_acid | ethanol | 17.0 | 293–333 | +0.00 | doi:10.1021/acs.jced.6b00361 |
| citric acid | acetone | 19.0 | 288–333 | -0.00 | doi:10.1021/je101167z |
| paraCoumaric_acid | ethanol + water | 90.0 | 293–333 | -0.00 | doi:10.1021/acs.jced.6b00361 |
| paraCoumaric_acid | methanol | 9.0 | 293–333 | +0.01 | doi:10.1021/acs.jced.6b00361 |
| nan | nan | nan | nan–nan | +nan | doi:nan |
| urea | water | 12.0 | 283–348 | +0.01 | doi:10.1016/j.fluid.2015.11.016 |
| urea | acetonitrile + water | 13.0 | 298–298 | -0.02 | doi:10.1021/je200122b |
| thymol | methanol | 8.0 | 279–313 | +0.02 | doi:10.1016/j.jct.2015.09.010 |

## Solvent ranking (pure solvents)

| solute | T (K) | solvents | Spearman ρ |
|---|---:|---:|---:|
| benzoic acid | 280 | 8 | 0.63 |
| benzoic acid | 285 | 7 | 0.75 |
| benzoic acid | 290 | 9 | 0.57 |
| benzoic acid | 295 | 8 | 0.69 |
| benzoic acid | 300 | 9 | 0.73 |
| benzoic acid | 305 | 8 | 0.79 |
| benzoic acid | 310 | 8 | 0.76 |
| benzoic acid | 315 | 9 | 0.82 |
| benzoic acid | 320 | 9 | 0.82 |
| benzoic acid | 325 | 9 | 0.73 |
| benzoic acid | 330 | 4 | 0.80 |
| betaine | 285 | 6 | 1.00 |
| betaine | 290 | 6 | 1.00 |
| betaine | 295 | 6 | 1.00 |
| betaine | 300 | 6 | 1.00 |
| betaine | 305 | 6 | 1.00 |
| betaine | 310 | 6 | 1.00 |
| betaine | 315 | 6 | 1.00 |
| betaine | 320 | 6 | 1.00 |
| betaine | 325 | 6 | 1.00 |
| betaine | 330 | 6 | 1.00 |
| citric acid | 290 | 5 | -0.30 |
| citric acid | 295 | 6 | -0.37 |
| citric acid | 300 | 5 | -0.30 |
| citric acid | 305 | 9 | 0.23 |
| citric acid | 310 | 7 | 0.36 |
| citric acid | 315 | 8 | 0.14 |
| citric acid | 320 | 7 | 0.29 |
| citric acid | 325 | 7 | 0.36 |
| citric acid | 330 | 7 | 0.32 |
| citric acid | 335 | 7 | 0.32 |
| ibuprofen | 285 | 6 | 0.14 |
| ibuprofen | 290 | 7 | 0.75 |
| ibuprofen | 295 | 7 | 0.75 |
| ibuprofen | 300 | 7 | 0.75 |
| ibuprofen | 305 | 7 | 0.75 |
| ibuprofen | 310 | 7 | 0.61 |
| ibuprofen | 315 | 7 | 0.54 |
| ibuprofen | 320 | 7 | 0.41 |
| malic acid | 305 | 5 | 0.20 |
| malic acid | 310 | 5 | 0.10 |
| malic acid | 315 | 5 | 0.10 |
| malic acid | 320 | 5 | 0.50 |
| malic acid | 325 | 5 | 0.70 |
| malic acid | 330 | 5 | 0.70 |
| malic acid | 335 | 5 | 0.70 |
| naproxen | 280 | 5 | -0.30 |
| naproxen | 285 | 5 | -0.30 |
| naproxen | 290 | 5 | -0.30 |
| naproxen | 295 | 6 | -0.31 |
| naproxen | 300 | 10 | 0.82 |
| naproxen | 305 | 6 | -0.43 |
| naproxen | 310 | 6 | -0.37 |
| naproxen | 315 | 6 | -0.43 |
| naproxen | 320 | 5 | -0.10 |
| paraCoumaric_acid | 295 | 7 | 0.39 |
| paraCoumaric_acid | 300 | 7 | 0.39 |
| paraCoumaric_acid | 305 | 7 | 0.36 |
| paraCoumaric_acid | 310 | 7 | 0.25 |
| paraCoumaric_acid | 315 | 7 | 0.04 |
| paraCoumaric_acid | 320 | 7 | -0.04 |
| paraCoumaric_acid | 325 | 7 | -0.18 |
| paraCoumaric_acid | 330 | 7 | -0.18 |
| paraCoumaric_acid | 335 | 7 | -0.18 |
| paracetamol | 295 | 7 | 0.36 |
| paracetamol | 305 | 7 | 0.36 |
| paracetamol | 315 | 7 | 0.61 |
| paracetamol | 320 | 4 | 0.40 |
| paracetamol | 325 | 7 | 0.64 |
| paracetamol | 330 | 4 | 0.80 |
| paracetamol | 335 | 5 | 1.00 |
| paracetamol | 345 | 5 | 1.00 |
| paracetamol | 355 | 5 | 1.00 |
| salicylic acid | 285 | 8 | 0.71 |
| salicylic acid | 290 | 8 | 0.68 |
| salicylic acid | 295 | 8 | 0.64 |
| salicylic acid | 300 | 9 | 0.72 |
| salicylic acid | 305 | 8 | 0.64 |
| salicylic acid | 310 | 9 | 0.63 |
| salicylic acid | 315 | 8 | 0.64 |
| salicylic acid | 320 | 9 | 0.63 |
| salicylic acid | 325 | 6 | 0.94 |
| salicylic acid | 330 | 6 | 0.49 |
| salicylic acid | 340 | 5 | 0.60 |
| thymol | 280 | 6 | -0.49 |
| thymol | 285 | 6 | -0.49 |
| thymol | 290 | 6 | -0.49 |
| thymol | 295 | 6 | -0.49 |
| thymol | 300 | 6 | -0.26 |
| thymol | 305 | 6 | -0.26 |
| thymol | 310 | 6 | 0.20 |
| thymol | 315 | 6 | 0.43 |

## Data and method

* Source: NIST/TRC ThermoML Archive, searched by InChIKey for 14 library solids (T_m ≥ 285 K); 728 records read. Points were kept when the measured property is the liquid-phase amount of a component coexisting with its own crystal, all other components are in the library, and the solvent composition is fully specified. Mass fractions and molalities were converted to mole fractions; mixed-solvent compositions on a solute-free basis.
* Skipped data sets (counts of points/sets): solvent component not in the library: 97, solute not in the library: 1167, several solid phases in the data set: 15.
* 0 points could not be predicted (solver did not converge) and are excluded from the statistics.
* Choline chloride is a formula unit in the data and two COSMO species (choline⁺, Cl⁻) in the model; predictions are converted to formula units before comparison.
* Fusion data are the library values the app uses (see the Compound library page); errors in ΔH_fus and T_m shift all solvents of a solute equally, which shows up as a per-solute bias.
* Reproduce: `.venv/bin/python -m benchmarks.accuracy all` (downloads are cached in `benchmarks/cache/`).

## References

| DOI | year | points | solutes | title |
|---|---|---:|---|---|
| [10.1021/acs.jced.8b00025](https://doi.org/10.1021/acs.jced.8b00025) | 2018 | 342 | benzoic acid | Solubility Measurement and Thermodynamic Modeling of Benzoic Acid in Monosolvents and Binary Mixtures |
| [10.1021/je2011659](https://doi.org/10.1021/je2011659) | 2012 | 270 | betaine | Solubility and Solution Thermodynamics of Betaine in Different Pure Solvents and Binary Mixtures |
| [10.1016/j.jct.2015.02.002](https://doi.org/10.1016/j.jct.2015.02.002) | 2015 | 198 | malic acid | Thermodynamic models for determination of the solubility of DL-malic acid in methanol plus (acetonitrile, N,N-dimethylformamide, isopropyl alcohol) binary solvent mixtures |
| [10.1021/acs.jced.6b00361](https://doi.org/10.1021/acs.jced.6b00361) | 2016 | 153 | paraCoumaric_acid | Measurement and Correlation of the Solubility of p-Coumaric Acid in Nine Pure and Water + Ethanol Mixed Solvents at Temperatures from 293.15 to 333.15 K |
| [10.1021/acs.jced.7b00118](https://doi.org/10.1021/acs.jced.7b00118) | 2017 | 85 | paracetamol | Pressurized-Synthetic Methodology for Solubility Determination at Elevated Temperatures with Application to Paracetamol in Pure Solvents |
| [10.1016/j.fluid.2011.09.033](https://doi.org/10.1016/j.fluid.2011.09.033) | 2012 | 70 | citric acid, malic acid | Solubility of citric, malonic, and malic acids in different solvents from 303.2 to  333.2 K |
| [10.1021/acs.jced.5b00746](https://doi.org/10.1021/acs.jced.5b00746) | 2016 | 69 | aspirin, benzoic acid | Solubility of Benzoic Acid and Aspirin in Pure Solvents Using Focused Beam Reflective Measurement |
| [10.1021/je9002866](https://doi.org/10.1021/je9002866) | 2010 | 65 | ketoprofen | Solution Thermodynamics of Ketoprofen in Ethanol + Water Cosolvent Mixtures |
| [10.1021/je101167z](https://doi.org/10.1021/je101167z) | 2011 | 57 | citric acid | Solubilities of 3-Carboxy-3-hydroxypentanedioic Acid in Ethanol, Butan-1-ol, Water, Acetone, and Methylbenzene |
| [10.1016/j.fluid.2012.02.009](https://doi.org/10.1016/j.fluid.2012.02.009) | 2012 | 55 | naproxen | Solubility of naproxen in ethyl acetate + ethanol mixtures at several temperatures and correlation with the Jouyban-Acree model |
| [10.1016/j.fluid.2010.03.031](https://doi.org/10.1016/j.fluid.2010.03.031) | 2010 | 55 | ketoprofen | Thermodynamic analysis of the solubility of ketoprofen in some propylene glycol + water cosolvent mixtures |
| [10.1021/je8008039](https://doi.org/10.1021/je8008039) | 2009 | 50 | naproxen | Solubility of (+)-(S)-2-(6-Methoxynaphthalen-2-yl) Propanoic Acid in Acetone, Methanol, Ethanol, Propan-2-ol, and Ethyl Ethanoate at Temperatures between (278 and 320) K |
| [10.1021/je300980k](https://doi.org/10.1021/je300980k) | 2012 | 48 | salicylic acid | Solubility of 2-Hydroxybenzoic Acid in Water, 1-Propanol, 2-Propanol, and 2-Propanone at (298.2 to 338.2) K and Their Aqueous Binary Mixtures at 298.2 K |
| [10.1021/je100255z](https://doi.org/10.1021/je100255z) | 2010 | 48 | ibuprofen | Solubilities of Ibuprofen in Different Pure Solvents |
| [10.1016/j.jct.2015.09.010](https://doi.org/10.1016/j.jct.2015.09.010) | 2016 | 48 | thymol | Solubility and solution thermodynamics of thymol in six pure organic solvents |
| [10.1021/je060134d](https://doi.org/10.1021/je060134d) | 2006 | 45 | salicylic acid | Solubility and Melting Properties of Salicylic Acid |
| [10.1021/je400838e](https://doi.org/10.1021/je400838e) | 2014 | 44 | citric acid | Solubility of 2-Hydroxypropane-1,2,3-tricarboxylic Acid Monohydrate in Different Binary Solvents from (278.15 to 303.15) K |
| [10.1021/je800475d](https://doi.org/10.1021/je800475d) | 2009 | 43 | salicylic acid | Solubilities of Salicylic Acid in Pure Solvents and Binary Mixtures Containing Cosolvent |
| [10.1016/j.fluid.2007.07.076](https://doi.org/10.1016/j.fluid.2007.07.076) | 2007 | 40 | ibuprofen, naproxen | Thermodynamic study of the solubility of ibuprofen and naproxen in some ethanol + propylene glycol mixtures |
| [10.1021/je800507m](https://doi.org/10.1021/je800507m) | 2008 | 40 | benzoic acid | Solubility of Benzoic Acid in Aqueous Solutions Containing Ethanol or N-Propanol |
| [10.1016/j.fluid.2014.02.034](https://doi.org/10.1016/j.fluid.2014.02.034) | 2014 | 40 | naproxen | The determination and correlation of the solubility of naproxen in acetone and water mixtures |
| [10.1021/je400819z](https://doi.org/10.1021/je400819z) | 2014 | 36 | ibuprofen | Effect of Solvent Composition and Temperature on the Solubility of Ibuprofen in Aqueous Ethanol |
| [10.1021/je7004962](https://doi.org/10.1021/je7004962) | 2008 | 33 | salicylic acid | Solubility of Salicylic Acid in Water, Ethanol, Carbon Tetrachloride, Ethyl Acetate, and Xylene |
| [10.1016/j.jct.2012.09.006](https://doi.org/10.1016/j.jct.2012.09.006) | 2013 | 27 | salicylic acid | Solubility of salicylic acid in pure alcohols at different temperatures |
| [10.1016/j.fluid.2014.09.013](https://doi.org/10.1016/j.fluid.2014.09.013) | 2014 | 27 | benzoic acid | Solubility of (+)-Catechin in Water and Water-Ethanol Mixtures within the Temperature Range 277.6 to 331.2 K: Fundamental Data to Design Polyphenol Extraction Processes |
| [10.1016/j.fluid.2013.05.014](https://doi.org/10.1016/j.fluid.2013.05.014) | 2013 | 26 | citric acid | Solubility of citric acid in water, ethanol, n-propanol and in mixtures of ethanol + water |
| [10.1016/j.fluid.2010.06.021](https://doi.org/10.1016/j.fluid.2010.06.021) | 2010 | 25 | benzoic acid | Solubility of benzoic acid in acetone, 2-propanol, acetic acid and cyclohexane: Experimental measurement and thermodynamic modeling |
| [10.1016/j.jct.2014.05.009](https://doi.org/10.1016/j.jct.2014.05.009) | 2014 | 24 | oxalic acid | An odd-even effect on solubility of dicarboxylic acids in organic solvents |
| [10.1016/j.fluid.2012.06.010](https://doi.org/10.1016/j.fluid.2012.06.010) | 2012 | 19 | benzoic acid | Solubility of chlocyphos in different solvents |
| [10.1016/j.fluid.2014.06.017](https://doi.org/10.1016/j.fluid.2014.06.017) | 2014 | 16 | malic acid | Solubility of DL-malic acid in water, ethanol and in mixtures of ethanol + water |
| [10.1021/acs.jced.7b00665](https://doi.org/10.1021/acs.jced.7b00665) | 2018 | 15 | salicylic acid | Determination and Correlation of Solubility and Thermodynamic Properties of trans-Cinnamyl Alcohol in Pure and Binary Solvents from 253.15 K to 293.15 K |
| [10.1021/je200122b](https://doi.org/10.1021/je200122b) | 2011 | 13 | urea | Solubility of Urea in Acetonitrile Water Mixtures and Liquid Liquid Phase Separation of Urea-Saturated Acetonitrile Water Mixtures |
| [10.1021/je7004038](https://doi.org/10.1021/je7004038) | 2008 | 12 | benzoic acid | Solubility of Imidacloprid in Different Solvents |
| [10.1016/j.fluid.2016.05.012](https://doi.org/10.1016/j.fluid.2016.05.012) | 2016 | 12 | paracetamol | Aqueous solubility of acetaminophen in the presence of 1-hexyl-3- methyl imidazolium bromide, ionic liquid as co-solvent |
| [10.1021/acs.jced.6b00957](https://doi.org/10.1021/acs.jced.6b00957) | 2017 | 10 | salicylic acid | Measurement and Correlation of the Solubility of 2,6-Dihydroxybenzoic Acid in Alcohols and Binary Solvents |
| [10.1021/acs.jced.8b00536](https://doi.org/10.1021/acs.jced.8b00536) | 2018 | 9 | naproxen | Solubilities of Organic Semiconductors and Nonsteroidal Anti-inflammatory Drugs in Pure and Mixed Organic Solvents: Measurement and Modeling with Hansen Solubility Parameter |
| [10.1021/acs.jced.8b00888](https://doi.org/10.1021/acs.jced.8b00888) | 2019 | 9 | benzoic acid | Measurement and Correlation of the Solubility of Tetramethylpyrazine in Nine Monosolvents and Two Binary Solvent Systems |
| [10.1021/je900769d](https://doi.org/10.1021/je900769d) | 2010 | 9 | benzoic acid, salicylic acid | Solubility of Benzoic and Salicylic Acids in Subcritical Water at Temperatures Ranging from (298 to 473) K |
| [10.1021/acs.jced.7b00206](https://doi.org/10.1021/acs.jced.7b00206) | 2017 | 9 | paracetamol | Solid Liquid Phase Equilibrium of N,N'-Piperazinebis(neopentylglycol)phosphoramidate in Selected Solvents from T = (293.15 to 333.15) K |
| [10.1016/j.jct.2019.03.015](https://doi.org/10.1016/j.jct.2019.03.015) | 2019 | 8 | benzoic acid | Solubility and vapor pressure data of bioactive 6-(acetylamino)-N-(5-ethyl-1,3,4-thiadiazol-2-yl) hexanamide |
| [10.1021/acs.jced.6b01044](https://doi.org/10.1021/acs.jced.6b01044) | 2017 | 8 | paraCoumaric_acid | Determination and Thermodynamic Modeling of Solid Liquid Phase Equilibrium for Esomeprazole Sodium in Monosolvents and in the (Ethanol + Ethyl Acetate) Binary Solvent Mixtures |
| [10.1016/j.jct.2016.06.011](https://doi.org/10.1016/j.jct.2016.06.011) | 2016 | 8 | benzoic acid | Solid-liquid equilibrium and phase diagram for the ternary (2-naphthaldehyde + o-phthalic anhydride + 1,4-dioxane) system |
| [10.1021/je501111d](https://doi.org/10.1021/je501111d) | 2015 | 7 | urea | Measurement and Correlation of the Solubility for 4,4'-Diaminodiphenylmethane in Different Solvents |
| [10.1021/je101163y](https://doi.org/10.1021/je101163y) | 2011 | 7 | ibuprofen | Phase Equilibria of the System Drug + Water |
| [10.1021/je4008525](https://doi.org/10.1021/je4008525) | 2013 | 7 | paracetamol | Solubilization Behavior of Paracetamol in Transcutol Water Mixtures at (298.15 to 333.15) K |
| [10.1016/j.fluid.2018.01.017](https://doi.org/10.1016/j.fluid.2018.01.017) | 2018 | 6 | paracetamol | Experimental determination and correlation of acetaminophen solubility in aqueous solutions of choline chloride based deep eutectic solvents at various temperatures |
| [10.1021/acs.jced.6b00464](https://doi.org/10.1021/acs.jced.6b00464) | 2017 | 6 | benzoic acid | Measurement and Modeling of Solid Liquid Equilibrium of para-tert-Butylbenzoic Acid in Acetic Acid/Methanol + Water and Acetic Acid + para-tert-Butyltoluene Binary Systems at Various Temperatures |
| [10.1021/acs.jced.8b01181](https://doi.org/10.1021/acs.jced.8b01181) | 2019 | 5 | benzoic acid | Binary Solid-Liquid Solubility Determination and Model Correlation of Quizalofop-p-ethyl in Different Pure Solvents |
| [10.1016/j.fluid.2012.11.023](https://doi.org/10.1016/j.fluid.2012.11.023) | 2013 | 5 | benzoic acid | Determination and modeling of aqueous solubility of 4-position substituted  benzoic acid compounds in a high-temperature solution |
| [10.1016/j.fluid.2007.03.029](https://doi.org/10.1016/j.fluid.2007.03.029) | 2007 | 5 | naproxen | Solubility of naproxen in several organic solvents at different temperatures |
| [10.1021/je400602s](https://doi.org/10.1021/je400602s) | 2013 | 5 | benzoic acid | Solubility of 2,2',6,6'-Tetrabromo-4,4'-isopropylidene Phenol in Aqueous Pollutant Solutions |
| [10.1021/acs.jced.6b00617](https://doi.org/10.1021/acs.jced.6b00617) | 2017 | 5 | salicylic acid | Solubility of 4-Methylsulfonylacetophenone in Nine Pure Solvents and (Ethyl Acetate + n-Hexane) Binary Solvent Mixtures from 278.15 K to 328.15 K |
| [10.1021/acs.jced.7b00238](https://doi.org/10.1021/acs.jced.7b00238) | 2017 | 4 | salicylic acid | Solubility of Benzoin in Six Monosolvents and in Some Binary Solvent Mixtures at Various Temperatures |
| [10.1021/je5011455](https://doi.org/10.1021/je5011455) | 2015 | 4 | ibuprofen | Solid-Liquid Phase Equilibrium and Ternary Phase Diagrams of Ibuprofen-Nicotinamide Cocrystals in Ethanol and Ethanol/Water Mixtures at (298.15 and 313.15) K |
| [10.1016/j.jct.2013.02.013](https://doi.org/10.1016/j.jct.2013.02.013) | 2013 | 4 | paraCoumaric_acid | Solubilities of p-coumaric and caffeic acid in ionic liquids and organic solvents |
| [10.1021/acs.jced.8b01226](https://doi.org/10.1021/acs.jced.8b01226) | 2019 | 4 | benzoic acid | Solubility, Model Correlation, and Solvent Effect of 2-Amino-3-methylbenzoic Acid in 12 Pure Solvents |
| [10.1021/acs.jced.5b00293](https://doi.org/10.1021/acs.jced.5b00293) | 2015 | 3 | urea | (Solid + Liquid) Phase Equilibrium in the Aqueous Ternary System NaH2PO4 + CO(NH2)2 + H2O at (308.15, 328.15, and 348.15) K |
| [10.1021/acs.jced.8b01265](https://doi.org/10.1021/acs.jced.8b01265) | 2019 | 3 | benzoic acid | Equilibrium Solubility, Model Correlation, and Solvent Effect of Indole-3-acetic Acid in Twelve Pure Solvents |
| [10.1021/acs.jced.8b00064](https://doi.org/10.1021/acs.jced.8b00064) | 2018 | 2 | citric acid | Phase Equilibrium Behavior in Mixtures Containing Tributyl Citrate, Citric Acid, Butan-1-ol, and Water |
| [10.1016/j.fluid.2018.07.016](https://doi.org/10.1016/j.fluid.2018.07.016) | 2018 | 1 | urea | Solid-liquid phase equilibria in aqueous solutions of four common fertilizers at 303.2 K and atmospheric pressure |
| [10.1016/j.fluid.2015.11.016](https://doi.org/10.1016/j.fluid.2015.11.016) | 2016 | 1 | urea | Phase diagrams of Na2SO4-MgSO4-CO(NH2)2-H2O system at 60 C and their application |
| [10.1016/j.fluid.2015.07.004](https://doi.org/10.1016/j.fluid.2015.07.004) | 2016 | 1 | betaine | Compatible solutes: Thermodynamic properties relevant for effective protection against osmotic stress |
