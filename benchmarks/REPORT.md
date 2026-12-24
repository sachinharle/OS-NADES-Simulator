# OS-NADES accuracy benchmark

Predicted solid solubilities (openCOSMO-RS 24a, library σ-surfaces and fusion data, iterative SLE) compared with **every** experimental solubility data set in the NIST/TRC ThermoML Archive for the library's solid compounds whose solvent components are all in the library. Nothing was hand-picked or tuned; one physically implausible data set is excluded, with its reason, under *Data and method*.

## Headline

* **6119 data points** from **126 papers**, 884 solute–solvent systems, 32 solutes, 273–423 K.
* Typical error (mean |log₁₀ x_pred/x_exp|): **0.40**, i.e. a factor of **2.5**; RMSE 0.54 log units; mean bias +0.23.
* **52%** of points are within a factor of 2, **94%** within a factor of 10.
* The ideal-solution model (γ = 1, same fusion data) has AAD 0.59; openCOSMO-RS is closer than ideal for **51%** of points.
* Removing each solute's constant offset (an error in its fusion data shifts all its solvents equally) leaves AAD **0.29** (factor 2.0): this is the error of the activity-coefficient model itself, i.e. how well it ranks and scales solvents for one solute.
* Ranking of pure solvents for a given solute (what screening needs): median Spearman ρ = **0.40** over 254 solute/temperature groups with ≥ 4 solvents; **0.47** for the 181 groups whose measured solubilities span at least a factor of 3. Solvents within a factor of ~1.5 of each other (e.g. the C1–C4 alcohols) are often mis-ordered.


## What is and is not covered

* **No deep eutectic solvent was benchmarked.** ThermoML holds no solubility data of the library's compounds in choline chloride (or other) NADES: the one DES paper it lists for paracetamol (doi:10.1016/j.fluid.2018.01.017) is archived with its water data only. NADES predictions remain unvalidated by this benchmark; the known COSMO-RS over-stabilisation of salts (see docs/THEORY.md) applies.
* Phase diagrams of two solid-formers (eutectics, including the type V thymol, menthol and fatty acid systems) are scored separately in [EUTECTICS.md](EUTECTICS.md).
* Coverage is limited by the library: data sets of the benchmarked solutes were skipped when a solvent component was missing. Most frequent missing components (number of papers with data that adding them would unlock): sodium chloride (2), potassium chloride (2), potassium sulfate (2), sodium sulfate (2), diethylene glycol (2), amyl acetate (2), sodium dihydrogen phosphate (2), isobutyl acetate (2), 2-oxepanone (2), R-10 (2).
* Data per solute are uneven (adipic acid 836, benzoic acid 769, succinic acid 679, glutaric acid 354, betaine 271, salicylic acid 268, malic acid 256, indomethacin 226, naproxen 193, paraCoumaric_acid 183, sulfadiazine 179, citric acid 171, syringic acid 159, dodecanoic acid 155, ibuprofen 139, paracetamol 133, theophylline 126, ketoprofen 125, vanillic acid 124, gallic acid 123, benzocaine 78, phenacetin 77, octadecanoic acid 72, cinnamic acid 66, mefenamic acid 56, salicylamide 54, coumarin 53, thymol 48, aspirin 43, urea 36, caffeine 35, oxalic acid 32 points); a few mixed-solvent studies contribute most points for betaine, malic and citric acid.

## By solvent type

| group | points | papers | systems | bias (log₁₀) | AAD (log₁₀) | RMSE (log₁₀) | within ×2 | within ×10 | ideal AAD | better than ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| pure organic solvent | 2393 | 79 | 219 | +0.21 | 0.41 | 0.57 | 52% | 92% | 0.45 | 42% |
| water | 380 | 50 | 20 | +0.09 | 0.55 | 0.73 | 45% | 86% | 1.52 | 92% |
| organic mixtures | 1935 | 22 | 312 | +0.28 | 0.36 | 0.45 | 51% | 98% | 0.26 | 35% |
| aqueous mixtures | 1411 | 30 | 333 | +0.25 | 0.39 | 0.52 | 53% | 93% | 1.04 | 77% |

## By solute

| group | points | papers | systems | bias (log₁₀) | AAD (log₁₀) | RMSE (log₁₀) | within ×2 | within ×10 | ideal AAD | better than ideal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| urea | 36 | 6 | 17 | -0.00 | 0.03 | 0.05 | 100% | 100% | 0.29 | 92% |
| thymol | 48 | 1 | 6 | +0.05 | 0.07 | 0.09 | 100% | 100% | 0.11 | 71% |
| paracetamol | 133 | 5 | 8 | +0.06 | 0.16 | 0.23 | 88% | 100% | 0.45 | 53% |
| paraCoumaric_acid | 183 | 3 | 19 | -0.01 | 0.18 | 0.27 | 79% | 100% | 0.66 | 86% |
| glutaric acid | 354 | 8 | 37 | +0.18 | 0.18 | 0.26 | 86% | 99% | 0.16 | 20% |
| ibuprofen | 139 | 5 | 38 | +0.19 | 0.19 | 0.24 | 87% | 100% | 0.50 | 22% |
| vanillic acid | 124 | 2 | 17 | -0.15 | 0.24 | 0.29 | 63% | 100% | 0.61 | 73% |
| dodecanoic acid | 155 | 2 | 11 | +0.22 | 0.26 | 0.32 | 64% | 100% | 0.17 | 10% |
| aspirin | 43 | 1 | 4 | +0.26 | 0.26 | 0.33 | 65% | 100% | 0.08 | 16% |
| cinnamic acid | 66 | 1 | 6 | +0.27 | 0.27 | 0.28 | 58% | 100% | 0.15 | 17% |
| syringic acid | 159 | 2 | 18 | +0.09 | 0.28 | 0.46 | 74% | 93% | 0.46 | 70% |
| octadecanoic acid | 72 | 1 | 9 | +0.29 | 0.29 | 0.37 | 62% | 100% | 0.11 | 12% |
| phenacetin | 77 | 1 | 7 | +0.30 | 0.30 | 0.35 | 61% | 100% | 0.24 | 40% |
| salicylic acid | 268 | 10 | 84 | +0.27 | 0.31 | 0.42 | 73% | 99% | 0.68 | 85% |
| succinic acid | 679 | 14 | 82 | +0.24 | 0.32 | 0.41 | 58% | 100% | 0.28 | 44% |
| salicylamide | 54 | 1 | 6 | +0.28 | 0.33 | 0.36 | 37% | 100% | 0.54 | 52% |
| benzocaine | 78 | 1 | 6 | +0.35 | 0.35 | 0.37 | 38% | 100% | 0.31 | 33% |
| malic acid | 256 | 3 | 41 | +0.35 | 0.37 | 0.51 | 56% | 93% | 0.35 | 57% |
| theophylline | 126 | 3 | 27 | +0.35 | 0.39 | 0.44 | 38% | 100% | 0.50 | 52% |
| adipic acid | 836 | 16 | 88 | +0.31 | 0.41 | 0.53 | 47% | 97% | 0.29 | 45% |
| naproxen | 193 | 6 | 37 | +0.30 | 0.42 | 0.54 | 40% | 95% | 0.39 | 32% |
| citric acid | 171 | 5 | 21 | -0.39 | 0.43 | 0.50 | 29% | 99% | 1.99 | 100% |
| benzoic acid | 769 | 29 | 89 | +0.15 | 0.51 | 0.63 | 44% | 91% | 0.69 | 44% |
| betaine | 271 | 2 | 27 | +0.53 | 0.53 | 0.60 | 19% | 92% | 0.45 | 53% |
| indomethacin | 226 | 5 | 79 | +0.48 | 0.58 | 0.72 | 31% | 83% | 1.38 | 71% |
| gallic acid | 123 | 6 | 14 | -0.55 | 0.61 | 0.83 | 51% | 68% | 2.42 | 100% |
| sulfadiazine | 179 | 4 | 36 | +0.48 | 0.65 | 0.86 | 28% | 79% | 0.81 | 58% |
| ketoprofen | 125 | 2 | 25 | +0.73 | 0.74 | 0.77 | 1% | 86% | 2.30 | 82% |
| coumarin | 53 | 1 | 6 | +0.92 | 0.92 | 0.99 | 8% | 43% | 1.24 | 100% |
| caffeine | 35 | 2 | 6 | +0.78 | 0.94 | 1.05 | 14% | 46% | 1.13 | 49% |
| mefenamic acid | 56 | 2 | 9 | -0.36 | 0.94 | 1.14 | 0% | 62% | 0.43 | 12% |
| oxalic acid | 32 | 1 | 4 | +1.01 | 1.01 | 1.13 | 3% | 50% | 0.42 | 9% |

Log₁₀ errors: AAD 0.30 = factor 2, 1.0 = factor 10. *Bias* > 0: over-predicts solubility. *Better than ideal*: share of points where openCOSMO-RS is closer to experiment than γ = 1.

### Fusion data used (they set each solute's offset)

| solute | ΔH_fus (kJ/mol) | T_m (K) | bias | source |
|---|---:|---:|---:|---|
| urea | 13.90 | 405.8 | -0.00 | NIST (Kozyro, Dalidovich, et al., 1986, 2) (via Cheméo) |
| thymol | 22.01 | 324.0 | +0.05 | NIST (Chickos, Braton, et al., 1991) (via Cheméo) |
| paracetamol | 27.10 | 443.6 | +0.06 | library value |
| paraCoumaric_acid | 34.30 | 494.3 | -0.01 | doi:10.1021/acs.jced.6b00361 – Measurement and Correlation of the Solubility of p-Coumaric Acid in Nine Pure a |
| glutaric acid | 20.90 | 371.0 | +0.18 | NIST (Acree, 1991) (via Cheméo) |
| ibuprofen | 26.65 | 348.0 | +0.19 | NIST (Gracin and Rasmuson, 2002) (via Cheméo) |
| vanillic acid | 32.80 | 484.9 | -0.15 | doi:10.1021/acs.jced.5b00619 – Measurement and Correlation of the Solubility of Vanillic Acid in Eight Pure an |
| dodecanoic acid | 37.83 | 317.5 | +0.22 | Pontes et al., Fluid Phase Equilib. 2017 (as compiled by Teixeira et al., Ind. Eng. Chem. Res. 2023, doi:10.10 |
| aspirin | 31.01 | 412.7 | +0.26 | NIST (Perlovich and Bauer-Brandl, 2001) (via Cheméo) |
| cinnamic acid | 22.60 | 404.8 | +0.27 | NIST (Sharma, Jamwal, et al., 2004) (via Cheméo) |
| syringic acid | 33.70 | 480.3 | +0.09 | NIST (Queimada, Mota, et al., 2009) (via Cheméo) |
| octadecanoic acid | 61.36 | 343.7 | +0.29 | Pontes et al., Fluid Phase Equilib. 2017 (as compiled by Teixeira et al., Ind. Eng. Chem. Res. 2023, doi:10.10 |
| phenacetin | 30.00 | 409.6 | +0.30 | NIST (Vecchio and Tomassetti, 2009) (via Cheméo) |
| salicylic acid | 24.60 | 431.8 | +0.27 | NIST (Rabinovich, Sheiman, et al., 1986) (via Cheméo) |
| succinic acid | 32.95 | 457.0 | +0.24 | NIST (Cingolani and Berchiesi, 1974) (via Cheméo) |
| salicylamide | 29.00 | 411.9 | +0.28 | doi:10.1021/je060178m – Solubility and Melting Properties of Salicylamide (via Cheméo) |
| benzocaine | 23.56 | 362.8 | +0.35 | NIST (Acree, 1991) (via Cheméo) |
| malic acid | 33.52 | 402.0 | +0.35 | doi:10.1016/0040-6031(90)80082-a – Ceolin, Szwarc & Lepage, Thermochim. Acta 1990, 158, 347 (DL-malic acid, st |
| theophylline | 28.92 | 545.2 | +0.35 | doi:10.1021/acs.jced.7b00065 – Measurement and Correlation of Solubility of Theobromine, Theophylline, and Caf |
| adipic acid | 34.85 | 425.5 | +0.31 | NIST (Cingolani and Berchiesi, 1974) (via Cheméo) |
| naproxen | 31.40 | 427.7 | +0.30 | doi:10.1021/je800920d – Experimental and Theoretical Investigation of the Phase Behavior of Naproxen in Superc |
| citric acid | 59.20 | 424.9 | -0.39 | doi:10.1021/acs.jced.8b00064 – Santaella et al., J. Chem. Eng. Data 2018, 63, 3252 (DSC, anhydrous citric acid |
| benzoic acid | 17.91 | 395.4 | +0.15 | doi:10.1016/j.jct.2013.11.038 – Vapour pressures of selected organic compounds down to 1 mPa, using mass-loss  |
| betaine | 17.98 | 566.2 | +0.53 | doi:10.1021/je500267w – Wang, Zhang & Wang, J. Chem. Eng. Data 2014, 59, 2511: group-contribution estimate (be |
| indomethacin | 37.93 | 433.1 | +0.48 | doi:10.1016/j.jct.2015.01.015 – (Solid + liquid) phase diagram for (indomethacin + nicotinamide)- methanol or  |
| gallic acid | 65.50 | 533.1 | -0.55 | doi:10.1016/j.fluid.2017.09.021 – Thermodynamic modeling studies of aqueous solubility of caffeine, gallic aci |
| sulfadiazine | 44.30 | 532.7 | +0.48 | NIST (Martínez, Ávila, et al., 2003) (via Cheméo) |
| ketoprofen | 28.23 | 367.4 | +0.73 | NIST (Espitalier, Biscans, et al., 1995) (via Cheméo) |
| coumarin | 18.63 | 342.3 | +0.92 | Matos et al., J. Phys. Chem. B 2009, doi:10.1021/jp9026942 (as compiled by Teixeira et al., Ind. Eng. Chem. Re |
| caffeine | 19.44 | 509.1 | +0.78 | doi:10.1021/acs.jced.7b00065 – Measurement and Correlation of Solubility of Theobromine, Theophylline, and Caf |
| mefenamic acid | 38.25 | 503.6 | -0.36 | NIST (Romero, Bustamante, et al., 2004) (via Cheméo) |
| oxalic acid | 26.24 | 464.4 | +1.01 | NIST (Wilhoit and Shiao, 1964, 2); ΔH_fus estimated from T_m (Walden's rule, ΔS_fus = 56.5 J/mol/K) (via Chemé |

#### Why the most biased solutes keep their fusion data (checked December 2026)

Better measured values were searched for; none would be more defensible than the current ones, and the remaining biases come from elsewhere:

* **Malic acid:** measured DSC data (DL-malic acid, stable form I). Water is predicted almost exactly; the bias comes from acetonitrile and DMF mixtures, i.e. from the model.
* **Citric acid:** measured DSC data (59.2 kJ/mol). A second DSC value, 43.92 kJ/mol (onset 428.4 K, RSC J. Mater. Chem. A SI d2ta09456h), would flip the bias to about +0.36 instead of fixing it. The data sets disagree with each other by up to a factor of 4 in the same solvent (ethanol), and one (doi:10.1021/je400838e) is for citric acid monohydrate, a different solid.
* **Betaine:** decomposes on melting, so no measured ΔH_fus exists; the group-contribution estimate is the one the DES literature uses (Abranches et al. 2020).
* **Oxalic acid:** the alternative literature value, 58.158 kJ/mol at 465.26 K (Omar & Ulrich, Cryst. Growth Des. 2006, as tabulated by Schröder et al., Fluid Phase Equilib. 2010, 289, 140), appears to be derived from the aqueous solubility of the dihydrate rather than measured by DSC, and would move the bias to about −0.8. With the current data the ideal solution is close (+0.16), so the +1.18 bias is the model's, mainly in acetone and ethyl acetate.
* **Caffeine, gallic acid, sulfadiazine** (added December 2026, checked the same way): their errors depend on the solvent, which fusion data cannot cause, since these shift every solvent equally. Caffeine is predicted slightly low in water (−0.26) but ×8–25 too high in alcohols, acetone and ethyl acetate. The stored data are for form I; room-temperature caffeine is form II, but its II → I transition (414–426 K, 0.94–0.96 kJ/mol, NIST WebBook) changes the prediction by only about −0.04. Gallic acid is ×25 too low in water but within ×1.3 in ethanol + water with the same data, and sulfadiazine is ×6–400 too high in organic solvents but too low in water: errors of the activity-coefficient model.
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
| DMF | 1 | 6 | +0.91 | ×8.10 |
| acetone | 19 | 259 | +0.39 | ×2.48 |
| ethyl acetate | 18 | 190 | +0.32 | ×2.09 |
| 2-propanol | 20 | 198 | +0.22 | ×1.66 |
| acetonitrile | 7 | 42 | +0.22 | ×1.64 |
| cyclohexanone | 3 | 98 | +0.20 | ×1.57 |
| methyl acetate | 3 | 26 | +0.18 | ×1.51 |
| ethanol | 28 | 339 | +0.06 | ×1.14 |
| 1-octanol | 1 | 5 | +0.02 | ×1.05 |
| methanol | 23 | 218 | +0.01 | ×1.02 |
| tetrahydrofuran | 3 | 25 | -0.00 | ×0.99 |
| 1-propanol | 21 | 201 | -0.01 | ×0.97 |
| isopentanol | 3 | 32 | -0.02 | ×0.94 |
| water | 20 | 380 | -0.04 | ×0.92 |
| dioxane | 2 | 14 | -0.07 | ×0.86 |
| 1-butanol | 17 | 199 | -0.07 | ×0.84 |
| 1-hexanol | 3 | 29 | -0.14 | ×0.73 |
| cyclohexanol | 2 | 33 | -0.16 | ×0.69 |
| isobutanol | 7 | 71 | -0.18 | ×0.65 |
| 1-pentanol | 5 | 53 | -0.24 | ×0.58 |
| acetic acid | 7 | 141 | -0.28 | ×0.52 |
| chloroform | 4 | 32 | -0.35 | ×0.44 |
| n-hexane | 6 | 43 | -0.49 | ×0.32 |
| ethylene glycol | 3 | 11 | -0.63 | ×0.24 |
| cyclohexane | 6 | 49 | -0.72 | ×0.19 |
| n-heptane | 3 | 8 | -1.05 | ×0.09 |
| toluene | 4 | 71 | -1.26 | ×0.06 |

## Largest systematic deviations (mean log₁₀ error per solute + solvent family)

| solute | solvent | points | T (K) | bias | source |
|---|---|---:|---|---:|---|
| sulfadiazine | acetone | 6 | 294–318 | +2.63 | doi:10.1021/je900742p |
| mefenamic acid | water | 3 | 313–323 | -2.16 | doi:10.1021/je400714f |
| mefenamic acid | n-heptane | 6 | 298–323 | -1.76 | doi:10.1021/je400714f |
| mefenamic acid | n-hexane | 6 | 298–323 | -1.74 | doi:10.1021/je400714f |
| sulfadiazine | ethanol | 6 | 294–318 | +1.73 | doi:10.1021/je900742p |
| oxalic acid | ethyl acetate | 8 | 288–323 | +1.61 | doi:10.1016/j.jct.2014.05.009 |
| adipic acid | toluene | 14 | 298–333 | -1.55 | doi:10.1021/je8006887 |
| naproxen | acetone | 11 | 278–320 | +1.53 | doi:10.1021/acs.jced.8b00536 |
| mefenamic acid | cyclohexane | 6 | 298–323 | -1.49 | doi:10.1021/je400714f |
| sulfadiazine | 2-propanol | 6 | 294–318 | +1.49 | doi:10.1021/je900742p |
| oxalic acid | acetone | 8 | 288–323 | +1.40 | doi:10.1016/j.jct.2014.05.009 |
| caffeine | ethanol | 5 | 288–328 | +1.39 | doi:10.1021/acs.jced.7b00065 |

## Best-predicted systems (≥ 3 points)

| solute | solvent | points | T (K) | bias | source |
|---|---|---:|---|---:|---|
| paraCoumaric_acid | ethanol | 17.0 | 293–333 | +0.00 | doi:10.1021/acs.jced.6b00361 |
| succinic acid | methanol | 9.0 | 286–324 | +0.00 | doi:10.1021/acs.jced.7b00255 |
| citric acid | acetone | 19.0 | 288–333 | -0.00 | doi:10.1021/je101167z |
| syringic acid | methanol + water | 90.0 | 283–323 | -0.00 | doi:10.1021/acs.jced.7b00333 |
| paraCoumaric_acid | ethanol + water | 90.0 | 293–333 | -0.00 | doi:10.1021/acs.jced.6b00361 |
| paraCoumaric_acid | methanol | 9.0 | 293–333 | +0.01 | doi:10.1021/acs.jced.6b00361 |
| urea | adipic acid + water | 6.0 | 288–303 | +0.01 | doi:10.1021/je500725e |
| succinic acid | ethanol + glutaric acid | 24.0 | 283–313 | -0.01 | doi:10.1016/j.jct.2016.12.010 |

## Solvent ranking (pure solvents)

| solute | T (K) | solvents | Spearman ρ |
|---|---:|---:|---:|
| adipic acid | 285 | 4 | 0.20 |
| adipic acid | 290 | 5 | 0.10 |
| adipic acid | 295 | 6 | 0.49 |
| adipic acid | 300 | 9 | 0.67 |
| adipic acid | 305 | 11 | 0.58 |
| adipic acid | 310 | 10 | 0.60 |
| adipic acid | 315 | 11 | 0.56 |
| adipic acid | 320 | 10 | 0.60 |
| adipic acid | 325 | 10 | 0.60 |
| adipic acid | 330 | 6 | 0.09 |
| adipic acid | 335 | 7 | 0.54 |
| adipic acid | 340 | 4 | -0.60 |
| adipic acid | 345 | 6 | 0.09 |
| adipic acid | 355 | 5 | 0.10 |
| adipic acid | 365 | 4 | 0.20 |
| adipic acid | 375 | 4 | 0.00 |
| adipic acid | 385 | 4 | -0.80 |
| aspirin | 285 | 4 | 0.40 |
| aspirin | 290 | 4 | 0.40 |
| aspirin | 295 | 4 | 0.40 |
| aspirin | 305 | 4 | 0.40 |
| aspirin | 310 | 4 | -0.20 |
| aspirin | 315 | 4 | -0.20 |
| aspirin | 320 | 4 | -0.20 |
| benzocaine | 285 | 6 | 0.89 |
| benzocaine | 290 | 6 | 0.89 |
| benzocaine | 295 | 6 | 0.89 |
| benzocaine | 300 | 6 | 0.89 |
| benzocaine | 305 | 6 | 0.89 |
| benzocaine | 310 | 6 | 0.89 |
| benzocaine | 315 | 6 | 0.89 |
| benzocaine | 320 | 6 | 0.89 |
| benzocaine | 325 | 6 | 0.89 |
| benzoic acid | 280 | 10 | 0.78 |
| benzoic acid | 285 | 10 | 0.82 |
| benzoic acid | 290 | 13 | 0.78 |
| benzoic acid | 295 | 13 | 0.85 |
| benzoic acid | 300 | 14 | 0.85 |
| benzoic acid | 305 | 13 | 0.91 |
| benzoic acid | 310 | 13 | 0.86 |
| benzoic acid | 315 | 13 | 0.85 |
| benzoic acid | 320 | 14 | 0.91 |
| benzoic acid | 325 | 14 | 0.84 |
| benzoic acid | 330 | 7 | 0.79 |
| benzoic acid | 335 | 4 | 1.00 |
| benzoic acid | 345 | 4 | 0.80 |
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
| caffeine | 290 | 5 | -0.10 |
| caffeine | 300 | 6 | -0.26 |
| caffeine | 310 | 6 | -0.31 |
| caffeine | 320 | 6 | -0.31 |
| caffeine | 330 | 6 | -0.54 |
| cinnamic acid | 285 | 6 | 0.60 |
| cinnamic acid | 290 | 6 | 0.52 |
| cinnamic acid | 295 | 6 | 0.49 |
| cinnamic acid | 300 | 6 | 0.71 |
| cinnamic acid | 305 | 6 | 0.77 |
| cinnamic acid | 310 | 6 | 0.60 |
| cinnamic acid | 315 | 6 | 0.43 |
| cinnamic acid | 320 | 6 | 0.20 |
| cinnamic acid | 325 | 6 | -0.14 |
| cinnamic acid | 330 | 6 | -0.43 |
| cinnamic acid | 335 | 6 | -0.43 |
| citric acid | 290 | 5 | -0.30 |
| citric acid | 295 | 6 | -0.37 |
| citric acid | 300 | 5 | -0.30 |
| citric acid | 305 | 10 | 0.25 |
| citric acid | 310 | 8 | 0.38 |
| citric acid | 315 | 9 | 0.05 |
| citric acid | 320 | 8 | 0.33 |
| citric acid | 325 | 8 | 0.38 |
| citric acid | 330 | 8 | 0.38 |
| citric acid | 335 | 8 | 0.38 |
| coumarin | 280 | 5 | 0.70 |
| coumarin | 285 | 6 | 0.83 |
| coumarin | 290 | 6 | 0.83 |
| coumarin | 295 | 6 | 0.83 |
| coumarin | 300 | 6 | 0.83 |
| coumarin | 305 | 6 | 0.83 |
| coumarin | 310 | 6 | 0.83 |
| coumarin | 315 | 6 | 0.83 |
| coumarin | 320 | 6 | 0.83 |
| dodecanoic acid | 275 | 8 | -0.19 |
| dodecanoic acid | 280 | 10 | 0.10 |
| dodecanoic acid | 285 | 11 | -0.20 |
| dodecanoic acid | 290 | 11 | -0.42 |
| dodecanoic acid | 295 | 11 | -0.42 |
| dodecanoic acid | 300 | 11 | -0.41 |
| dodecanoic acid | 305 | 11 | -0.63 |
| dodecanoic acid | 310 | 4 | -0.80 |
| dodecanoic acid | 315 | 4 | 0.00 |
| gallic acid | 300 | 4 | 0.40 |
| gallic acid | 305 | 4 | 0.40 |
| gallic acid | 310 | 4 | 0.40 |
| gallic acid | 315 | 4 | 0.40 |
| gallic acid | 320 | 4 | 0.80 |
| gallic acid | 325 | 4 | 0.80 |
| gallic acid | 330 | 4 | 0.80 |
| gallic acid | 335 | 4 | 0.80 |
| glutaric acid | 290 | 4 | 0.40 |
| glutaric acid | 295 | 5 | 0.60 |
| glutaric acid | 300 | 7 | 0.39 |
| glutaric acid | 305 | 8 | 0.17 |
| glutaric acid | 310 | 8 | 0.26 |
| glutaric acid | 315 | 7 | 0.21 |
| glutaric acid | 320 | 8 | 0.45 |
| glutaric acid | 325 | 7 | 0.43 |
| glutaric acid | 330 | 4 | 0.00 |
| glutaric acid | 335 | 4 | 0.00 |
| ibuprofen | 285 | 9 | 0.40 |
| ibuprofen | 290 | 10 | 0.68 |
| ibuprofen | 295 | 10 | 0.71 |
| ibuprofen | 300 | 10 | 0.69 |
| ibuprofen | 305 | 10 | 0.72 |
| ibuprofen | 310 | 10 | 0.57 |
| ibuprofen | 315 | 10 | 0.27 |
| ibuprofen | 320 | 10 | 0.21 |
| indomethacin | 300 | 13 | 0.97 |
| malic acid | 305 | 6 | 0.54 |
| malic acid | 310 | 6 | 0.49 |
| malic acid | 315 | 6 | 0.49 |
| malic acid | 320 | 6 | 0.54 |
| malic acid | 325 | 6 | 0.60 |
| malic acid | 330 | 6 | 0.37 |
| malic acid | 335 | 6 | 0.37 |
| mefenamic acid | 300 | 8 | 0.93 |
| mefenamic acid | 305 | 8 | 0.93 |
| mefenamic acid | 310 | 8 | 0.93 |
| mefenamic acid | 315 | 9 | 0.93 |
| mefenamic acid | 320 | 9 | 0.95 |
| mefenamic acid | 325 | 9 | 0.95 |
| naproxen | 280 | 5 | -0.30 |
| naproxen | 285 | 5 | -0.30 |
| naproxen | 290 | 5 | -0.30 |
| naproxen | 295 | 8 | 0.07 |
| naproxen | 300 | 14 | 0.86 |
| naproxen | 305 | 8 | 0.02 |
| naproxen | 310 | 8 | 0.05 |
| naproxen | 315 | 8 | 0.02 |
| naproxen | 320 | 5 | -0.10 |
| oxalic acid | 290 | 4 | 0.00 |
| oxalic acid | 295 | 4 | 0.00 |
| oxalic acid | 300 | 4 | 0.00 |
| oxalic acid | 305 | 4 | 0.00 |
| oxalic acid | 310 | 4 | 0.00 |
| oxalic acid | 315 | 4 | 0.00 |
| oxalic acid | 320 | 4 | 0.00 |
| oxalic acid | 325 | 4 | 0.00 |
| paraCoumaric_acid | 295 | 9 | 0.47 |
| paraCoumaric_acid | 300 | 9 | 0.47 |
| paraCoumaric_acid | 305 | 9 | 0.45 |
| paraCoumaric_acid | 310 | 9 | 0.38 |
| paraCoumaric_acid | 315 | 9 | 0.27 |
| paraCoumaric_acid | 320 | 9 | 0.22 |
| paraCoumaric_acid | 325 | 9 | 0.15 |
| paraCoumaric_acid | 330 | 9 | 0.15 |
| paraCoumaric_acid | 335 | 9 | 0.15 |
| paracetamol | 295 | 8 | 0.43 |
| paracetamol | 305 | 8 | 0.57 |
| paracetamol | 315 | 8 | 0.74 |
| paracetamol | 320 | 4 | 0.40 |
| paracetamol | 325 | 8 | 0.76 |
| paracetamol | 330 | 4 | 0.80 |
| paracetamol | 335 | 6 | 1.00 |
| paracetamol | 345 | 6 | 1.00 |
| paracetamol | 355 | 6 | 1.00 |
| phenacetin | 285 | 7 | -0.14 |
| phenacetin | 290 | 7 | -0.14 |
| phenacetin | 295 | 7 | 0.00 |
| phenacetin | 300 | 7 | 0.00 |
| phenacetin | 305 | 7 | 0.00 |
| phenacetin | 310 | 7 | 0.00 |
| phenacetin | 315 | 7 | 0.00 |
| phenacetin | 320 | 7 | -0.07 |
| phenacetin | 325 | 7 | -0.07 |
| phenacetin | 330 | 7 | -0.07 |
| phenacetin | 335 | 7 | 0.00 |
| salicylamide | 285 | 6 | 0.66 |
| salicylamide | 290 | 6 | 0.66 |
| salicylamide | 295 | 6 | 0.66 |
| salicylamide | 300 | 6 | 0.66 |
| salicylamide | 305 | 6 | 0.66 |
| salicylamide | 310 | 6 | 0.66 |
| salicylamide | 315 | 6 | 0.66 |
| salicylamide | 320 | 6 | 0.66 |
| salicylamide | 325 | 6 | 0.66 |
| salicylic acid | 280 | 5 | -0.60 |
| salicylic acid | 285 | 11 | 0.43 |
| salicylic acid | 290 | 11 | 0.41 |
| salicylic acid | 295 | 11 | 0.40 |
| salicylic acid | 300 | 12 | 0.42 |
| salicylic acid | 305 | 11 | 0.40 |
| salicylic acid | 310 | 12 | 0.38 |
| salicylic acid | 315 | 11 | 0.40 |
| salicylic acid | 320 | 12 | 0.38 |
| salicylic acid | 325 | 7 | 0.93 |
| salicylic acid | 330 | 6 | 0.49 |
| salicylic acid | 340 | 5 | 0.60 |
| succinic acid | 285 | 6 | 0.26 |
| succinic acid | 290 | 7 | 0.50 |
| succinic acid | 295 | 8 | 0.55 |
| succinic acid | 300 | 9 | 0.23 |
| succinic acid | 305 | 10 | 0.16 |
| succinic acid | 310 | 9 | 0.20 |
| succinic acid | 315 | 10 | 0.15 |
| succinic acid | 320 | 9 | 0.17 |
| succinic acid | 325 | 9 | -0.07 |
| succinic acid | 330 | 9 | 0.07 |
| succinic acid | 335 | 7 | 0.00 |
| succinic acid | 340 | 4 | -0.40 |
| sulfadiazine | 295 | 6 | 0.09 |
| sulfadiazine | 300 | 7 | 0.43 |
| sulfadiazine | 305 | 7 | 0.43 |
| sulfadiazine | 310 | 7 | 0.36 |
| sulfadiazine | 315 | 7 | 0.36 |
| sulfadiazine | 320 | 7 | 0.36 |
| syringic acid | 285 | 7 | -0.18 |
| syringic acid | 290 | 7 | -0.18 |
| syringic acid | 295 | 8 | 0.21 |
| syringic acid | 300 | 8 | 0.21 |
| syringic acid | 305 | 8 | 0.21 |
| syringic acid | 310 | 8 | 0.21 |
| syringic acid | 315 | 8 | 0.21 |
| syringic acid | 320 | 8 | 0.29 |
| syringic acid | 325 | 7 | -0.07 |
| theophylline | 290 | 6 | 0.43 |
| theophylline | 300 | 6 | 0.66 |
| theophylline | 310 | 5 | 0.70 |
| theophylline | 320 | 5 | 0.40 |
| theophylline | 330 | 5 | 0.40 |
| thymol | 280 | 6 | -0.49 |
| thymol | 285 | 6 | -0.49 |
| thymol | 290 | 6 | -0.49 |
| thymol | 295 | 6 | -0.49 |
| thymol | 300 | 6 | -0.26 |
| thymol | 305 | 6 | -0.26 |
| thymol | 310 | 6 | 0.20 |
| thymol | 315 | 6 | 0.43 |
| vanillic acid | 295 | 8 | 0.83 |
| vanillic acid | 300 | 8 | 0.93 |
| vanillic acid | 305 | 8 | 0.93 |
| vanillic acid | 310 | 8 | 0.90 |
| vanillic acid | 315 | 8 | 0.88 |
| vanillic acid | 320 | 8 | 0.90 |
| vanillic acid | 325 | 8 | 0.76 |

## Data and method

* Source: NIST/TRC ThermoML Archive, searched by InChIKey for 32 library solids (T_m ≥ 285 K); 894 records read. Points were kept when the measured property is the liquid-phase amount of a component coexisting with its own crystal, all other components are in the library, and the solvent composition is fully specified. Mass fractions and molalities were converted to mole fractions; mixed-solvent compositions on a solute-free basis.
* Skipped data sets (counts of points/sets): solvent component not in the library: 105, solute not in the library: 1243, unsupported composition variable: 2, several solid phases in the data set: 27, solvent composition not fully specified: 3.
* Excluded by hand: 10.1021/je101167z citric acid in toluene (19 points: x = 0.057–0.09, 160× the ideal solubility: a triacid cannot be more soluble in toluene than ideal (citric acid is practically insoluble in aromatic hydrocarbons); the same paper's other solvents are kept).
* 0 points could not be predicted (solver did not converge) and are excluded from the statistics.
* Choline chloride is a formula unit in the data and two COSMO species (choline⁺, Cl⁻) in the model; predictions are converted to formula units before comparison.
* Fusion data are the library values the app uses (see the Compound library page); errors in ΔH_fus and T_m shift all solvents of a solute equally, which shows up as a per-solute bias.
* Reproduce: `.venv/bin/python -m benchmarks.accuracy all` (downloads are cached in `benchmarks/cache/`).

## References

| DOI | year | points | solutes | title |
|---|---|---:|---|---|
| [10.1021/acs.jced.8b00025](https://doi.org/10.1021/acs.jced.8b00025) | 2018 | 440 | benzoic acid | Solubility Measurement and Thermodynamic Modeling of Benzoic Acid in Monosolvents and Binary Mixtures |
| [10.1021/je2011659](https://doi.org/10.1021/je2011659) | 2012 | 270 | betaine | Solubility and Solution Thermodynamics of Betaine in Different Pure Solvents and Binary Mixtures |
| [10.1021/je500682v](https://doi.org/10.1021/je500682v) | 2014 | 257 | adipic acid, succinic acid | Solubilities of Adipic Acid and Succinic Acid in Glutaric Acid + Acetone or n-butanol Mixture |
| [10.1021/acs.jced.6b00800](https://doi.org/10.1021/acs.jced.6b00800) | 2017 | 250 | adipic acid, glutaric acid, succinic acid | Measurement and Correlation for Solubilities of Adipic Acid, Glutaric Acid and Succinic Acid in Acetic Acid + Cyclohexanone Mixtures |
| [10.1016/j.jct.2015.02.002](https://doi.org/10.1016/j.jct.2015.02.002) | 2015 | 198 | malic acid | Thermodynamic models for determination of the solubility of DL-malic acid in methanol plus (acetonitrile, N,N-dimethylformamide, isopropyl alcohol) binary solvent mixtures |
| [10.1021/acs.jced.6b00325](https://doi.org/10.1021/acs.jced.6b00325) | 2016 | 187 | glutaric acid | Determination and Correlation for the Solubility of Glutaric Acid in Cyclohexane + Cyclohexanol + Cyclohexanone Solvent Mixtures |
| [10.1021/acs.jced.6b00361](https://doi.org/10.1021/acs.jced.6b00361) | 2016 | 171 | paraCoumaric_acid | Measurement and Correlation of the Solubility of p-Coumaric Acid in Nine Pure and Water + Ethanol Mixed Solvents at Temperatures from 293.15 to 333.15 K |
| [10.1021/acs.jced.8b01127](https://doi.org/10.1021/acs.jced.8b01127) | 2019 | 167 | adipic acid, succinic acid | Determination and Thermodynamic Modeling of Solid-Liquid Phase Equilibrium for Succinic Acid in the Glutaric Acid + Adipic Acid + Ethyl Acetate Mixture and Adipic Acid in the Succinic Acid + Glutaric Acid + Ethyl Acetate Mixture |
| [10.1021/acs.jced.7b00333](https://doi.org/10.1021/acs.jced.7b00333) | 2017 | 158 | syringic acid, vanillic acid | Solubility and Thermodynamic Behavior of Syringic Acid in Eight Pure and Water + Methanol Mixed Solvents |
| [10.1016/j.fluid.2012.12.018](https://doi.org/10.1016/j.fluid.2012.12.018) | 2013 | 144 | succinic acid | Solubility of succinic acid in different aqueous solvent mixtures: Experimental measurement and thermodynamic modeling |
| [10.1021/acs.jced.6b00145](https://doi.org/10.1021/acs.jced.6b00145) | 2016 | 140 | adipic acid, succinic acid | Determination and Correlation of Solubilities for Succinic Acid in the Adipic Acid + Glutaric Acid + Acetone Mixture and Adipic Acid in the Succinic Acid + Glutaric Acid + Acetone Mixture |
| [10.1021/acs.jced.5b00880](https://doi.org/10.1021/acs.jced.5b00880) | 2016 | 133 | adipic acid | Solubilities of Adipic Acid in Cyclohexanol + Cyclohexanone Mixtures and Cyclohexanone + Cyclohexane Mixtures |
| [10.1016/j.jct.2014.05.009](https://doi.org/10.1016/j.jct.2014.05.009) | 2014 | 128 | adipic acid, glutaric acid, oxalic acid, succinic acid | An odd-even effect on solubility of dicarboxylic acids in organic solvents |
| [10.1021/acs.jced.5b00619](https://doi.org/10.1021/acs.jced.5b00619) | 2016 | 119 | vanillic acid | Measurement and Correlation of the Solubility of Vanillic Acid in Eight Pure and Water + Ethanol Mixed Solvents at Temperatures from (293.15 to 323.15) K |
| [10.1016/j.fluid.2011.06.016](https://doi.org/10.1016/j.fluid.2011.06.016) | 2011 | 110 | indomethacin | Thermodynamic analysis and enthalpy-entropy compensation for the solubility of indomethacin in aqueous and non-aqueous mixtures |
| [10.1021/je301202v](https://doi.org/10.1021/je301202v) | 2013 | 103 | adipic acid | Solubilities of Adipic Acid in Acetic Acid + Water Mixtures and Acetic Acid + Cyclohexane Mixtures |
| [10.1021/acs.jced.7b00118](https://doi.org/10.1021/acs.jced.7b00118) | 2017 | 99 | paracetamol | Pressurized-Synthetic Methodology for Solubility Determination at Elevated Temperatures with Application to Paracetamol in Pure Solvents |
| [10.1021/je400864f](https://doi.org/10.1021/je400864f) | 2014 | 95 | theophylline | Solid Liquid Equilibrium of Theophylline in Solvent Mixtures |
| [10.1021/je500222s](https://doi.org/10.1021/je500222s) | 2014 | 88 | dodecanoic acid | Determination and Correlation of Solubilities of Lauric Acid in Eight Alcohols |
| [10.1016/j.fluid.2011.09.033](https://doi.org/10.1016/j.fluid.2011.09.033) | 2012 | 84 | citric acid, malic acid | Solubility of citric, malonic, and malic acids in different solvents from 303.2 to  333.2 K |
| [10.1021/acs.jced.5b00746](https://doi.org/10.1021/acs.jced.5b00746) | 2016 | 81 | aspirin, benzoic acid | Solubility of Benzoic Acid and Aspirin in Pure Solvents Using Focused Beam Reflective Measurement |
| [10.1016/j.fluid.2015.03.046](https://doi.org/10.1016/j.fluid.2015.03.046) | 2015 | 80 | sulfadiazine | Solubility temperature dependence and preferential solvation of sulfadiazine in 1,4-dioxane + water co-solvent mixtures |
| [10.1021/acs.jced.6b00037](https://doi.org/10.1021/acs.jced.6b00037) | 2016 | 78 | benzocaine | Solubility of Ethyl p-Aminobenzoate in Six Alcohols within (283.15 to 327.15) K |
| [10.1021/je700209v](https://doi.org/10.1021/je700209v) | 2007 | 77 | phenacetin | Solubility of Phenacetinum in Methanol, Ethanol, 1-Propanol, 1-Butanol, 1-Pentanol, Tetrahydrofuran, Ethyl Acetate, and Benzene between 282.65 K and 333.70 K |
| [10.1021/je7006567](https://doi.org/10.1021/je7006567) | 2008 | 72 | octadecanoic acid | Solubilities of Stearic Acid in Organic Solvents and in Azeotropic Solvent Mixtures |
| [10.1021/je100255z](https://doi.org/10.1021/je100255z) | 2010 | 72 | ibuprofen | Solubilities of Ibuprofen in Different Pure Solvents |
| [10.1021/je800739y](https://doi.org/10.1021/je800739y) | 2009 | 67 | dodecanoic acid | Solubilities of Lauric Acid in n-Hexane, Acetone, Propanol, 2-Propanol, 1-Bromopropane, and Trichloroethylene from (279.0 to 315.3) K |
| [10.1021/acs.jced.5b00814](https://doi.org/10.1021/acs.jced.5b00814) | 2016 | 66 | cinnamic acid | Solid Liquid Phase Equilibrium of trans-Cinnamic Acid in Several Alcohols: Measurements and Thermodynamic Modeling |
| [10.1021/je9002866](https://doi.org/10.1021/je9002866) | 2010 | 65 | ketoprofen | Solution Thermodynamics of Ketoprofen in Ethanol + Water Cosolvent Mixtures |
| [10.1016/j.fluid.2011.11.001](https://doi.org/10.1016/j.fluid.2011.11.001) | 2012 | 65 | indomethacin | Solution thermodynamics of indomethacin in propylene glycol + water mixtures |
| [10.1016/j.jct.2012.06.022](https://doi.org/10.1016/j.jct.2012.06.022) | 2012 | 60 | gallic acid | Solubility of gallic acid in liquid mixtures of (ethanol + water) from (293.15 to 318.15) K |
| [10.1016/j.fluid.2010.03.031](https://doi.org/10.1016/j.fluid.2010.03.031) | 2010 | 60 | ketoprofen | Thermodynamic analysis of the solubility of ketoprofen in some propylene glycol + water cosolvent mixtures |
| [10.1021/acs.jced.8b00536](https://doi.org/10.1021/acs.jced.8b00536) | 2018 | 58 | indomethacin, naproxen | Solubilities of Organic Semiconductors and Nonsteroidal Anti-inflammatory Drugs in Pure and Mixed Organic Solvents: Measurement and Modeling with Hansen Solubility Parameter |
| [10.1021/je900021g](https://doi.org/10.1021/je900021g) | 2009 | 57 | succinic acid | Solubility of Butanedioic Acid in Different Solvents at Temperatures between 283 K and 333 K |
| [10.1021/je101167z](https://doi.org/10.1021/je101167z) | 2011 | 57 | citric acid | Solubilities of 3-Carboxy-3-hydroxypentanedioic Acid in Ethanol, Butan-1-ol, Water, Acetone, and Methylbenzene |
| [10.1016/j.fluid.2014.07.013](https://doi.org/10.1016/j.fluid.2014.07.013) | 2014 | 55 | sulfadiazine | Solubility and preferential solvation of sulfadiazine inmethanol + water mixtures at several temperatures |
| [10.1016/j.fluid.2012.02.009](https://doi.org/10.1016/j.fluid.2012.02.009) | 2012 | 55 | naproxen | Solubility of naproxen in ethyl acetate + ethanol mixtures at several temperatures and correlation with the Jouyban-Acree model |
| [10.1021/je060178m](https://doi.org/10.1021/je060178m) | 2006 | 54 | salicylamide | Solubility and Melting Properties of Salicylamide |
| [10.1021/je060134d](https://doi.org/10.1021/je060134d) | 2006 | 54 | salicylic acid | Solubility and Melting Properties of Salicylic Acid |
| [10.1016/j.fluid.2015.03.022](https://doi.org/10.1016/j.fluid.2015.03.022) | 2015 | 53 | coumarin | Determination and correlation of solubility and solution thermodynamics of coumarin in different pure solvents |
| [10.1021/acs.jced.7b00065](https://doi.org/10.1021/acs.jced.7b00065) | 2017 | 50 | caffeine, theophylline | Measurement and Correlation of Solubility of Theobromine, Theophylline, and Caffeine in Water and Organic Solvents at Various Temperatures |
| [10.1021/je400714f](https://doi.org/10.1021/je400714f) | 2013 | 50 | mefenamic acid | Solubility and Dissolution Thermodynamic Data of Mefenamic Acid Crystals in Different Classes of Organic Solvents |
| [10.1016/j.fluid.2010.06.021](https://doi.org/10.1016/j.fluid.2010.06.021) | 2010 | 50 | benzoic acid | Solubility of benzoic acid in acetone, 2-propanol, acetic acid and cyclohexane: Experimental measurement and thermodynamic modeling |
| [10.1021/je8008039](https://doi.org/10.1021/je8008039) | 2009 | 50 | naproxen | Solubility of (+)-(S)-2-(6-Methoxynaphthalen-2-yl) Propanoic Acid in Acetone, Methanol, Ethanol, Propan-2-ol, and Ethyl Ethanoate at Temperatures between (278 and 320) K |
| [10.1016/j.jct.2015.09.010](https://doi.org/10.1016/j.jct.2015.09.010) | 2016 | 48 | thymol | Solubility and solution thermodynamics of thymol in six pure organic solvents |
| [10.1021/je300980k](https://doi.org/10.1021/je300980k) | 2012 | 48 | salicylic acid | Solubility of 2-Hydroxybenzoic Acid in Water, 1-Propanol, 2-Propanol, and 2-Propanone at (298.2 to 338.2) K and Their Aqueous Binary Mixtures at 298.2 K |
| [10.1021/je5003785](https://doi.org/10.1021/je5003785) | 2014 | 45 | adipic acid, glutaric acid, succinic acid | Solid Liquid Equilibrium and Phase Diagram for the Ternary Succinic Acid + Glutaric Acid + Water System |
| [10.1016/j.jct.2016.12.010](https://doi.org/10.1016/j.jct.2016.12.010) | 2017 | 45 | glutaric acid, succinic acid | Determination and correlation of solid-liquid phase equilibrium and phase diagram for multicomponent system of mixed dibasic acids. (III) Ternary system of succinic acid + glutaric acid + ethanol system |
| [10.1016/j.jct.2012.09.006](https://doi.org/10.1016/j.jct.2012.09.006) | 2013 | 45 | salicylic acid | Solubility of salicylic acid in pure alcohols at different temperatures |
| [10.1021/je400838e](https://doi.org/10.1021/je400838e) | 2014 | 44 | citric acid | Solubility of 2-Hydroxypropane-1,2,3-tricarboxylic Acid Monohydrate in Different Binary Solvents from (278.15 to 303.15) K |
| [10.1021/je800475d](https://doi.org/10.1021/je800475d) | 2009 | 43 | salicylic acid | Solubilities of Salicylic Acid in Pure Solvents and Binary Mixtures Containing Cosolvent |
| [10.1016/j.fluid.2007.07.076](https://doi.org/10.1016/j.fluid.2007.07.076) | 2007 | 40 | ibuprofen, naproxen | Thermodynamic study of the solubility of ibuprofen and naproxen in some ethanol + propylene glycol mixtures |
| [10.1016/j.fluid.2014.02.034](https://doi.org/10.1016/j.fluid.2014.02.034) | 2014 | 40 | naproxen | The determination and correlation of the solubility of naproxen in acetone and water mixtures |
| [10.1016/j.fluid.2013.10.003](https://doi.org/10.1016/j.fluid.2013.10.003) | 2013 | 40 | adipic acid | Measurement on the solubility of adipic acid in various solvents at high temperature and its  thermodynamics parameters. |
| [10.1021/je800507m](https://doi.org/10.1021/je800507m) | 2008 | 40 | benzoic acid | Solubility of Benzoic Acid in Aqueous Solutions Containing Ethanol or N-Propanol |
| [10.1021/je8006887](https://doi.org/10.1021/je8006887) | 2009 | 38 | adipic acid | Solubility of Adipic Acid in Acetone, Chloroform, and Toluene |
| [10.1021/acs.jced.7b00255](https://doi.org/10.1021/acs.jced.7b00255) | 2017 | 37 | adipic acid, glutaric acid, succinic acid | Measurement and Correlation for Solubilities of Adipic Acid, Glutaric Acid, and Succinic Acid in Dimethyl Adipate + Methanol Mixtures |
| [10.1021/je900742p](https://doi.org/10.1021/je900742p) | 2010 | 36 | sulfadiazine | Solubilities of Sulfadiazine in Methanol, Ethanol, 1-Propanol, 2-Propanol, Acetone, and Chloroform from (294.15 to 318.15) K |
| [10.1021/je400819z](https://doi.org/10.1021/je400819z) | 2014 | 36 | ibuprofen | Effect of Solvent Composition and Temperature on the Solubility of Ibuprofen in Aqueous Ethanol |
| [10.1021/je7004962](https://doi.org/10.1021/je7004962) | 2008 | 33 | salicylic acid | Solubility of Salicylic Acid in Water, Ethanol, Carbon Tetrachloride, Ethyl Acetate, and Xylene |
| [10.1021/je700633w](https://doi.org/10.1021/je700633w) | 2008 | 32 | gallic acid | Solubility of Gallic Acid in Methanol, Ethanol, Water, and Ethyl Acetate |
| [10.1016/j.fluid.2015.09.036](https://doi.org/10.1016/j.fluid.2015.09.036) | 2016 | 31 | adipic acid, glutaric acid | Determination and correlation of solid-liquid phase equilibrium and phase diagram for multicomponent system of mixed dibasic acids. (I) Ternary system of adipic acid + glutaric acid + ethanol system |
| [10.1016/j.fluid.2014.09.013](https://doi.org/10.1016/j.fluid.2014.09.013) | 2014 | 27 | benzoic acid | Solubility of (+)-Catechin in Water and Water-Ethanol Mixtures within the Temperature Range 277.6 to 331.2 K: Fundamental Data to Design Polyphenol Extraction Processes |
| [10.1016/j.fluid.2013.05.014](https://doi.org/10.1016/j.fluid.2013.05.014) | 2013 | 26 | citric acid | Solubility of citric acid in water, ethanol, n-propanol and in mixtures of ethanol + water |
| [10.1021/acs.jced.6b00177](https://doi.org/10.1021/acs.jced.6b00177) | 2016 | 24 | adipic acid | Measurement and Correlation for Solubilities of Adipic Acid in Acetic Acid + e-Caprolactone Mixtures and Cyclohexanone + e-Caprolactone Mixtures |
| [10.1021/acs.jced.6b00031](https://doi.org/10.1021/acs.jced.6b00031) | 2016 | 24 | adipic acid, succinic acid | Determination and Correlation of Solid Liquid Phase Equilibrium and Phase Diagram for a Multicomponent System of Mixed Dibasic Acids. Ternary System of Succinic Acid + Adipic Acid + Ethanol |
| [10.1016/j.fluid.2017.09.021](https://doi.org/10.1016/j.fluid.2017.09.021) | 2018 | 20 | caffeine, gallic acid | Thermodynamic modeling studies of aqueous solubility of caffeine, gallic acid and their cocrystal in the temperature range of 303 K-363 K |
| [10.1021/acs.jced.7b00665](https://doi.org/10.1021/acs.jced.7b00665) | 2018 | 20 | salicylic acid | Determination and Correlation of Solubility and Thermodynamic Properties of trans-Cinnamyl Alcohol in Pure and Binary Solvents from 253.15 K to 293.15 K |
| [10.1016/j.fluid.2012.06.010](https://doi.org/10.1016/j.fluid.2012.06.010) | 2012 | 19 | benzoic acid | Solubility of chlocyphos in different solvents |
| [10.1021/acs.jced.7b00660](https://doi.org/10.1021/acs.jced.7b00660) | 2018 | 19 | glutaric acid, succinic acid | Measurement and Correlation for Solubilities of Succinic Acid and Glutaric Acid in e-Caprolactone + Acetic Acid Mixtures and e-Caprolactone + Cyclohexanone Mixtures |
| [10.1021/acs.jced.5b00197](https://doi.org/10.1021/acs.jced.5b00197) | 2016 | 16 | benzoic acid | Solubility, Thermodynamic Properties, and Derived Excess Properties of Benzoic Acid in (Acetic Acid + Water) and (Acetic Acid + Toluene) Binary Mixtures |
| [10.1016/j.fluid.2014.06.017](https://doi.org/10.1016/j.fluid.2014.06.017) | 2014 | 16 | malic acid | Solubility of DL-malic acid in water, ethanol and in mixtures of ethanol + water |
| [10.1016/j.fluid.2007.03.029](https://doi.org/10.1016/j.fluid.2007.03.029) | 2007 | 15 | naproxen | Solubility of naproxen in several organic solvents at different temperatures |
| [10.1021/acs.jced.7b00585](https://doi.org/10.1021/acs.jced.7b00585) | 2017 | 13 | succinic acid | Synthesis and Solubility of 5,5-Dimethyl-2-(phenyl(phenylamino)methyl)-1,3,2-dioxaphosphinane 2-oxide in Selected Solvents between 278.15 K and 347.15 K |
| [10.1021/je200122b](https://doi.org/10.1021/je200122b) | 2011 | 13 | urea | Solubility of Urea in Acetonitrile Water Mixtures and Liquid Liquid Phase Separation of Urea-Saturated Acetonitrile Water Mixtures |
| [10.1021/acs.jced.6b00464](https://doi.org/10.1021/acs.jced.6b00464) | 2017 | 12 | benzoic acid | Measurement and Modeling of Solid Liquid Equilibrium of para-tert-Butylbenzoic Acid in Acetic Acid/Methanol + Water and Acetic Acid + para-tert-Butyltoluene Binary Systems at Various Temperatures |
| [10.1021/je7004038](https://doi.org/10.1021/je7004038) | 2008 | 12 | benzoic acid | Solubility of Imidacloprid in Different Solvents |
| [10.1021/je800205e](https://doi.org/10.1021/je800205e) | 2008 | 12 | gallic acid, syringic acid | Solubility of Gallic Acid, Vanillin, Syringic Acid, and Protocatechuic Acid in Aqueous Sulfate Solutions from (293.15 to 318.15) K |
| [10.1016/j.fluid.2016.05.012](https://doi.org/10.1016/j.fluid.2016.05.012) | 2016 | 12 | paracetamol | Aqueous solubility of acetaminophen in the presence of 1-hexyl-3- methyl imidazolium bromide, ionic liquid as co-solvent |
| [10.1021/je500725e](https://doi.org/10.1021/je500725e) | 2014 | 11 | urea | Ternary Phase Diagram for Systems of Succinic Acid + Urea + Water, Glutaric Acid + Urea + Water and Adipic Acid + Urea + Water at 288.15 K and 303.15 K |
| [10.1021/acs.jced.8b00333](https://doi.org/10.1021/acs.jced.8b00333) | 2018 | 10 | benzoic acid | Experiment and Computation of Solubility and Dissolution Properties for Enalapril Maleate and Its Intermediate in Pure Solvents |
| [10.1021/je400029t](https://doi.org/10.1021/je400029t) | 2013 | 10 | gallic acid | Solubility of Veratric Acid in Eight Monosolvents and Ethanol + 1-Butanol at Various Temperatures |
| [10.1021/acs.jced.6b00957](https://doi.org/10.1021/acs.jced.6b00957) | 2017 | 10 | salicylic acid | Measurement and Correlation of the Solubility of 2,6-Dihydroxybenzoic Acid in Alcohols and Binary Solvents |
| [10.1021/acs.jced.9b00710](https://doi.org/10.1021/acs.jced.9b00710) | 2019 | 10 | benzoic acid | Solubility Data for Roflumilast and Maraviroc in Various Solvents between T = (278.2-323.2) K |
| [10.1021/je900769d](https://doi.org/10.1021/je900769d) | 2010 | 9 | benzoic acid, salicylic acid | Solubility of Benzoic and Salicylic Acids in Subcritical Water at Temperatures Ranging from (298 to 473) K |
| [10.1021/acs.jced.8b00888](https://doi.org/10.1021/acs.jced.8b00888) | 2019 | 9 | benzoic acid | Measurement and Correlation of the Solubility of Tetramethylpyrazine in Nine Monosolvents and Two Binary Solvent Systems |
| [10.1021/acs.jced.7b00206](https://doi.org/10.1021/acs.jced.7b00206) | 2017 | 9 | paracetamol | Solid Liquid Phase Equilibrium of N,N'-Piperazinebis(neopentylglycol)phosphoramidate in Selected Solvents from T = (293.15 to 333.15) K |
| [10.1016/j.jct.2019.03.015](https://doi.org/10.1016/j.jct.2019.03.015) | 2019 | 8 | benzoic acid | Solubility and vapor pressure data of bioactive 6-(acetylamino)-N-(5-ethyl-1,3,4-thiadiazol-2-yl) hexanamide |
| [10.1021/je0603978](https://doi.org/10.1021/je0603978) | 2007 | 8 | sulfadiazine | Solubilities of Sulfadiazine, Sulfamethazine, Sulfadimethoxine, Sulfamethoxydiazine, Sulfamonomethoxine, Sulfamethoxazole, and Sulfachloropyrazine in Water from (298.15 to 333.15) K |
| [10.1016/j.jct.2016.06.011](https://doi.org/10.1016/j.jct.2016.06.011) | 2016 | 8 | benzoic acid | Solid-liquid equilibrium and phase diagram for the ternary (2-naphthaldehyde + o-phthalic anhydride + 1,4-dioxane) system |
| [10.1021/acs.jced.6b01044](https://doi.org/10.1021/acs.jced.6b01044) | 2017 | 8 | paraCoumaric_acid | Determination and Thermodynamic Modeling of Solid Liquid Phase Equilibrium for Esomeprazole Sodium in Monosolvents and in the (Ethanol + Ethyl Acetate) Binary Solvent Mixtures |
| [10.1016/j.jct.2018.02.005](https://doi.org/10.1016/j.jct.2018.02.005) | 2018 | 8 | adipic acid | Solubility and thermodynamics of vitamin C in binary liquid mixtures involving water, methanol, ethanol and isopropanol at different temperatures |
| [10.1021/je501111d](https://doi.org/10.1021/je501111d) | 2015 | 7 | urea | Measurement and Correlation of the Solubility for 4,4'-Diaminodiphenylmethane in Different Solvents |
| [10.1016/j.jct.2016.06.014](https://doi.org/10.1016/j.jct.2016.06.014) | 2016 | 7 | benzoic acid | Solubility determination and thermodynamic models for dehydroepiandrosterone acetate in mixed solvents of (ethyl acetate + methanol), (ethyl acetate + ethanol) and (ethyl acetate + isopropanol) |
| [10.1021/acs.jced.6b00230](https://doi.org/10.1021/acs.jced.6b00230) | 2016 | 7 | benzoic acid | Solubility Measurement and Thermodynamic Modeling of 4-Nitrophthalimide in Twelve Pure Solvents at Elevated Temperatures Ranging from (273.15 to 323.15) K |
| [10.1021/je101163y](https://doi.org/10.1021/je101163y) | 2011 | 7 | ibuprofen | Phase Equilibria of the System Drug + Water |
| [10.1021/je4008525](https://doi.org/10.1021/je4008525) | 2013 | 7 | paracetamol | Solubilization Behavior of Paracetamol in Transcutol Water Mixtures at (298.15 to 333.15) K |
| [10.1021/acs.jced.8b00170](https://doi.org/10.1021/acs.jced.8b00170) | 2018 | 6 | benzoic acid | Solid-Liquid Phase Equilibria of the Ternary System (2-Naphthaldehyde + 4-Methylphthalic Anhydride + Ethyl Acetate) at (288.15, 298.15, and 308.15) K |
| [10.1016/j.jct.2016.07.023](https://doi.org/10.1016/j.jct.2016.07.023) | 2016 | 6 | benzoic acid | Solubility determination and thermodynamic modeling of 3-methyl-4- nitrobenzoic acid in twelve organic solvents from T = (283.15-318.15) K and mixing properties of solutions |
| [10.1016/j.fluid.2018.01.017](https://doi.org/10.1016/j.fluid.2018.01.017) | 2018 | 6 | paracetamol | Experimental determination and correlation of acetaminophen solubility in aqueous solutions of choline chloride based deep eutectic solvents at various temperatures |
| [10.1021/acs.jced.8b00551](https://doi.org/10.1021/acs.jced.8b00551) | 2018 | 6 | mefenamic acid | Thermodynamic Study of Solubility for Imatinib Mesylate in Nine Monosolvents and Two Binary Solvent Mixtures from 278.15 to 318.15 K |
| [10.1021/acs.jced.8b00785](https://doi.org/10.1021/acs.jced.8b00785) | 2018 | 6 | theophylline | Solubility and Data Correlation of Isoniazid in Different Pure and Binary Mixed Solvent Systems from 283.15 K to 323.15 K |
| [10.1021/acs.jced.8b01128](https://doi.org/10.1021/acs.jced.8b01128) | 2019 | 6 | adipic acid | Phase Equilibrium Involving Xylose, Water, and Ethylene Glycol or 1,2-Propylene Glycol at Different Temperatures |
| [10.1021/je400602s](https://doi.org/10.1021/je400602s) | 2013 | 5 | benzoic acid | Solubility of 2,2',6,6'-Tetrabromo-4,4'-isopropylidene Phenol in Aqueous Pollutant Solutions |
| [10.1021/acs.jced.8b00717](https://doi.org/10.1021/acs.jced.8b00717) | 2019 | 5 | succinic acid | Solubility Determination and Correlation of Glibenclamide in 11 Monosolvents and (Acetone + Acetonitrile) Binary Solvents from 283.15 K to 323.15 K |
| [10.1021/acs.jced.6b00008](https://doi.org/10.1021/acs.jced.6b00008) | 2016 | 5 | gallic acid | Differential Scanning Calorimetry Data and Solubility of Rosmarinic Acid in Different Pure Solvents and in Binary Mixtures (Methyl Acetate + Water) and (Ethyl Acetate + Water) from 293.2 to 313.2 K |
| [10.1021/acs.jced.8b01181](https://doi.org/10.1021/acs.jced.8b01181) | 2019 | 5 | benzoic acid | Binary Solid-Liquid Solubility Determination and Model Correlation of Quizalofop-p-ethyl in Different Pure Solvents |
| [10.1016/j.fluid.2012.11.023](https://doi.org/10.1016/j.fluid.2012.11.023) | 2013 | 5 | benzoic acid | Determination and modeling of aqueous solubility of 4-position substituted  benzoic acid compounds in a high-temperature solution |
| [10.1021/acs.jced.9b00717](https://doi.org/10.1021/acs.jced.9b00717) | 2019 | 5 | benzoic acid | Solubility Increment and Thermodynamic Analysis of Bioactive Antofloxacin Hydrochloride in Aqueous ChCl/PTS Deep Eutectic Solvent and Cosolvent Mixtures |
| [10.1021/acs.jced.6b00617](https://doi.org/10.1021/acs.jced.6b00617) | 2017 | 5 | salicylic acid | Solubility of 4-Methylsulfonylacetophenone in Nine Pure Solvents and (Ethyl Acetate + n-Hexane) Binary Solvent Mixtures from 278.15 K to 328.15 K |
| [10.1016/j.jct.2013.02.013](https://doi.org/10.1016/j.jct.2013.02.013) | 2013 | 4 | paraCoumaric_acid | Solubilities of p-coumaric and caffeic acid in ionic liquids and organic solvents |
| [10.1016/j.fluid.2015.02.018](https://doi.org/10.1016/j.fluid.2015.02.018) | 2015 | 4 | indomethacin | Solubility of pharmaceuticals in water and alcohols |
| [10.1021/acs.jced.9b00190](https://doi.org/10.1021/acs.jced.9b00190) | 2019 | 4 | benzoic acid | Solubility Determination and Thermodynamic Modeling of 2-Mercaptobenzimidazole in 12 Solvents from T = 278.15 K to T = 318.15 K |
| [10.1016/j.jct.2018.12.035](https://doi.org/10.1016/j.jct.2018.12.035) | 2019 | 4 | benzoic acid | Solubility parameter of lenalidomide for predicting the type of solubility profile and application of thermodynamic model |
| [10.1021/je5011455](https://doi.org/10.1021/je5011455) | 2015 | 4 | ibuprofen | Solid-Liquid Phase Equilibrium and Ternary Phase Diagrams of Ibuprofen-Nicotinamide Cocrystals in Ethanol and Ethanol/Water Mixtures at (298.15 and 313.15) K |
| [10.1021/acs.jced.8b00192](https://doi.org/10.1021/acs.jced.8b00192) | 2018 | 4 | benzoic acid | Solubility Measurement and Modeling of 1-(3-nitrophenyl)Ethanone and 1-(4-nitrophenyl)Ethenone in Nine Pure Organic Solvents from T = (278.15 to 318.15) K and Mixing Properties of Solutions |
| [10.1021/acs.jced.8b01226](https://doi.org/10.1021/acs.jced.8b01226) | 2019 | 4 | benzoic acid | Solubility, Model Correlation, and Solvent Effect of 2-Amino-3-methylbenzoic Acid in 12 Pure Solvents |
| [10.1021/acs.jced.7b00238](https://doi.org/10.1021/acs.jced.7b00238) | 2017 | 4 | salicylic acid | Solubility of Benzoin in Six Monosolvents and in Some Binary Solvent Mixtures at Various Temperatures |
| [10.1021/acs.jced.5b00293](https://doi.org/10.1021/acs.jced.5b00293) | 2015 | 3 | urea | (Solid + Liquid) Phase Equilibrium in the Aqueous Ternary System NaH2PO4 + CO(NH2)2 + H2O at (308.15, 328.15, and 348.15) K |
| [10.1021/acs.jced.8b01265](https://doi.org/10.1021/acs.jced.8b01265) | 2019 | 3 | benzoic acid | Equilibrium Solubility, Model Correlation, and Solvent Effect of Indole-3-acetic Acid in Twelve Pure Solvents |
| [10.1016/j.jct.2015.01.015](https://doi.org/10.1016/j.jct.2015.01.015) | 2015 | 2 | indomethacin | (Solid + liquid) phase diagram for (indomethacin + nicotinamide)- methanol or methanol/ethyl acetate mixture and solubility behavior of 1:1 (indomethacin + nicotinamide) co-crystal at T = (298.15 and 313.15) K |
| [10.1021/acs.jced.8b00064](https://doi.org/10.1021/acs.jced.8b00064) | 2018 | 2 | citric acid | Phase Equilibrium Behavior in Mixtures Containing Tributyl Citrate, Citric Acid, Butan-1-ol, and Water |
| [10.1021/acs.jced.8b00416](https://doi.org/10.1021/acs.jced.8b00416) | 2018 | 2 | benzoic acid | Influence of Different Solvent Properties and Composition for the Solubility of Iopromide |
| [10.1016/j.fluid.2018.07.016](https://doi.org/10.1016/j.fluid.2018.07.016) | 2018 | 1 | urea | Solid-liquid phase equilibria in aqueous solutions of four common fertilizers at 303.2 K and atmospheric pressure |
| [10.1016/j.fluid.2015.11.016](https://doi.org/10.1016/j.fluid.2015.11.016) | 2016 | 1 | urea | Phase diagrams of Na2SO4-MgSO4-CO(NH2)2-H2O system at 60 C and their application |
| [10.1016/j.fluid.2015.07.004](https://doi.org/10.1016/j.fluid.2015.07.004) | 2016 | 1 | betaine | Compatible solutes: Thermodynamic properties relevant for effective protection against osmotic stress |
