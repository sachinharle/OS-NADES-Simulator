# User guide

- [Tutorial: design a NADES](#tutorial-design-a-nades)
- [Add your own molecule](#add-your-own-molecule)
- [Units and fusion data](#units-and-fusion-data)
- [Command line](#command-line)
- [All features](#all-features)
- [The compound library](#the-compound-library)
- [Stand-alone ORCA scripts](#stand-alone-orca-scripts)

## Tutorial: design a NADES

This finds a hydrophobic eutectic solvent for paracetamol. Compute the molecules first with
`osnades bootstrap --species paracetamol "decanoic acid"`, then start the app with `osnades app`.

1. In the sidebar choose **NADES workflow**.
2. **Solute:** choose *paracetamol* from the library, then **Next →**.
3. **Components:** press the **Hydrophobic** template. It selects thymol, menthol and decanoic acid. The table below sets
   the lowest and highest mole fraction of each; keep the defaults. **Next →**.
4. **Properties:** every component should have a σ-surface and fusion data. **Next →**.
5. **Optimise:** choose the temperature range and the goal, then press **Find the best composition**.
6. **Results:** read the best composition, then open the **Phase diagram** tab to see whether the solvent stays liquid
   over your range. If it does not, press **Find a fully liquid composition**.

The same from the command line:

```bash
osnades design paracetamol -c thymol -c menthol -c "decanoic acid" --phase-diagram -o hydrophobic
```

Treat the result as a **ranking of candidates to test**, not as a measured solubility. Predictions in NADES have not been
benchmarked, and choline chloride melting points are not reliable; see [THEORY.md](THEORY.md#accuracy).

## Add your own molecule

This needs [ORCA](ORCA_SETUP.md).

1. Open **Compound library → Add with ORCA**, choose **SMILES**, and enter a name and the SMILES.
2. Enter ΔH_fus and T_m if you have them, or leave them blank to have published values looked up.
3. Press **Queue ORCA calculation** and follow it on the **Jobs** page.

Add salts as separate ions (choline⁺ and Cl⁻). If you already have a `.solute.orcacosmo` file from ORCA, use
**Import .orcacosmo**, which does not need ORCA.

## Units and fusion data

| Property | Command line | App |
|---|---|---|
| Enthalpy of fusion, ΔH_fus | **J/mol** | **kJ/mol** |
| Melting temperature, T_m | K | K |
| Heat capacity change, ΔCp_fus | J/mol/K | J/mol/K |
| Temperature | K for `-T`; **°C** for `--tmin` and `--tmax` | as labelled |
| Solubility `x`, `w` | mole fraction, mass fraction | mole fraction, mass fraction |
| Solubility `g_per_kg` | g solute per kg solvent | g solute per kg solvent |
| Added water | wt% of the solvent | wt% of the solvent |

Papers usually give ΔH_fus in kJ/mol. **On the command line, multiply by 1000**: 22.4 kJ/mol is `--dh-fus 22400`.
A melting point in °C needs 273.15 added.

Fusion data matter as much as the quantum chemistry, because they set the ideal solubility that the activity coefficient
then corrects. For a solid with T_m = 443 K, at 298 K:

| Change in the input | Change in the ideal solubility |
|---|---|
| ΔH_fus 5 kJ/mol higher | about 1.9 times lower |
| T_m 10 K higher (ΔH_fus 26 kJ/mol) | about 1.2 times lower |
| ΔCp_fus 100 J/mol/K instead of 0 | about 2.9 times higher |

- **Measured or estimated?** Prefer calorimetric (DSC) values with a reference. If only a melting point is known, the
  simulator estimates ΔH_fus with Walden's rule (ΔS_fus ≈ 56.5 J/mol/K) and marks it as an estimate. That rule suits rigid
  molecules; long, flexible ones can differ greatly. Report estimates as such.
- **Polymorphs.** Each crystal form has its own T_m and ΔH_fus. Take both from the same form and the same source, ideally
  the form present in your experiment.
- **Decomposition.** If a compound decomposes on melting, its T_m and ΔH_fus are uncertain and the absolute solubility is
  too. Comparing solvents for one solute is safer, because the fusion data are the same in each.
- **Missing ΔCp_fus** counts as zero. This is common, but the error grows as the temperature falls further below T_m, so
  it matters most for high-melting solutes. A positive ΔCp_fus raises the predicted solubility.

For large, high-melting natural products such as carotenoids, several of these apply at once. Record the value and source
you used, and repeat the calculation with the highest and lowest published values to see how far the result moves.

Store values with their units as above:

```bash
osnades set my_compound --dh-fus 22400 --t-fus 355 --dcp-fus 100
```

## Command line

`osnades --help` lists the commands and `osnades <command> --help` their options.

```bash
osnades add paracetamol                                   # preset SMILES + fusion data
osnades add vanillin --smiles "COc1cc(C=O)ccc1O" --dh-fus 22400 --t-fus 355
osnades bootstrap "Reline (ChCl:Urea 1:2)" Water Ethanol  # compute species for these systems
osnades import myspecies conf0.orcacosmo conf1.orcacosmo  # reuse σ-surfaces
osnades list
osnades fusion paraCoumaric_acid                          # list published ΔH_fus / T_m; --apply stores the suggestion
osnades fusion --all --apply                              # fill in every neutral species that has no data
osnades fusion --all --estimates                          # also re-check estimated values
osnades solubility paracetamol -s Water -s Ethanol -s "Reline (ChCl:Urea 1:2)" -T 298.15 318.15
osnades solubility paracetamol -s "choline:chloride:glycerol=1:1:2" --water 10 --csv out.csv
osnades curves paracetamol --tmin 0 --tmax 80 -o results/paracetamol_solubility_vs_T   # CSV + grouped PNG
osnades binary water ethanol -T 298.15
osnades solvent add vanillin                              # use a library species as a solvent
osnades solvent add "Thymol:Decanoic acid 1:2" "thymol:decanoic acid=1:2"
osnades solvent list
osnades design paracetamol -c "choline chloride:0.1:0.5" -c glycerol -c urea -c "water:0:0.3" \
        --tmin 15 --tmax 45 --objective mean_x -o paracetamol_nades   # best multicomponent NADES
osnades design paracetamol -c thymol -c menthol -c "decanoic acid" --phase-diagram -o hyd
        # + binary/ternary phase diagram of the best solvent: its melting point, eutectic, liquid share, CSV + PNG
osnades eutectic thymol menthol -T 298.15 -o thymol_menthol   # eutectic point, liquid window, CSV + PNG
osnades eutectic "choline chloride" urea --dh-b 14600 --tm-b 406
osnades eutectic thymol menthol "decanoic acid" -T 298.15 --step 0.1 -o tmd   # ternary: eutectic, liquid share, CSV + PNG
```

![Paracetamol solubility vs temperature](../results/paracetamol_solubility_vs_T.png)

## All features

The pages are Overview, NADES workflow, Compound library, Jobs, Solubility, Temperature curves, NADES designer,
Setup and Settings.

* **NADES workflow** (second in the sidebar, after the Overview; the pages are ordered as you would use them) designs a multicomponent solvent step by step:
  1. **Solute**: pick it from the library, a preset, or enter a SMILES.
  2. **Components**: HBAs (choline chloride, betaine…), HBDs (polyols, amides, acids, sugars,
     terpenes) and optionally water, with min/max mole-fraction bounds. Templates are provided for
     ChCl + polyol, ChCl + acid, betaine and hydrophobic systems.
  3. **Properties**: missing σ-surfaces are queued for ORCA with one click (live progress). Fusion
     data are looked up (Cheméo + NIST) or entered.
  4. **Optimise**: the component mole fractions are searched on a simplex grid, then refined around
     the best points. Each composition is screened with batched openCOSMO-RS calls: the SLE solubility
     of the solute, and whether any component would crystallise (ln a_i vs. its ideal-solid limit), at
     every temperature of the range. Goals: highest solubility over the range, at the lowest
     temperature, in g/kg, or the largest gain for cooling crystallisation.
  5. **Results**: the best composition (mole and mass fractions, molar ratio), exact solubilities
     against the ideal solution, the solubility-vs-T curves of the top candidates, a composition map
     (ternary for 3 components), CSV export, and "Save as solvent". A **Phase diagram** tab computes
     the solid–liquid diagram of the solute-free solvent (binary for 2 components, ternary liquidus
     map for 3) with the chosen composition marked, its predicted melting point, the eutectic, and
     whether it stays liquid down to the coldest temperature of the range. Export the diagram as PNG
     (chosen solvent marked), the liquidus data as CSV, and a one-file summary CSV.

     If no composition on the grid stays liquid over the whole range, **Find a fully liquid
     composition** searches more finely: it looks for the lowest-melting composition within your bounds
     and re-runs the optimisation with every composition liquid at the coldest temperature (the grid
     often misses the narrow region near a ternary eutectic). If none can be liquid, it reports the
     lowest achievable melting point and the bounds it sits on, and offers to start the range just
     above that temperature or to change the components/bounds. `osnades design` does the same
     automatically (`--no-liquid-search` to skip).

  The same is available as `osnades design` (`--phase-diagram` adds the phase diagram).
* **Compound library**: add molecules or ions from presets, SMILES, XYZ, or existing `.orcacosmo`
  files. The library supports several conformers per species and shows a 3D viewer, σ-profiles
  and σ-moment descriptors.
* **Fusion data lookup**: when you add a neutral compound, its measured ΔH_fus and T_m are fetched
  automatically from [Cheméo](https://www.chemeo.com) (NIST and literature DSC values) and the
  [NIST WebBook](https://webbook.nist.gov) (including melting of individual crystal forms). The compound is matched by InChIKey, so only the exact molecule is accepted. The source
  reference (DOI) is stored with the species. If only a melting point is published, ΔH_fus is estimated
  with Walden's rule (ΔS_fus ≈ 56.5 J/mol/K) and flagged as an estimate. The library's **Fusion data**
  tab shows the status of every species (measured / entered by you / estimate / missing), searches
  all missing (or estimated, or all) species at once, and lets you review the results before saving.
  "Look up published values" on a single species lists every value found so you can pick another
  reference. Values you enter yourself are never overwritten unless you tick them.
* **Your own solvents**: switch on "Use as a solvent" for any neutral library species, tick
  "Also use it as a solvent" when adding a new molecule, or press "Save as solvent" on a custom
  mixture. These solvents then show up on the Solubility, Temperature curves and NADES pages (group
  "My solvents / custom") and in the CLI. They are stored in `data/library/solvents.json`.
* **Solubility**: ideal-solid SLE, `ln(xγ) = -ΔH_fus/R(1/T-1/T_m) + ΔCp/R(T_m/T-1-ln(T_m/T))`.
  * The *iterative* mode solves the equation self-consistently with a bracketed root search.
  * The *infinite-dilution* mode is the tutorial's non-iterative variant.
  * You can screen many solvents, scan temperature, add water (wt%) to any solvent, and get
    results as mole fraction, mass fraction and g/kg.
* **Temperature curves**: solubility vs T for many solvents at once, grouped by solvent class
  (ChCl NADES with polyol/amide or acid HBDs, betaine/hydrophobic DES, conventional solvents).
  Each panel picks a linear or log scale on its own. The page includes a temperature-gain table
  for picking cooling-crystallisation solvents, plus CSV and PNG export.
* **NADES**: 26 preset systems.
  * ChCl-based (Reline, Ethaline, Glyceline, organic acids, glucose), betaine-based, and
    hydrophobic (menthol/thymol/decanoic acid) systems.
  * A custom HBA:HBD:… builder with an electroneutrality check.
  * Pick a solute to compare its ideal mole fraction (γ = 1, from ΔH_fus/T_m/ΔCp only) with the
    openCOSMO-RS solubility in the designed mixture (x/x_ideal, ln γ, g/kg, and a T scan).
  * **Eutectic phase diagram** of an HBA + HBD pair: the liquidus of each component, the eutectic
    point, how far it lies below the ideal eutectic (how "deep" it is), and the composition window
    that is liquid at your operating temperature. Salts such as choline chloride are handled as ions,
    referenced to their pure molten salt. Approximate literature fusion data ship for water, ChCl, urea,
    glycerol, ethylene glycol, menthol, thymol, C8–C18 fatty acids, glucose, DMSO, lidocaine,
    trioctylphosphine oxide and the benchmark solutes.
  * **Ternary phase diagram** (switch *Components* to 3): the liquidus surface of three components
    (e.g. HBA + two HBDs) drawn as isotherms on a composition triangle, the ternary eutectic (refined
    locally to ±0.006 mole fraction) next to the ideal one, and the region that is liquid at your
    operating temperature (dotted line) with a table of those compositions. Download CSV/PNG or save
    the eutectic composition as a solvent. ln γ is computed on a temperature grid uniform in 1/T for
    all compositions in one batch and interpolated; each edge reproduces the binary diagram within
    ~0.5 K. Takes ~20 s for neutral components and ~15–60 s with a salt at the default 0.1 grid step.
  * Per-species activity coefficients (residual and combinatorial), the mixture σ-profile,
    and binary Gᴱ/RT curves.
* **Setup**: connects your own copy of ORCA in four steps (licence, folder, test, first molecules). It opens by itself
  while the library is empty; see [INSTALLATION.md](INSTALLATION.md#add-orca-and-compute-the-molecules).
* **ORCA backends**:
  * `native`: ORCA runs directly on the host.
  * `docker`: a Linux x86-64 ORCA build runs on macOS/arm64 through an amd64 container.
    ORCA is bind-mounted into the container, never copied into the image.

## The compound library

The library is empty at first. `osnades bootstrap` computes the species of the 26 preset solvents with your ORCA, and
`osnades bootstrap --all` adds the benchmark solutes and solvents (76 species in all; BP86/def2-TZVPD on GFN2-xTB
geometries) with their published fusion data. ORCA is not needed again until you add a compound. The files are covered by
the ORCA licence: see [DATA_LICENSE.txt](../DATA_LICENSE.txt) before you share them.

## Stand-alone ORCA scripts

The original batch scripts sit in the repository root and work independently of the `osnades` package:

```bash
python runORCA.py input.csv   # each "name","SMILES" row: smiles2xyz.py → createORCAinp.py → orca
```

`smiles2xyz.py` builds a UFF-optimised RDKit geometry. `createORCAinp.py` writes a B3LYP/def2-TZVP
single-point input. `input.csv` lists quercetin, glycerol and choline chloride.
