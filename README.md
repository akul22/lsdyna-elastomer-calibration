# Elastomer bumper impact in LS-DYNA: calibration, verification, validation and uncertainty

An LS-DYNA hyperelastic rubber card calibrated from published multi-mode test data, verified element by element against its own equations, and used in a rigid-impactor drop onto a bonded elastomer bumper. The impact model was checked for mesh, energy, contact, friction, Poisson's ratio and stretch range, cross-checked in Abaqus/Explicit, and run through a design study and a material-uncertainty propagation. The write-up follows the structure of a model credibility assessment (ASME V&V 40): context of use, code verification, calculation verification, validation, uncertainty and limitations.

Everything here is simulation, calibrated and validated against published data, hand estimates and a second solver. No physical tests of the bumper were run.

**Headline results** (1 kg rigid impactor, 2 m/s, 30 mm diameter x 15 mm bumper)

| Quantity | Result |
|---|---|
| Peak contact force | 806 N (95 % material-uncertainty band 782 to 844 N, +/-3.8 %) |
| Maximum compression | 6.23 mm, 42 % of height (band +/-9.4 %) |
| Coefficient of restitution | 0.99 elastic card, 0.87 with a fast viscoelastic spectrum |
| LS-DYNA vs Abaqus/Explicit | peak force +2.5 %, compression -1.9 %, COR -0.8 % |
| Held-out equibiaxial prediction | 9.8 % normalized RMS error up to stretch 2 |

![Force with uncertainty band](figures/07_force_uncertainty_band.png)

---

## Contents

1. [Context of use](#1-context-of-use)
2. [Part 1: material calibration](#2-part-1-material-calibration)
3. [Part 2: component impact model](#3-part-2-component-impact-model)
4. [Verification](#4-verification)
5. [Validation](#5-validation)
6. [Design study](#6-design-study)
7. [Uncertainty](#7-uncertainty)
8. [Limitations](#8-limitations)
9. [Repository layout and how to run](#9-repository-layout-and-how-to-run)

---

## 1. Context of use

The model is meant to support one decision: **choosing bumper height and compound stiffness to keep the peak force on a 1 kg impacting part below a target, for impacts at 1 to 3 m/s.** The quantities of interest are peak contact force first, then maximum compression and rebound (coefficient of restitution, COR). The verification and validation below are judged against that use: peak force must be robust, and anything that limits compression or rebound predictions is stated.

## 2. Part 1: material calibration

### Data

Treloar's 1944 data for an 8 % sulfur vulcanized natural rubber in uniaxial tension, equibiaxial tension and pure shear (planar tension), the classic multi-mode rubber data set. The values were extracted from the Abaqus benchmark input `rubberfit_ogden_n3.inp` (Abaqus Benchmarks, "Fitting of rubber test data") with `data/make_test_data.py`, converted from kgf/cm2 and nominal strain to MPa and stretch. The maximum nominal strains (6.64, 3.45 and 4.06) match the values stated in the benchmark documentation. Sources are in `data/SOURCES.md`.

### Fit

Mooney-Rivlin and Ogden (N = 2, 3) were fitted to **uniaxial and pure shear only**, with each mode weighted equally and the relative stress error that Abaqus uses, from 60 random starts per Ogden fit. **Equibiaxial was held back as a prediction.** Equibiaxial tension is also kinematically equivalent to uniaxial compression, so it is the mode that governs a bumper being squashed.

| Model | Uniaxial fit | Shear fit | Equibiaxial prediction, stretch <= 2 | Stable? |
|---|---|---|---|---|
| Mooney-Rivlin | 18.4 % | 3.1 % | 35.2 % | No: unstable above uniaxial stretch 2.13 |
| **Ogden N = 2** | **1.8 %** | **1.9 %** | **9.8 %** | **Yes, stretch 0.1 to 10, all six modes** |
| Ogden N = 3 | 1.7 % | 1.5 % | 6.1 % | Yes |

Errors are RMS error normalized by the maximum test stress in each mode (the relative RMS error is dominated by the near-zero first points). Drucker stability was checked in uniaxial, equibiaxial and planar tension and compression.

![Fit vs data](figures/01_fit_vs_data.png)

**Choosing N = 2 over N = 3.** On the main fit N = 3 predicts equibiaxial better (6.1 % vs 9.8 %), but a 300-replicate bootstrap of the calibration data showed the gain is within the scatter: N = 3 won in only 51 % of paired resamples (median difference -0.1 points, 95 % interval -4.4 to +7.5). N = 3 was also stable in only 87 % of replicates, against 100 % for N = 2, its constants were not identified by the data (terms cancelling at mu of +/-23 MPa), and its equibiaxial prediction band was wider (+/-24 % vs +/-14 % at stretch 2). By the plan's rule, the simpler model wins.

![Bootstrap](figures/02_bootstrap.png)

**Fitting only to the range of use did not help.** Restricting the fit to stretch <= 3 did not improve the in-range errors and made the full-range prediction far worse, so the remaining small-strain error comes from the data (Treloar's small-strain shear stiffness is higher than his uniaxial data implies), not from the fitting choice.

**Final card:** Ogden N = 2, mu1 = 0.34427 MPa, alpha1 = 1.8408, mu2 = 3.681e-5 MPa, alpha2 = 7.3080 (Abaqus convention), small-strain shear modulus mu0 = 0.344 MPa (bootstrap 95 % interval 0.290 to 0.423 MPa). In LS-DYNA (`*MAT_OGDEN_RUBBER`, MAT_077_O, which writes the energy with mu/alpha), each term converts as mu_LS-DYNA = 2 mu_Abaqus / alpha. Poisson's ratio 0.499 (section 4).

### Rate dependence

Treloar has no rate data, so rate dependence was **bounded** rather than fitted:

- **Slow bound: the elastic card, no Prony terms.** A recent natural-rubber Prony series (stress relaxation, Polymers 2026) was examined and rejected: all its relaxation times are 6.5 s or longer, so during a millisecond impact it only adds a fixed, unknown stiffening (x1.44) and no damping.
- **Fast bound: a 4-term polybutadiene spectrum** (Mase and Kersten, Engineering of Sport 5, 2004, golf-ball core, TTS master curve to about 1e-8 s, LS-DYNA form). Its ratios G_i / G_inf were scaled to the Treloar mu0: G_i = 0.0529, 0.0488, 0.1990, 0.3540 MPa with beta_i = 70, 250, 8130, 324470 1/s. Loss factor about 0.09 at 100 Hz.

![Prony comparison](figures/04_prony_comparison.png)

## 3. Part 2: component impact model

A rigid flat impactor (1 kg) hits a cylindrical bumper (30 mm diameter, 15 mm tall) bonded to a rigid base.

| Item | Choice |
|---|---|
| Symmetry | Quarter model, symmetry planes x = 0 and y = 0 (forces and energies x 4 in all results) |
| Bumper mesh | 1 mm butterfly (O-grid) hex mesh with a rounded core, 4,680 elements, ELFORM 2 (fully integrated, selectively reduced) |
| Impactor | Rigid shell plate (`*MAT_RIGID`), z motion only, `*INITIAL_VELOCITY_RIGID_BODY` |
| Contact | `*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE`, segment-based (SOFT = 2), VDC = 10 % critical, friction 0.6 |
| Base | All bottom nodes fixed (bonded) |
| Outputs | Energies (GLSTAT, MATSUM), contact force (RCFORC), impactor motion (RBDOUT), base reaction (SPCFORC), d3plot every 0.25 ms |
| Post-processing | Contact force low-pass filtered at 1 kHz (zero-phase Butterworth); rebound read at separation |

Units throughout: mm, tonne, s, N, MPa, mJ. Every deck is written by `component/build_deck.py` from one row of `component/doe_cases.csv` or from command-line options.

**Getting a stable model took two separate fixes.** The first decks failed with NaN stresses. The diagnosis, from the time-step history and the element controlling it:

1. Standard penalty contact (SOFT = 1) between the nearly incompressible rubber and the rigid plate chattered (force jumping between 2 and 73 N per output step) and collapsed elements under the plate. Segment-based contact (SOFT = 2) fixed the early failures.
2. The first mesh had sliver elements (aspect ratio 2.7) along the 45 degree diagonal of the O-grid, next to the bonded base, which failed late in the run. A rounded-core mesh (worst aspect ratio 1.64) fixed those, but only together with SOFT = 2: each change alone was not enough.

Element formulations ELFORM -2 and ELFORM 1 (with type 6 hourglass control) were also tested; -2 failed the same way, and 1 survived only by going soft (hourglass energy 8 % of internal energy, peak force -12 %).

![Baseline impact](figures/06_baseline_impact.png)

## 4. Verification

### Code verification: does LS-DYNA reproduce the card?

One-element decks (`single_element/`) loaded slowly in uniaxial tension, equibiaxial tension and pure shear, compared with the analytical Ogden stresses from the Python fit:

| Mode | Stretch 1.5 | Stretch 2 | Stretch 3 | Stretch 4 |
|---|---|---|---|---|
| Uniaxial | -0.14 % | -0.17 % | -0.36 % | -0.70 % |
| Equibiaxial | -0.16 % | -0.31 % | -0.66 % | |
| Pure shear | -0.19 % | -0.22 % | -0.40 % | -0.73 % |

(Ogden N = 2, Poisson's ratio 0.499.) The larger maxima in the figure titles occur near stretch 1.1, where the stress is tiny and the start of the loading ramp adds a small dynamic wobble. Had LS-DYNA used the Abaqus form of the Ogden energy, the conversion would have been off by about 9 % at small stretch; the agreement confirms both the card and the conversion. The remaining small negative offset is the slight compressibility: at Poisson's ratio 0.495 the equibiaxial gap grew to -2.3 % at stretch 2 and -7.2 % at stretch 3, which is why 0.499 was chosen.

A one-element relaxation test (step to stretch 1.05 in 50 us, held for 50 ms) checked the fast Prony card: LS-DYNA follows the Prony prediction within 1 % of the long-term stress from 1 ms to 50 ms; before about 0.2 ms the element still rings after the 50 us ramp, so the early differences (-10 % at 0.1 ms) mix that dynamic response with the two fastest terms (3 us and 0.12 ms), which matter only at first contact. VFLAG = 0 (Green-strain rate) was used: the alternative VFLAG = 1 collapsed the time step with this spectrum in R16.1.

![Relaxation check](figures/05_relaxation_check.png)

![Single-element check](figures/03_single_element_check.png)

### Calculation verification: is the impact model converged and well behaved?

| Check | Result |
|---|---|
| Mesh (1 / 0.75 / 0.5 mm, 4,680 / 10,880 / 37,440 elements) | Peak force 806 / 801 / 801 N; compression 6.23 / 6.23 / 6.26 mm; 0.0 % change in peak force between the two finest |
| Energy balance | Total-energy drift 0.26 % up to separation; hourglass energy zero (ELFORM 2) |
| Contact damping VDC 0 / 10 / 20 % (first mesh, SOFT = 1) | Peak force within 1.4 %, COR within 0.007 |
| Friction 0.3 / 0.6 / 1.0 | Peak force 786 / 806 / 807 N; COR 0.968 / 0.992 / 0.996 |
| Poisson's ratio 0.495 vs 0.499 | Peak force -1.2 %, compression +1.0 % |
| Quasi-static compression vs hand estimate | Small-strain stiffness 1,171 N per unit strain, within 7 % of Gent's bonded-cylinder estimate (1,095 N, k = 1, S = 0.5) and 60 % above the lubricated bound (730 N); unchanged (+0.3 %) when the loading time was doubled |
| Stretch range | See below |

**Friction** saturates above 0.6, where the top surface sticks; at 0.3 partial slip dissipates 6 % of the impact energy. Peak force is insensitive to friction in the realistic range; rebound is not.

**Stretch check** (`component/check_stretch.py`, principal stretches at every element centre in every state up to separation): compression stays above 0.27 everywhere (validated limit 0.25, the equivalent of equibiaxial stretch 2). Tensile stretches above 2 occur only in the bottom layer near the outer edge, where the bonded base meets the bulging side, in near-pure-shear states (beta = ln l2 / ln l1 of about +0.08), which lie inside Treloar's shear data (to stretch 5.1). The only biaxial extrapolation is at 3 m/s with the elastic card (case D03), in up to 4.9 % of elements.

![Quasi-static check](figures/10_quasi_static_check.png)

## 5. Validation

- **Held-out data:** the card predicts Treloar's equibiaxial data, which it never saw, within 9.8 % normalized RMS error up to stretch 2 (bootstrap median 9.0 %, 95 % interval 3.1 to 16.4 %).
- **Second solver:** the baseline rebuilt in Abaqus/Explicit (`abaqus/`), with the same mesh, C3D8R elements with enhanced hourglass control, the fitted Ogden constants entered directly (no conversion) and general contact:

| Quantity | LS-DYNA | Abaqus/Explicit | Difference |
|---|---|---|---|
| Peak force | 806 N | 827 N | +2.5 % |
| Time of peak | 4.71 ms | 4.57 ms | -3.0 % |
| Max compression | 6.23 mm | 6.11 mm | -1.9 % |
| Contact time | 9.30 ms | 9.06 ms | -2.6 % |
| COR | 0.992 | 0.984 | -0.8 % |

Abaqus artificial strain energy was 2.7 % of internal energy and energy drift 0.01 %. Abaqus is slightly stiffer throughout, consistent with the differences in element formulation, volumetric energy term and contact surface thickness.

- **Hand estimate:** the quasi-static stiffness check in section 4.
- **No published component test** of this geometry was available, so there is no comparison with a physical drop test.

![Abaqus vs LS-DYNA](figures/11_abaqus_vs_lsdyna.png)

## 6. Design study

Eleven cases (`component/doe_cases.csv`) at friction 0.6, Poisson's ratio 0.499, 1 mm mesh:

| Case | Card | Height (mm) | Speed (m/s) | Peak force (N) | Max strain (%) | COR |
|---|---|---|---|---|---|---|
| D01 | elastic | 15 | 1 | 316 | 22.7 | 0.988 |
| D02 | elastic | 15 | 2 | 806 | 41.5 | 0.992 |
| D03 | elastic | 15 | 3 | 1580* | 56.0* | n/a |
| D04 | elastic | 20 | 1 | 255 | 21.1 | 0.994 |
| D05 | elastic | 20 | 2 | 599 | 39.4 | 0.993 |
| D06 | elastic | 20 | 3 | 1133* | 54.2* | n/a |
| V01 | fast VE | 15 | 1 | 334 | 20.0 | 0.875 |
| V02 | fast VE | 15 | 2 | 807 | 37.0 | 0.873 |
| V03 | fast VE | 15 | 3 | 1508 | 50.6 | 0.870 |

\* The 3 m/s elastic runs failed during unloading, after the peak; peak force and compression are kept, rebound is not. D03 is a biaxial extrapolation (section 4); D06's peak is provisional.

Effects relative to D02:

| Change | Peak force | Compression | COR |
|---|---|---|---|
| Height 15 -> 20 mm | -25.7 % | +26.4 % | +0.001 |
| Stiffness x0.7 | -6.6 % | +14.7 % | +0.001 |
| Stiffness x1.4 | +8.8 % | -12.8 % | -0.001 |
| Fast Prony spectrum | +0.1 % | -10.8 % | -0.119 |

![DOE summary](figures/08_doe_summary.png)

**Findings**

- **Speed dominates, nonlinearly:** doubling speed from 1 to 2 m/s multiplies peak force by 2.6, more than a linear spring's 2, because the Ogden curve stiffens at large compression.
- **Height is the design lever:** 15 to 20 mm cuts peak force by 26 % at 2 m/s.
- **Compound stiffness matters little for peak force:** a 30 to 40 % change in modulus moves peak force by only 7 to 9 %. The impact is energy-limited, so a softer compound compresses further and its large-strain stiffening recovers most of the force.
- **Rate dependence shows in rebound and compression, not peak force:** the fast spectrum changes peak force by +6 %, 0 % and -5 % at 1, 2 and 3 m/s, but cuts compression by 10 to 12 % and the COR from about 0.99 to 0.87.

## 7. Uncertainty

**Material data.** Twenty stable Ogden N = 2 constant sets drawn at random from the bootstrap replicates were run at the reference conditions (`build_deck.py --uq 20`). Three of the softest replicates failed during unloading and contribute peak force and compression only, so the softest constants are not dropped from those bands.

| Quantity | Mean | 95 % band (mean +/- 1.96 sd) | n |
|---|---|---|---|
| Peak force | 813 N | 782 to 844 N (+/-3.8 %) | 20 |
| Max compression | 6.13 mm | 5.55 to 6.70 mm (+/-9.4 %) | 20 |
| Contact time | 9.04 ms | 8.36 to 9.72 ms (+/-7.5 %) | 17 |
| COR | 0.992 | 0.991 to 0.994 (+/-0.2 %) | 17 |

Across the replicates peak force scales as mu0^0.17: the force a part sees is well determined by the data; how far the bumper squashes is less so. The COR and contact-time bands exclude the three softest replicates and are lower bounds on the spread.

![Uncertainty summary](figures/09_uq_summary.png)

**Uncertainty budget for peak force at 2 m/s**

| Source | Effect |
|---|---|
| Material data (bootstrap, 95 %) | +/-3.8 % |
| Rate dependence (elastic vs fast spectrum, 1-3 m/s) | 0 to +6 % |
| Second solver (Abaqus/Explicit) | +2.5 % |
| Friction 0.3 to 1.0 | -2.5 % to +0.1 % |
| Poisson's ratio 0.495 vs 0.499 | -1.2 % |
| Mesh (1 vs 0.75 mm) | 0.6 % |

For **rebound** the ranking reverses: the missing rate data moves the COR from 0.99 to 0.87, friction by up to 0.03, and the material data by 0.002. The missing rate data is the dominant uncertainty for rebound.

## 8. Limitations

- **No own test data.** The card is calibrated and validated against published data, the component against hand estimates and a second solver.
- **Compound mismatch.** The hyperelastic data is Treloar's natural rubber; the rate bound comes from a polybutadiene golf-ball core. The true rate dependence of Treloar's compound is unknown and only bracketed.
- **Small-strain data.** Treloar's small-strain points are sparse and scattered, and his shear and uniaxial data disagree at small strain; this limits the held-out accuracy at stretch below about 1.5.
- **Not modelled:** temperature dependence, Mullins softening, permanent set, rubber damage or failure.
- **Bonded corner.** The edge where the bonded base meets the free side is a stress singularity; elements there carry the highest stretches, and the 3 m/s elastic runs and finer meshes fail during unloading near it. Global results (force, compression) are mesh-converged; local stresses at that corner are not meaningful. A real part would have a fillet there.
- **Undamped elastic card after separation.** With no material damping the freely ringing bumper degrades after the impactor leaves; no reported result depends on that phase, and rebound is read at separation.
- **3 m/s elastic results.** D03 involves a biaxial extrapolation in up to 4.9 % of elements; D06's peak is provisional.
- **LS-DYNA stability check.** At Poisson's ratio 0.499 LS-DYNA reports the card stable only up to uniaxial stretch 4.99 (warning 41233), although the incompressible model is stable everywhere (all mu_i alpha_i > 0). No state in this project approaches that stretch.
- **Sub-millisecond rate response** of the fast Prony card is not verified below about 0.2 ms, where the test element rings after its fast loading ramp (section 4).
- **Assumed friction** (0.6, dry rubber on steel). Peak force is insensitive above 0.3; rebound is not.

## 9. Repository layout and how to run

```
data/            make_test_data.py, test_data.csv, SOURCES.md
calibration/     fit_hyperelastic.py, bootstrap.py, prony_cards.py, results (JSON, CSV), figures/
single_element/  build_single_element.py, run_single_element.py, compare_single_element.py,
                 one folder per mode (uniaxial, biaxial, shear, relaxation), figures/
component/       build_deck.py, run_cases.py, extract.py, doe_summary.py, check_stretch.py,
                 qs_check.py, uq_summary.py, uq_band_figure.py, make_final_results.py,
                 doe_cases.csv, results.csv (every run), results_final.csv (reported runs),
                 cases/<case_id>/ (main.k, mat_elastomer.k, case.json), figures/
abaqus/          build_inp.py, extract_abq_odb.py, compare_abq.py, abq_baseline.inp, history CSV
figures/         the README figures (collect_figures.py)
```

**Requirements:** LS-DYNA (R16.1 Student was used; four cores, 128K element limit), Python 3.11+ with the packages in `requirements.txt` (numpy, scipy, pandas, matplotlib, lasso-python), and optionally Abaqus 2021 for the cross-check. Windows Command Prompt syntax below; set `LSDYNA_EXE` if the solver is not at the Student default path.

```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt

:: Part 1: data and calibration (the Treloar data comes from the Abaqus benchmark input)
abaqus fetch job=rubberfit_ogden_n3
python data\make_test_data.py rubberfit_ogden_n3.inp
python calibration\fit_hyperelastic.py
python calibration\bootstrap.py
python calibration\prony_cards.py

:: Part 1: single-element verification
python single_element\build_single_element.py --pr 0.499 --model "Ogden N=2"
python single_element\run_single_element.py
python single_element\compare_single_element.py
python single_element\build_single_element.py --pr 0.499 --model "Ogden N=2" --prony br_fast --vflag 0
python single_element\run_single_element.py
python single_element\compare_single_element.py

:: Part 2: design study, checks and uncertainty
python component\build_deck.py --case all
python component\run_cases.py D01 D02 D03 D04 D05 D06 D07 D08 V01 V02 V03
python component\build_deck.py --uq 20
python component\run_cases.py U01 U02 ... U20
python component\extract.py <case ids>
python component\doe_summary.py
python component\uq_summary.py
python component\check_stretch.py D02 D03 D06 V03 D07
python component\qs_check.py qs120
python component\make_final_results.py
python component\uq_band_figure.py

:: Cross-check in Abaqus/Explicit
python abaqus\build_inp.py
cd abaqus
abaqus job=abq_baseline cpus=4 mp_mode=threads double=both interactive
abaqus python extract_abq_odb.py abq_baseline
cd ..
python abaqus\compare_abq.py

python collect_figures.py
```

Sensitivity cases are built with command-line options, for example `python component\build_deck.py --case-id fric03_v2s2 --friction 0.3`, `--case-id pr0495 --pr 0.495`, `--case-id mesh075 --mesh 0.75`, and the quasi-static case with `--case-id qs120 --qs-strain 0.3 --qs-ramp-ms 120`.

## References

- L.R.G. Treloar, "Stress-strain data for vulcanised rubber under various types of deformation," Trans. Faraday Soc. 40 (1944) 59-70.
- T. Mase and A.M. Kersten, "Experimental evaluation of a 3-D hyperelastic, rate-dependent golf ball constitutive model," The Engineering of Sport 5, vol. 2 (2004) 238-244.
- A.N. Gent, Engineering with Rubber (shape-factor correction for bonded blocks).
- ASME V&V 40-2018, Assessing Credibility of Computational Modeling through Verification and Validation.
- LS-DYNA Keyword User's Manual, Volume II, R16 (*MAT_OGDEN_RUBBER).

## License

MIT. LS-DYNA and Abaqus are products of Ansys and Dassault Systemes; this project used the free LS-DYNA Student version for educational, non-commercial work.
