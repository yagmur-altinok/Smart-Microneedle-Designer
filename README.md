# Smart Microneedle Designer (Group 2)

A Python-based computational workflow for preliminary mechanical-stability modeling, constrained geometric optimization, and literature-informed drug-loading sensitivity analysis of conical dissolving poly(vinyl alcohol) (PVA) microneedle arrays.

> **Scientific Caution:** The optimization result is a **preliminary model-based candidate**, not an experimentally validated optimum. Regression uses only **n = 5** comparable literature observations (Ando et al., 2024, Models 1, 2, 3, 5, and 6). Force thresholds and pure-PVA density values are configurable modeling assumptions rather than clinical standards or measured drug-loaded formulation densities.

## Project Objectives

* Fit an exploratory linear model relating single-needle fracture force to base diameter and needle height using comparable conical PVA microneedle data.
* Evaluate out-of-sample error cautiously via leave-one-out cross-validation (LOOCV) comparing diameter-only and diameter-plus-height models.
* Run multi-start constrained optimization (`scipy.optimize` SLSQP) to maximize conical array volume subject to a configurable minimum predicted fracture-force constraint.
* Keep incompatible mechanical datasets and formulation/drug-loading records strictly separated (never pooled into the primary regression).
* Retain the earlier Module 3 mechanical-stability workflow alongside the expanded proposal-aligned pipeline.

## Repository Structure

text
Smart-Microneedle-Designer/
|-- smart_microneedle_designer_proposal_aligned.py  # Main proposal-aligned pipeline
|-- config.json                                     # Configurable model/optimization parameters
|-- requirements.txt                                # Python package requirements
|-- .gitignore                                      # Git ignore rules
|-- README.md                                       # Project documentation
|-- data/
|   |-- ando_2024_geometry_mechanics.csv            # Models 1-8 (Models 1,2,3,5,6 used; n=5)
|   |-- ando_2024_lidocaine_effect.csv              # Approx. graph readings (0-15% w/w lidocaine)
|   |-- bian_2025_lidocaine_loading.csv             # Separate formulation record (35% w/w; 24.0 +/- 2.84 mg/patch)
|   |-- supplementary_literature_mechanics.csv      # 20 non-pooled supplementary literature records
|   |-- pva_mechanical_literature_data.csv          # Legacy Module 3 dataset
|   `-- REFERENCES.md                               # Literature citations and notes
|-- outputs/                                        # 23 generated files (15 CSV tables, 8 PNG figures)
|-- scripts/
|   `-- mechanical_stability.py                     # Legacy Module 3 script
`-- results/
    |-- mechanical_model_summary.txt                # Legacy Module 3 summary
    `-- mechanical_stability_validation.csv         # Legacy Module 3 validation table


## Configuration (`config.json`)

* `minimum_fracture_force_n_per_needle`: `0.1` N/needle (adjustable screening assumption, not a clinical standard)
* `formulation_density_g_per_cm3`: `1.25` g/cm³ (midpoint working proxy of pure-PVA reference range `[1.19, 1.31]` g/cm³; not measured drug-loaded dry density)
* `drug_mass_fraction`: `0.15` (primary 15% w/w lidocaine scenario; sensitivity also checks 3.75%, 7.5%, and separate Bian 35% w/w formulation)

## Methodology & Key Formulas

1. **Exploratory Linear Fracture-Force Model (Ando et al., 2024; n = 5):**
   $$F_{\text{pred}}(D, H) = \beta_0 + \beta_D D + \beta_H H$$
   Fitted coefficients (`outputs/exploratory_mechanical_fit.csv`):
   * $\beta_0 = 0.05348\ \text{N/needle}$
   * $\beta_D = 0.001716\ \text{N/}(\text{needle}\cdot\mu\text{m})$
   * $\beta_H = -0.0003785\ \text{N/}(\text{needle}\cdot\mu\text{m})$
   * Training $R^2 = 0.9860$ *(exploratory fit on a very small dataset)*

2. **Conical Array Volume:**
   $$V_{\text{array}} = N \cdot \frac{1}{3}\pi \left(\frac{D}{2}\right)^2 H$$
   With $D$ and $H$ converted to cm so $V_{\text{array}}$ is in $\text{cm}^3$, and $N = 121$ assumed needles/patch.

3. **Constrained Optimization:**
   Maximize $V_{\text{array}}$ over $(H, D)$ using multi-start SLSQP (6 initial designs) subject to $F_{\text{pred}}(D, H) \ge F_{\min}$ (`0.10 N/needle`).

4. **Theoretical Drug-Loading Sensitivity Estimate:**
   $$m_{\text{drug}}\ (\text{mg}) = V_{\text{array}}\ (\text{cm}^3) \times \rho\ (\text{g/cm}^3) \times w_{\text{drug}} \times 1000$$
   Evaluated across $\rho \in \{1.19, 1.25, 1.31\}\ \text{g/cm}^3$ and $w_{\text{drug}} \in \{0.0375, 0.075, 0.15, 0.35\}$.

## Summary of Generated Results

| Metric | Value | Source File |
| :--- | :--- | :--- |
| LOOCV (Diameter only, n = 5) | MAE = 0.0688 N, RMSE = 0.0804 N, $Q^2 = -0.8354$ | `outputs/model_validation_summary.csv` |
| LOOCV (Diameter + Height, n = 5) | MAE = 0.0228 N, RMSE = 0.0259 N, $Q^2 = 0.8090$ | `outputs/model_validation_summary.csv` |
| Best measured comparable design (Model 6) | $H = 1133\ \mu\text{m}$, $D = 300\ \mu\text{m}$, AR = 3.8, $F = 0.135 \pm 0.015\ \text{N}$, $V_{\text{array}} = 3.230 \times 10^{-3}\ \text{cm}^3$ | `outputs/best_measured_candidate.csv` |
| Optimized candidate (SLSQP, 6 starts) | $H = 1133.0\ \mu\text{m}$, $D = 310.0\ \mu\text{m}$, AR = 3.655, $F_{\text{pred}} = 0.1565\ \text{N}$, $V_{\text{array}} = 3.449 \times 10^{-3}\ \text{cm}^3$ | `outputs/optimized_design_candidate.csv` |
| Drug mass (15% w/w, $\rho = 1.25\ \text{g/cm}^3$) | 0.6467 mg (needle volume only) | `outputs/optimized_design_candidate.csv` |
| Drug-loading sensitivity range (3.75%-35% w/w) | 0.1539 mg to 1.5814 mg (needle volume only) | `outputs/drug_loading_sensitivity.csv` |

> **Data Separation Note:** Model 4 in `ando_2024_geometry_mechanics.csv` lacks fracture-force data, and Models 7-8 vary interspacing/needle count, so only Models 1, 2, 3, 5, and 6 enter the regression. All 20 records in `supplementary_literature_mechanics.csv` and the Bian et al. (2025) formulation record remain excluded from regression pooling. In particular, the needle-volume calculation (1.44-1.58 mg at 35% w/w) is not directly comparable to Bian et al.'s total patch loading (`24.0 +/- 2.84 mg/patch`).

## Key Generated Figures (`outputs/`)

* `proposal_results_overview.png` — Overall summary panel
* `geometry_vs_fracture_force.png` — Geometry vs. single-needle fracture force
* `loocv_residual_plot.png` — LOOCV residuals for model comparison
* `optimization_candidate.png` — Constrained optimization candidate view
* `design_geometry_drug_loading_map.png` — Design-space map of geometry and drug loading
* `design_tradeoff_drug_loading_vs_strength.png` — Drug-loading vs. mechanical-strength trade-off
* `ando_lidocaine_effect.png` — Approximate lidocaine loading trend (0-15% w/w)
* `supplementary_compression_comparison.png` — Non-pooled literature comparison

## Installation & Usage

bash
pip install -r requirements.txt
python smart_microneedle_designer_proposal_aligned.py


Legacy Module 3 script (kept intact):

bash
python scripts/mechanical_stability.py


*Windows note:* `requirements.txt` pins `pandas>=2.0,<3` because Microsoft Store Python 3.12 on Windows 11 may trigger an Application Control DLL block when importing `pandas` 3.x.

## AI Usage Disclosure

AI-assisted tools were used during development to help debug Python/environment issues, troubleshoot Git/GitHub workflows, structure documentation (`README.md` / `REFERENCES.md`), and review presentation/report clarity. All extracted literature values, model outputs, scientific caveats, and final repository contents were reviewed by the project group.

## References

**Primary Data Sources**

* **Ando et al. (2024)** — *Mechanical Characterization of Dissolving Microneedles: Factors Affecting Physical Strength of Needles.* (Conical PVA geometry, fracture force, and lidocaine effect.)
* **Bian et al. (2025)** — *Enhanced Transdermal Delivery of Lidocaine Hydrochloride via Dissolvable Microneedles (LH-DMNs) for Rapid Local Anesthesia.* (Separate PVA-based lidocaine HCl drug-loading formulation record; not pooled into the mechanical regression.)

**Supplementary Literature & Density Note**

* Supplementary non-pooled literature comparisons (10 additional studies plus Kamal et al., FDA Science Forum 2023) and data separation notes are documented in [data/REFERENCES.md](data/REFERENCES.md).
* The pure-PVA reference density range (`1.19–1.31 g/cm³`, midpoint `1.25 g/cm³`) is stored as a working assumption in `config.json`; its exact datasheet/literature citation is listed among the items to finalize before submission.
