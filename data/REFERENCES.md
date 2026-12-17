# Literature References & Data Separation Notes

All records below reflect the datasets stored in `data/` and the group's literature summary. Full bibliographic details (complete author lists, journal volume/pages, DOIs, and remaining article titles) should be verified directly from the original PDFs before final report submission.

## 1. Primary Data Sources

* **Ando et al. (2024)** — *Mechanical Characterization of Dissolving Microneedles: Factors Affecting Physical Strength of Needles*.
  * Files: `data/ando_2024_geometry_mechanics.csv`, `data/ando_2024_lidocaine_effect.csv`
  * Usage: Models 1, 2, 3, 5, and 6 (`n = 5`) enter the exploratory linear fracture-force regression. Model 4 lacks fracture-force data; Models 7 and 8 vary interspacing and needle count (excluded from the geometry fit).
  * Lidocaine effect dataset (0%, 3.75%, 7.5%, 15.0% w/w) consists of `approximate_graph_reading` values and is analyzed separately from the geometry regression.

* **Bian et al. (2025)** — *Enhanced Transdermal Delivery of Lidocaine Hydrochloride via Dissolvable Microneedles (LH-DMNs) for Rapid Local Anesthesia*.
  * File: `data/bian_2025_lidocaine_loading.csv`
  * Details: PVA 2488 (15% w/w), lidocaine HCl (35% w/w), water (50% w/w), 100 conical needles, height 800 um, reported total loading `24.0 +/- 2.84 mg/patch`.
  * Usage: Kept strictly separate from the Ando mechanical dataset and used only as a separate formulation/loading reference scenario.

## 2. Supplementary Literature Records (Excluded from Regression Pooling)

Source file: `data/supplementary_literature_mechanics.csv` (20 rows across 11 studies)

| Study | Title (if available) | Year | Geometry & Polymer | Measurement / Reported Value | Source File |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Abdelghany et al. (2019) | *(to be added from PDF)* | 2019 | Conical, PVA | Compression endurance `= 0.264 N/needle` (32 N array for 30 s) | `11.pdf` |
| Yan et al. (2021) | *(to be added from PDF)* | 2021 | Conical, CMC/PVA blends | Compression breaking force: `0.29` (1:5), `0.15` (5:1), `0.29` (1:2), `0.10` (2:1) N/needle | `10 (1).pdf` |
| Rojas et al. (2022) | *(to be added from PDF)* | 2022 | Square-based pyramidal, Silk fibroin/PVA | Compression/insertion application force (no numeric fracture force extracted) | `9.pdf` |
| Jin et al. (2025) | *(to be added from PDF)* | 2025 | Pyramidal, PVP/PVA blend | Max compression/strength (F6) `= 0.32 N/needle` at 0.4 mm | `pharmaceutics-17-01100.pdf` |
| Jia et al. (2025) | *Staggered Design of UV-Curable Polymer Microneedle Arrays with Increased Vertical Action Space* | 2025 | Conical & staggered, UV-curable resin | Single-needle fracture force: `0.93 +/- 0.05` (conv.); `0.53` (approx.), `0.38 +/- 0.05`, `0.32 +/- 0.05 N/needle` | `5(1).pdf` |
| Yang & Hahn (2026) | *(to be added from PDF)* | 2026 | Conical nanoporous, ETPTA + PEG | Single-needle fracture force: `0.72`, `0.71`, `0.61 N/needle` (20%, 30%, 40% PEG) | `6.pdf` |
| Panchal et al. (2026) | *Enhanced Stability and Transdermal Delivery of Semaglutide Using an L-Arginine Based Dissolving Microneedle System* | 2026 | Dissolving, HA/PETOX/L-arginine + semaglutide | Single-needle fracture force `= 3.47 N/needle` (array / 36) | `7.pdf` |
| Le Thanh et al. (2014) | *(to be added from PDF)* | 2014 | Hollow pyramidal & bevel-tip, SU-8 | Tip fracture force: `2.82 N` (pyramidal), `0.51 N` (bevel-tip) | `8.pdf` |
| Han et al. (2007) | *A Novel Fabrication Process for Out-of-Plane Microneedle Sheets of Biocompatible Polymer* | 2007 | Out-of-plane, Polycarbonate (PC) | Background context only (no comparable value extracted) | `Han_2007_J._Micromech._Microeng._17_1184.pdf` |
| Cheng et al. (2027) | *Poly(vinyl alcohol) dissolving microneedles for transdermal semaglutide delivery and anti-obesity therapy in rats* | 2027 | Conical, PVA | Axial compression force `> 0.3 N/needle` at 0.3 mm displacement | `1-s2.0-S0378517326010252-main.pdf` |
| Kamal et al. (FDA Science Forum, 2023) | *Investigation of formulation variables affecting the performance of Dissolvable Microneedles* (poster) | 2023 | Pyramidal, PVA + metoprolol succinate | Single-needle fracture force range: `0.1-0.4 N/needle` | `FDA Science Forum 2023 poster: Investigation of formulation variables affecting the performance of Dissolvable Microneedles` |

## 3. Items to Finalize Before Submission

* Add complete APA/DOI citations and remaining article titles directly from the downloaded PDFs.
* Add the exact literature/datasheet citation for the pure-PVA reference density range (`1.19-1.31 g/cm3`) configured in `config.json`.
* Verify citations corresponding to the legacy Module 3 dataset (`data/pva_mechanical_literature_data.csv`).
