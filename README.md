# ALS-SOD1-ADORE-TOFERSEN: Multi-Modal Translational Audit

Not yet passed internal AI review.

**Author:** Jacob M. Bailey (Independent Researcher) | **ORCID:** [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Preprint:** [ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.pdf](https://github.com/jmbailey-bio/ALS-SOD1-ADORE-TOFERSEN/blob/main/ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.pdf) ([Markdown](https://github.com/jmbailey-bio/ALS-SOD1-ADORE-TOFERSEN/blob/main/ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.md))  
**Preprint DOI:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24918181.svg)](https://doi.org/10.5281/zenodo.24918181) ([10.5281/zenodo.24918181](https://doi.org/10.5281/zenodo.24918181)) | **License:** MIT

## Overview

A live-verified, four-pillar computational translational audit responding to two late-2026 inflection points in amyotrophic lateral sclerosis (`ALS`):

1. The negative multinational Phase 3 **ADORE** randomized controlled trial of continuous daily solid oral edaravone (`FNP122`, `100 mg/day`; *The Lancet Neurology*, Dec 2026, `PMID:43051186`, `NCT05178810`, `N = 302` analyzed: Week 48 `ALSFRS-R` difference `+0.78`, `95% CI −1.44 to 3.00`, `p = 0.49`; distinct from FDA-approved cyclical oral suspension `RADICAVA ORS` `105 mg`).
2. The published September 10, 2026 *Communications Chemistry* study (`DOI: 10.1038/s42004-026-02200-6`; Takahashi, Muraki, Sue, Kubo, Kambe, & Furukawa, Keio University) and September 30, 2026 RCSB PDB release of de novo designed monomeric `SOD1` binder crystal structures (`PDB 23WU` complex with `#313-604`, `2.70 Å`; `23WS` apo parent `#313`, `1.80 Å`; `23WT` apo BLI-negative non-binder `#13136`, `3.00 Å`), evaluated alongside intrathecal **tofersen** (`QALSODY`, `NCT02623699` VALOR / `NCT04856982` ATLAS), **edaravone** (`RADICAVA ORS`), and **riluzole** (`RILUZOLE` / `TIGLUTIK`).

## Key Empirical Findings

- **Module 1 — Structural Epitope SASA & Clinical `SOD1` Variant Audit (`pdb_sod1_structure_sasa.py`):**
  - Open Targets `SOD1` (`ENSG00000142168`) → ALS (`MONDO_0004976`) overall score `0.8831` (`genetic_association = 0.9465`, `clinical = 0.9236`, `literature = 0.9975`).
  - Direct 160-point Shrake–Rupley SASA across `13` PDB structures shows `#313-604` buries `728.72 Å²` on mature `SOD1` (`22` residues, `1,412.33 Å²` total; `0` N-terminal `GSHM` `−3..0` tag contacts) in `23WU_A_C` (`NCS1`) and `619.55 Å²` (`20` residues, `Jaccard = 0.8261`) in `23WU_B_D` (`NCS2`; net `109.17 Å²` drop = `129.78 Å²` disordered high-B `Q153` [`132.6 Å²`] minus `20.61 Å²` offsetting gains; `Rwork = 0.2855` / `Rfree = 0.3351` in Table 1 [`0.2906` / `0.3439` mmCIF], `0` solvent atoms).
  - Extending Takahashi et al.'s published BLI mutagenesis (`I113E`, `F22Q`/`L52E`, `SOD1FG+C111S` `Kd = 2.0 ± 0.2 µM` vs. `SOD1MM` `4.7 ± 0.3 µM`, `L144F` crosslinking, and S–S oligomerization suppression — noting `#13136` `23WT` proved BLI-negative at the same dimer interface), `#313-604` caps the rigid homodimer patch (`2C9V` `PMID:16406071` `Jaccard = 0.5000`, `14/22` overlap; `9XJ0` `DOI: 10.47493/abantmedj.1817591` `0.5185`), masks **`22/22` (`100.0%`)** of epitope residues inside the `7VZF` amyloid fibril core (`14/22`, `63.6%` in `8IHV`), preserves a pre-organized fold vs. apo `#313` (`23WS:A`, `32.0%` sequence identity, `1.529 Å` Cα RMSD), maps direct ClinVar fALS contact hypotheses at **`V148G`/`V148I`** (`67.15 Å²`, **`3.64 Å` to `Tyr24`**, `3.90 Å` to `Phe22`; `NCS2` `3.51 Å` to `Gly23`) and **`I113T`** (`50.87 Å²`, `3.35 Å` to `Arg6`; exact ClinVar statuses across 11 variants: `7` Pathogenic, `2` Pathogenic/Likely pathogenic, `1` Likely pathogenic [`V148I`], `1` Conflicting [`D90A`]), and contacts engineered **`C111S`** (`18.18 Å²`, `3.36 Å` to `Arg6`), framing a rigid-overlay steric-overlap hypothesis with covalent `Cys111` stabilizers ebselen (`5O40` true two-sided BSA `307.93 Å²`, dual `Jaccard = 0.2917`, single chain-A `248.81 Å²` / `0.2500`; `6Z4G` `287.53 Å²`) and `S-XL6` (`8CCX` `171.35 Å²`, `0.1667`).
- **Module 2 — Multi-Cohort Postmortem Human ALS Transcriptomics (`geo_als_transcriptomics.py`):**
  - Exact default DESeq2 median-of-ratios normalization (`17,230` / `14,557` strictly positive reference genes) across `GSE124439` (`n = 176`, `95` donors) and `GSE153960` (`n = 1,640` matched RSEM, `421` donors; `79/95` donor overlap quantified, `342` strictly non-overlapping donors; symmetric handling of dual-platform `CGND-HRA-01288-2`; HC3-robust OLS adjustment for matched-cohort platform/libprep and brain-bank imbalance).
  - Spinal cord ALS (`163` vs. `56` donors) is dominated by massive microglial neuroinflammation (`CHIT1` `+3.483`, `q = 2.79×10⁻⁴⁰`; `CD68` `+1.213`, `TYROBP` `+1.160`, `TREM2` `+1.090`; zero glial increases pass FDR in Cerebellum, where residual oxidative/NRF2 and `UNC13A` FDR signals transparently flag potential RIN/PMI confounding).
  - Properly **Control-standardized pathway Z-scores (`Control mean = 0.0, SD = 1.0`)** reveal a sharp **cortical-vs-spinal dissociation** verified in non-overlapping donors across all regions: Oxidative/NRF2 `Z > +1.0` is a **minority in Motor Cortex (`13.6%`, `11.2%` non-ov), Frontal Cortex (`30.5%`, `37.4%` non-ov), and `GSE124439` (`35.5%`)**, but a **majority in end-stage Spinal Cord (`60.1%`, `60.6%` non-ov)**, with `Ox-Low / Glia-High` rates of `37.1%` (Motor Cortex), `25.8%` (Spinal Cord), `10.4%` (Frontal Cortex), and `6.6%` (`GSE124439`).
- **Module 3 — FDA FAERS QDE (`2017Q1–2026Q3`) & 2026 FDA Labels (`faers_als_therapies_analysis.py`):**
  - Passes `11/11` strict OpenFDA API contract assertions (`test_fetch_json_error_handling()`), executes and logs live OpenFDA harmonization queries (`74.5%` ALS `edaravone` `generic_name` drop-off), and processes all `39` official FDA FAERS QDE quarters (`233,448` distinct listed `DELETE` IDs → `87,569` actually removed from `2017Q1–2026Q3` `DEMO`; `616` superseded target records removed by globally-latest `primaryid` enforcement; **`N = 13,781,596`** Global, **`N = 4,666`** ALS-indication, **`6,579`** pooled 3-therapy `caseid`s) plus untruncated 2026 DailyMed SPL XML labels with exact Section/Table/Footnote locators.
  - Intrathecal `tofersen` accounts for `100.0%` (`90/90`) of ALS Suspect neuro-inflammatory/CSF reports (`21.58%`, Global `ROR = 193.75`, `IC025 = +6.20`), decomposing into **`53.3%` (`48/90`) intrinsic CNS inflammatory/ICP events** (`Myelitis`/`Transverse` `14`, `Meningitis Aseptic` `14`, deduplicated `Papilloedema`/`ICP` `12` [`13` Global], `Radiculopathy` `10` [`11` Global] vs. `0` `Radiculitis`), `6.7%` (`6/90`) CSF WBC/pleocytosis-only, and **`40.0%` (`36/90`) procedural/surveillance-only** (`Post-LP`/`CSF Protein`-only; duplicate-screening field completeness [non-missing age, sex, and tofersen start date] `50/110 = 45.5%` [`43/110 = 39.1%` day-level, `5` month-precision, `2` year-precision], `22908816`/`22784437` `29` days apart). Removing ALS-confounded `DYSPNOEA` detects no statistically significant `edaravone` hypersensitivity signal (`2.78%`, `ALS ROR = 1.14 [0.79–1.65]`, `3.9%` fatal), while ALS stratification unmasks `riluzole` `Narrow Neutropenia` (`ROR = 0.86 → 7.64`), `Broad ILD` (`44.06`), and `Broad DILI` (`3.85`). Exact Fisher DDIs report `PR` alongside `OR` (`Eda+Ril` vs. `Eda` `DILI` `OR = 3.24`, `PR = 3.21`, `q = 0.035`; `Ril+Eda` vs. `Ril` `OR = 1.25 [0.57–2.77]`, `PR = 1.24`, `q = 0.936`; `Ril+CYP1A2i` excluding documented non-systemic routes/products [ophthalmic `Ciloxan`/topical/IUD/extracorporeal; `n = 32` Global with route `ORAL` `5`, `OTHER` `2`, `UNKNOWN` `7`, blank `18`], `0/32` DILI, `OR = NA`).
- **Module 4 — RDKit Proxy CNS MPO & 2D Hypotheses (`validate_als_cns_chemistry_rdkit.py`):**
  - Enforces exact Wager et al. (2010) Table 1 `HBD` breakpoints (`0.5` and `3.5`): clinical `edaravone` (`CID 4021`) scores `5.63/6.00` (`riluzole` `5.44`, `troriluzole` `3.24`, `4-PBA` `5.70`) despite rapid Phase II UGT/sulfotransferase inactivation documented for `RADICAVA ORS` (`57%` F, `4.5–9 h` `t1/2` §12.3). Six zero-PAINS/zero-Brenk untested 2D hypotheses (`ALS-OX-1..3`, `ALS-GLU-1..3`, `MPO 5.38–5.83`, `TPSA 45.59–61.03 Å²`, `QED 0.794–0.880`) are staged with explicit metabolic/structural caveats for prospective ADME testing.

## Repository Contents

| File | Description |
|---|---|
| `pdb_sod1_structure_sasa.py` | Module 1: RCSB PDB 160-pt two-sided Shrake–Rupley SASA, Open Targets & ClinVar audit |
| `sod1_pdb_interface_sasa.csv`, `sod1_complex_comparison.csv`, `sod1_variant_contact_audit.csv` | Tracked Module 1 empirical outputs |
| `geo_als_transcriptomics.py` | Module 2: Exact DESeq2 + HC3-OLS batch-adjusted `GSE124439` & `GSE153960` audit |
| `geo_als_audit_results.csv`, `geo_als_cohort_summary.csv`, `geo_als_donor_subtypes.csv` | Tracked Module 2 empirical outputs |
| `faers_als_therapies_analysis.py` | Module 3: 39-quarter FDA FAERS QDE, exact Fisher DDIs, 11-test OpenFDA contract & DailyMed 2026 labels |
| `faers_als_results.csv`, `faers_als_ddi_results.csv`, `fda_als_labels_2026.csv` | Tracked Module 3 empirical outputs |
| `validate_als_cns_chemistry_rdkit.py` | Module 4: PubChem SMILES, Wager (`0.5/3.5`) proxy CNS MPO, PAINS/Brenk & 6 untested 2D hypotheses |
| `als_cns_chemistry.csv` | Tracked Module 4 empirical output |
| `make_als_figures.py` | Generates all four 300-DPI figures reading strictly from tracked CSVs |
| `figures/Figure1..4_*.png` | Four publication-grade 300-DPI PNG figures |
| `ALS_SOD1_ADORE_Tofersen_Translational_Audit_Preprint.md` / `.pdf` & `build_pdf.py` | Full manuscript Markdown, Chrome headless PDF builder, and compiled preprint PDF |

## Reproducibility

```bash
UV_PKGS="--with requests --with biopython --with scipy --with statsmodels --with matplotlib --with pandas --with numpy --with rdkit --with pymupdf --with openpyxl --with pillow --with markdown"
uv run $UV_PKGS python3 pdb_sod1_structure_sasa.py
uv run $UV_PKGS python3 geo_als_transcriptomics.py
uv run $UV_PKGS python3 faers_als_therapies_analysis.py
uv run $UV_PKGS python3 validate_als_cns_chemistry_rdkit.py
uv run $UV_PKGS python3 make_als_figures.py
uv run $UV_PKGS python3 build_pdf.py
```
