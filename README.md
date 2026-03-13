# The Female Biomarker Challenge: Sex-Specific Network Robustness Constrains Biological Age Estimation and Geroscience Trial Design

**Angus Silas Harding\*, Jim Coward, Tianhai Tian**

> *Manuscript submitted to bioRxiv. This repository accompanies the preprint and contains all code required to reproduce the analyses, figures, and tables.*

---

## Abstract

A current impediment to bringing anti-aging therapies to market is the lack of accepted clinical endpoints that fit within reasonable trial time horizons and budgets. Recent theoretical models predict that sparse sampling of interconnected physiological subsystems can capture the essential dynamics of aging, suggesting that sparse biomarker panels could serve as surrogate endpoints for geroscience clinical trials. Here, we test this prediction using NHANES 1999–2018 data linked to the National Death Index. To overcome variable dropout caused by between-subsystem collinearity, we developed a two-stage dimensionality reduction architecture: Generalized Additive Models first compress each multi-variable subsystem into a single non-linear mortality risk score, which is then integrated via Levine's biological age algorithm. The resulting biological age estimates outperformed chronological age in predicting mortality and all fourteen age-related diseases examined, and detected the effects of diet, sleep, and physical activity on biological aging. Sex-stratified analysis revealed that the mortality sex gap penetrates to every physiological subsystem measured, with males and females requiring different biomarker panels — consistent with sex-specific differences in physiological network topology. Critically, male biological age was substantially more sensitive to both mortality prediction and lifestyle interventions than female biological age, a robustness–sensitivity trade-off predicted by network resilience theory. These findings carry direct implications for trial design: older males currently offer the most favourable signal-to-noise ratio for proof-of-concept geroscience trials using standard pathology tests, while the development of validated female-specific biomarker panels — capable of resolving the more distributed aging signal imposed by greater female physiological robustness — should be treated as an urgent and independent research priority.

---

## License

This repository is released under the **MIT License** — see [`LICENSE`](LICENSE) for the full text.

```
MIT License  Copyright (c) 2025 Angus Silas Harding, Jim Coward, Tianhai Tian
```

We release this code in the open-source spirit: science moves faster when methods are transparent, reproducible, and freely buildable-upon. You are free to use, adapt, and redistribute this code for any purpose — academic, commercial, or otherwise — provided the original authors are credited.

---

## Attribution and Acknowledgements

The biological age estimation framework implemented here builds directly on two foundational prior works. **If you use this code or the biological age pipeline, please cite both papers.**

**Original PhenoAge algorithm:**
> Levine, M.E., Lu, A.T., Quach, A., et al. (2018). An epigenetic biomarker of aging for lifespan and healthspan. *Aging*, 10(4), 573–591.
> https://doi.org/10.18632/aging.101414

**BioAge R toolkit:**
> Kwon, D. and Belsky, D.W. (2021). A toolkit for quantification of biological age from blood chemistry and organ function test data: BioAge. *GeroScience*, 43(6), 2795–2808.
> https://doi.org/10.1007/s11357-021-00445-6
> GitHub: https://github.com/danbelsky/BioAge

The `phenoage_calc` function in `functions/bioaRxiv_manuscript_functions.R` is adapted from the Kwon & Belsky BioAge repository. The two-stage GAM compression architecture and all sex-stratified analyses are original contributions of the present study.

---

## Repository Structure

```
harding_et_al_github/
│
├── functions/
│   └── bioaRxiv_manuscript_functions.R   # Core reusable functions: df_qc,
│                                         # min_max, check_normalization,
│                                         # model_comparison,
│                                         # model_validate_across_sets,
│                                         # phenoage_calc
│
├── data_cleaning/
│   ├── nhanes_raw_data_clean/
│   │   └── code/
│   │       └── physical_activity_wrangle.R   # Wrangles NHANES PAQ files into
│   │                                         # MET-min/week scores
│   ├── mortality_cleaning/
│   │   └── NHANES_Mortality_Data_Clean/
│   │       └── NHANES_mort_to_csv.R          # Parses CDC linked mortality
│   │                                         # fixed-width files into CSV
│   └── clean_data/                           # Output directory for cleaned CSVs
│                                             # (not tracked in git; see Data
│                                             # Availability below)
│
└── manuscript/
    ├── phenoage_data_prep/
    │   └── code/
    │       ├── male_system_dataframe_preparation_proper.R   # Builds male
    │       │                                                # biomarker matrix
    │       └── female_system_dataframe_preparation_proper.R # Builds female
    │                                                        # biomarker matrix
    │
    ├── bioage_calculation_analysis/
    │   └── bioage_calculation_and_analysis.R  # Core analysis: GAM subsystem
    │                                          # models, PhenoAge calculation,
    │                                          # train/test validation, Cox HRs,
    │                                          # BioAge advance analysis
    │                                          # Produces: male_bioage.csv,
    │                                          # female_bioage.csv (required by
    │                                          # all downstream scripts)
    │
    ├── figure_1_and_table_two/
    │   └── figure_1_table_2.R    # Mortality probability, survival curves,
    │                             # cumulative hazard; Cox HR table (Table 2)
    │
    ├── table_three/
    │   └── table_three.R         # Age-stratified Cox HRs by sex (Table 3)
    │
    ├── table_four/
    │   └── table_four.R          # Disease probability plots; disease mortality
    │                             # HRs and sex odds ratios (Table 4)
    │
    ├── bioage_disease_analysis/
    │   └── bioage_disease_analysis.R  # BioAge advance vs 14 diseases;
    │                                  # forest plots (Figure 5)
    │
    ├── exercise/
    │   └── physical_activity_analysis.R  # BioAge advance vs physical activity;
    │                                     # mortality risk, scatter, boxplots
    │                                     # (Figure 8)
    │
    ├── diet/
    │   └── diet_analysis.R       # BioAge advance vs HEI diet score;
    │                             # mortality risk, scatter, boxplots (Figure 6)
    │
    └── insomnia/
        └── insomnia_analysis.R   # BioAge advance vs insomnia; survival curves,
                                  # boxplots, Wilcoxon, Cliff's Delta (Figure 7)
```

---

## Dependencies

All analyses were conducted in **R**. The following packages are required:

| Package | Version tested | Purpose |
|---|---|---|
| tidyverse | ≥ 2.0 | Data wrangling and plotting (dplyr, ggplot2, etc.) |
| survival | ≥ 3.5 | Cox proportional hazards models |
| survminer | ≥ 0.4 | Kaplan–Meier and survival curve plots |
| mgcv | ≥ 1.9 | Generalized Additive Models (subsystem risk scores) |
| flexsurv | ≥ 2.2 | Gompertz survival model (PhenoAge algorithm) |
| caret | ≥ 6.0 | Train/test partitioning and confusion matrices |
| pROC | ≥ 1.18 | AUC-ROC calculation |
| PRROC | ≥ 1.3 | AUC-PR calculation |
| fmsb | ≥ 0.7 | Nagelkerke R² |
| moments | ≥ 0.14 | Skewness and kurtosis |
| effsize | ≥ 0.8 | Cliff's Delta effect size |
| forestplot | ≥ 3.1 | Forest plots |
| MASS | ≥ 7.3 | Box–Cox transformation |
| car | ≥ 3.1 | Yeo–Johnson transformation |
| data.table | ≥ 1.14 | Fast data concatenation |
| heiscore | ≥ 0.1 | Healthy Eating Index scoring from NHANES |
| haven | ≥ 2.5 | Reading NHANES `.XPT` files |
| readr | ≥ 2.1 | Reading fixed-width mortality files |

Install all packages with:

```r
install.packages(c(
  "tidyverse", "survival", "survminer", "mgcv", "flexsurv",
  "caret", "pROC", "PRROC", "fmsb", "moments", "effsize",
  "forestplot", "MASS", "car", "data.table", "haven", "readr"
))

# heiscore is available on CRAN but may require separate installation:
install.packages("heiscore")
```

> **Note on `fmsb`:** If `install.packages("fmsb")` fails, install via the RStudio Packages pane.

---

## Reproducing the Analysis

Scripts must be run in the order below. Each script saves its outputs to an `output/` subdirectory within its folder, which downstream scripts read from.

**Step 1 — Data cleaning** (requires raw NHANES files; see Data Availability)

```
data_cleaning/mortality_cleaning/NHANES_Mortality_Data_Clean/NHANES_mort_to_csv.R
data_cleaning/nhanes_raw_data_clean/code/physical_activity_wrangle.R
```

**Step 2 — Build sex-specific biomarker matrices**

```
manuscript/phenoage_data_prep/code/male_system_dataframe_preparation_proper.R
manuscript/phenoage_data_prep/code/female_system_dataframe_preparation_proper.R
```

**Step 3 — Biological age calculation and core analysis**

```
manuscript/bioage_calculation_analysis/bioage_calculation_and_analysis.R
```

This script produces `male_bioage.csv` and `female_bioage.csv`, which are required by all scripts in Step 4.

**Step 4 — Manuscript figures and tables** (order within this step is arbitrary)

```
manuscript/figure_1_and_table_two/figure_1_table_2.R
manuscript/table_three/table_three.R
manuscript/table_four/table_four.R
manuscript/bioage_disease_analysis/bioage_disease_analysis.R
manuscript/exercise/physical_activity_analysis.R
manuscript/diet/diet_analysis.R
manuscript/insomnia/insomnia_analysis.R
```

> **File paths:** All scripts use placeholder paths (`"insert_filepath_here"`) that must be replaced with your local directory paths before running. Each cleaning script also exposes `RAW_DATA_PATH` and `CLEAN_DATA_PATH` variables at the top of the file for convenience.

---

## Data Availability

This study uses publicly available data from two CDC sources:

**NHANES 1999–2018** (biomarker, questionnaire, and demographic data)
- Download: https://www.cdc.gov/nchs/nhanes/
- Cycles used: 1999–2000 through 2017–2018 (ten two-year cycles)
- Files required: demographic, laboratory (biochemistry, CBC, hsCRP, etc.), questionnaire (physical activity), and examination modules — specific file codes are referenced in each cleaning script.

**NHANES Linked Mortality Files** (National Death Index linkage through December 2019)
- Download: https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/
- Files required: `NHANES_[YYYY]_[YYYY]_MORT_2019_PUBLIC.dat` for all ten cycles.

Raw data files are not included in this repository. Place downloaded files in a directory of your choice and update the `RAW_DATA_PATH` variable at the top of the relevant cleaning script.

---

## Contact

| Author | Affiliation | Email |
|---|---|---|
| **Dr Angus Silas Harding, PhD** *(corresponding)* | BH Biotech Pty Ltd | angus.harding@bhbiotech.com.au |
| Dr Jim Coward, MD-PhD | ICON Cancer Care | drjcoward@icon.team |
| Dr Tianhai Tian, PhD | School of Mathematics, Monash University | Tianhai.Tian@monash.edu |

For questions about the code, please open a GitHub issue. For questions about the science, contact the corresponding author directly.
