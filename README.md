# FoodPFAS

Code for the manuscript

> Su, W., Chen, M. & Jiang, D. *Global whole-diet exposure to per- and polyfluoroalkyl substances and mitigation
> strategies* (submitted to *Science*).

The code (1) estimates the concentration of PFOS, PFOA, PFNA and PFHxS (ΣPFAS) in every food item of 188 countries from a
compiled database of 11,369 food measurements and a cross-validated concentration model; (2) combines these concentrations
with FAOSTAT food balance sheets and bilateral trade data to estimate dietary intake with and without trade, the PFAS
embedded in international food trade and its uncertainty (1,000 Monte Carlo draws); and (3) estimates the cuts in PFAS
concentrations needed for each country to reach the EFSA tolerable level under single and combined policies, and two
regional strategies (broad and targeted) for 31 regions.

## Repository layout

```
FoodPFAS/
├── run_all.sh             runs every step and figure in order (about 6 minutes)
├── 01_Data/
│   ├── 01_Raw/            public raw data, downloaded by the user (see 01_Data/01_Raw/README.md);
│   │                      Natural Earth country shapes and attributes are included
│   └── 02_Processed/      provided input tables (2 files) + all files written by the scripts
├── 02_Analysis_Code/
│   ├── data_compilation/  how the concentration database was compiled (not needed to run the analysis)
│   ├── analysis/          analysis steps 6-9, run in step order
│   ├── figures/           one script per main-text figure (Figs. 1-5)
│   └── supplementary/     one script per supplementary figure (figs. S1-S12)
└── 04_Figures/            figures written by the scripts (.png, .pdf) with their source data (..._source_data.xlsx)
```

Every script finds the project folder from its own location, so the repository can be run as cloned.

## Installation

Python 3.10 or later:

```
pip install -r requirements.txt
```

Tested with Python 3.13, numpy 2.5, pandas 3.0, scipy 1.18, scikit-learn 1.9, matplotlib 3.11 and openpyxl 3.1.

## Data

All data are public. Two input tables are provided in `01_Data/02_Processed`:

| File | Content |
|---|---|
| `FoodPFAS_master_long.csv` | compiled concentration database: one row per dataset × food × compound × statistic, with source, country, sampling years, food classification (FAO food balance sheet item), compound, number of samples, detection frequency and lower-, middle- and upper-bound values (ng g⁻¹ wet weight); official monitoring data and peer-reviewed studies (materials and methods) |
| `FAOSTAT_trade_matrix_2020_2022_qty.csv.gz` | FAOSTAT detailed trade matrix, import and export quantities 2020-2022, filtered from the bulk download |

The remaining raw datasets (FAOSTAT food balance sheets, FAO FishStat trade by partner and World Bank income groups) are
downloaded from their public sources; `01_Data/01_Raw/README.md` lists the source, file names and folder of each.

## Running the analysis

```
bash run_all.sh
```

or run the scripts one by one from their own folders (`python <script>`), analysis steps first:

| Step | Script | Main output (`01_Data/02_Processed`) |
|---|---|---|
| 6 | `analysis/step6_intake_notrade.py` | cleaned concentration records, food supply of 188 countries (2020-2022), data grades and data coverage |
| 7 | `analysis/step7_global_concentration.py` | concentration of every country × food item × compound (`FoodPFAS_global_concentration_long.csv`), cross-validation (table S8) and calibrated prediction intervals (table S9) |
| 8 | `analysis/step8_trade_weighting.py` | trade-weighted concentrations, EDI with and without trade (`FoodPFAS_trade_intake_country.csv`), bilateral PFAS flows (`FoodPFAS_trade_virtual_flows.csv`) |
| 9 | `analysis/step9_montecarlo.py` | 95% uncertainty intervals by country and continent, continent source matrix (1,000 draws) |

Random seeds are fixed, so all results are reproducible; a clean run of `run_all.sh` reproduces every number in the
manuscript.

## Figures and tables

| Item | Script |
|---|---|
| Fig. 1 | `figures/fig1_exposure_trade.py` |
| Fig. 2 | `figures/fig2_trade.py` |
| Fig. 3 | `figures/fig3_key_countries.py` |
| Fig. 4 | `figures/fig4_targets.py` (single policies: cut needed by country) |
| Fig. 5 | `figures/fig5_strategies.py` (combined regulation; broad and targeted strategies; tables S11 and S12) |
| figs. S1-S12 | `supplementary/figS01_TopCountries.py` … `supplementary/figS12_ModelValidation.py` (numbered as in the supplementary materials) |

Values of the supplementary tables: tables S1-S2, `FoodPFAS_MC_intake_country.csv` and `FoodPFAS_MC_intake_continent.csv`;
table S3, `FoodPFAS_trade_intake_country.csv` (columns `EDI_tradeS1_*`, scenario R); tables S4-S5, Fig. 3 source data;
table S6, `FoodPFAS_intake_data_coverage.csv`; table S7, food items in `FoodPFAS_intake_country_item.csv`; tables S8-S9,
`FoodPFAS_global_concentration_dataset.xlsx`; table S10, Fig. 4 source data; tables S11-S12, Fig. 5 and fig. S10 source data.

## Concentration database

`02_Analysis_Code/data_compilation` documents how `FoodPFAS_master_long.csv` was built: extraction of concentrations from
published studies (`step2`-`step3`; the articles themselves are not distributed), harmonization of official monitoring
data (`step4`, `curate_*`), and merging (`step5`). These scripts are provided for transparency; running the analysis
starts from the provided database.

## License

The code is released under the MIT License (see `LICENSE`). The data belong to their original providers and are subject
to their terms of use.

## Citation

If you use this code, please cite the article above (citation details will be added on publication).
