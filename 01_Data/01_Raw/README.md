# Raw data

Large public datasets are not stored in this repository. Download each one into `01_Data/01_Raw/` with the folder and file
names below; the scripts read these exact names.

| Dataset | Source | Folder and files expected | Used by |
|---|---|---|---|
| FAOSTAT Food Balances (2010-), bulk download, normalized; release of July 2024 (2010-2022). Use the archived snapshot of 2024-10-16 (https://doi.org/10.5281/zenodo.13941470), because the later FAOSTAT release (October 2025) temporarily lacks Japan and 10 other countries | FAO, https://www.fao.org/faostat/en/#data/FBS | `FoodBalanceSheets_E_All_Data_(Normalized).zip` | steps 6, 8 |
| FAO FishStat global aquatic trade by partner country (release 2026.1.0) | FAO, https://www.fao.org/fishery/en/statistics/software/fishstatj | `FI_Trade_Partners_2026.1.0/TRADE_PARTNERS_QUANTITY.csv`, `CL_FI_COMMODITY_ISSCFC.csv`, `CL_FI_COUNTRY_GROUPS.csv` | step 8 |
| Natural Earth admin-0 countries (1:110m, simplified) and country attributes (1:50m) | https://www.naturalearthdata.com (public domain) | included: `NaturalEarth/ne_110m_admin0_countries_simplified.geojson`, `NaturalEarth/ne_50m_country_attributes.csv` | step 6 (UN subregions), all maps |
| World Bank WDI, GNI per capita (Atlas method) with country metadata (income groups, FY2027 classification; updated 2026-11-11) | World Bank, https://data.worldbank.org/indicator/NY.GNP.PCAP.CD | `API_NY.GNP.PCAP.CD_DS2_en_csv_v2_62327.zip` | step 6 (income groups) |

The FAOSTAT detailed trade matrix (2020-2022 quantities) is provided in `01_Data/02_Processed` as
`FAOSTAT_trade_matrix_2020_2022_qty.csv.gz`; it can be rebuilt from https://www.fao.org/faostat/en/#data/TM.
