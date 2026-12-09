# Processed data

This folder holds two provided input tables and receives every file written by the scripts.

Provided inputs (tracked in the repository):

- `FoodPFAS_master_long.csv`: compiled database of PFOS, PFOA, PFNA and PFHxS concentrations in food (official monitoring
  programmes and peer-reviewed studies published from 2013), one row per dataset × food × compound × statistic, in ng g⁻¹
  wet weight, with lower-, middle- and upper-bound values for non-detects. Step 6 applies the exclusion rules of Methods.
- `FAOSTAT_trade_matrix_2020_2022_qty.csv.gz`: FAOSTAT detailed trade matrix, import and export quantities, 2020-2022.

Files written by the scripts start with `FoodPFAS_`; each script header lists the files it reads and writes.
