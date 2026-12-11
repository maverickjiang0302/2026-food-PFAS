# Workflow for extracting food PFAS data from the literature

Three scripts, run in order from the `P3_Food_PFAS` root folder.

| Step | Script | What it does | Cost |
|---|---|---|---|
| 1 | `step1_prepare.py` | Pairs main texts with supplements (including zip files); extracts the main text and the tables in supplements (docx/doc/xlsx/xls/pdf) | None |
| 2 | `step2_ai_extract.py` | Extracts food PFAS concentrations with AI and checks that each value really appears in the source text | API calls |
| 3 | `step3_clean.py` | Standardizes compound names, converts units to ng/g wet weight, groups aquatic products by FAO food balance sheet items and flags data for manual checking | None |

## First run

```
pip install pdfplumber python-docx openpyxl pandas openai
```

1. Copy `.env.example` to `P3_Food_PFAS/.env` and enter `OPENAI_API_KEY=...` (never write the key in a script)
2. `python 02_Analysis_Code/lit_extraction/step1_prepare.py`
   - takes about half an hour (500+ PDFs)
   - then open `01_Data/03_Literature/extraction/pairing_report.csv` and look at supplements with `status = orphan`.
     Pair them by hand in `pairing_overrides.csv` in the same folder (two columns: `si_file`, `main_file`, file names), then rerun step1
   - `.doc` / `.xls` supplements are converted with LibreOffice or Word/Excel (`pip install pywin32`); files that cannot be converted are reported on screen
3. Start with a small test run:
   ```
   python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --dry-run --limit 5     # free: builds prompts and estimates cost
   python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --limit 5 --priority    # actually runs 5 papers
   python 02_Analysis_Code/lit_extraction/step3_clean.py
   ```
   Open `01_Data/02_Processed/FoodPFAS_literature_extracted.xlsx` and check these 5 papers against the sources. If all is well, run everything:
   ```
   python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --priority
   python 02_Analysis_Code/lit_extraction/step3_clean.py
   ```

## Design

- **No fabrication**: the prompts contain no example numbers; every data group must state the data block it comes from (`block`) and quote the source line (`evidence`).
  step2 checks that each value appears in the source text of that block; values not found get `verified = False` and do not enter the main analysis.
- **No truncation**: the main text is sent in full (in two parts if very long); each supplementary table is a separate block. QC tables (recoveries, blanks, LOD/LOQ, instrument settings) are skipped automatically, and the skipped tables are listed in each paper's `ai_log.txt`.
- **Large tables** (sample-level supplements with hundreds or thousands of rows): the model sees only the header and first 30 rows and describes each column; Python then reads and expands the full table, so values come directly from the cells.
- **Cache**: results of each call are stored in each paper's `ai_cache/`, so reruns cost nothing; use `--force` to re-extract.
- **Only screening classes A / A2 / B are processed**: papers screened as C (excluded) or R (reviews) are skipped by default; add `--all` to step1 if needed.

## Fields of each record (fish details)

Original food name, food category, species common and Latin names, tissue (muscle/whole fish/liver…), wild/farmed, marine/freshwater/diadromous, sample source (market/total diet/catch/contaminated site/experiment),
processing (raw/cooked/canned…), wet/dry weight, country, location, sampling year, sample size, compound, statistic (mean/median/min/max…), value, value as written in the source (e.g. `<0.05`), unit, detection frequency.

## Inclusion rules for the main analysis (step3, `include_main`)

All of: value verified; not apparently a value cited from another study; edible part (organs such as liver and kidney excluded for aquatic products); not a contaminated site or experimental study;
wet weight or as consumed; recognized unit; statistic is a mean, median, geometric mean or single-sample value. Reasons for exclusion are written in `exclude_reason`, and the data remain in the "Conc_all" sheet.

## Grouping of aquatic products

By FAO ISSCAAP into the 8 food balance sheet groups: Freshwater Fish (including diadromous), Demersal Fish, Pelagic Fish, Marine Fish, Other,
Crustaceans, Molluscs, Other, Cephalopods, Aquatic Animals, Others (plus Aquatic Plants).
Species not grouped by the automatic rules are written to `species_unmatched.csv`; fill in `fbs_group`, copy them to `species_fbs_map.csv` and rerun step3.

## Known limitations

- Only text and tables are read, not figures. Data available only in figures must be added by hand.
- After text extraction from PDF, complex table headers may be misaligned; a verified value only means that "this number appears in the source", not that the species/compound assignment is certainly correct.
  Spot checks of a few papers of each type are recommended.
- Where linear and branched PFOS are reported separately, step3 records `PFOS_linear` / `PFOS_branched`, which must be added for exposure calculations.

## Official data and master table (step4, step5)

```
python 02_Analysis_Code\lit_extraction\step4_official.py   # official raw files → unified format (about 20 s)
python 02_Analysis_Code\lit_extraction\step5_master.py     # literature + official → master table
```

- step4 only reads `01_Data/01_Raw/` and does not modify raw files. It writes `FoodPFAS_official_samples_long.csv` (sample level) and `FoodPFAS_official_groups.csv` (sample-group level).
- step5 writes `01_Data/02_Processed/FoodPFAS_master.xlsx`: literature and official data with the same columns; rows with `include_main = True` are used directly for exposure calculations.
- To add new official data: put the raw files in `01_Raw/<source>/` and add a reader function in step4 that returns the same columns.
- D08, D09 and D11 (China TDS, Singapore, Norway) exist only as a legacy summary without source files and are not in the main analysis; add a reader once the source files are downloaded to `01_Raw/`.

## Figure reading (step2b) and re-verification (--reverify)

```
python 02_Analysis_Code\lit_extraction\step2_ai_extract.py --reverify      # free: re-checks values of existing extraction results
python 02_Analysis_Code\lit_extraction\step2b_figures.py --dry-run         # finds figures with concentrations and estimates cost
python 02_Analysis_Code\lit_extraction\step2b_figures.py                   # reads figures with GPT-4o (can be interrupted and resumed)
```

- Figure readings are stored in each paper's `figures_records.json` and do not affect the table extraction results.
- Each reading has a `data_origin`: `figure_printed` (numbers printed in the figure) or `figure_estimated` (read from coordinates). AI-read figure values do not enter the main analysis; values read by hand (`figure_manual_values.csv`) do.
- Figure readings that duplicate table/text values of the same paper are removed automatically in step3.
