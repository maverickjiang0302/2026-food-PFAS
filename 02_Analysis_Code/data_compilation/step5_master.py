"""
Step 5 - literature data + official data → one master table (same columns)
=================================================================
Inputs:
  01_Data/02_Processed/FoodPFAS_literature_extracted_long.csv   (step3)
  01_Data/02_Processed/FoodPFAS_official_groups.csv              (step4)
  01_Data/02_Processed/FoodPFAS_processed_official_summary.csv   (legacy summary, only D06–D11 used; source files not in 01_Raw, flagged as unverified)
Outputs:
  01_Data/02_Processed/FoodPFAS_master.xlsx
  01_Data/02_Processed/FoodPFAS_master_long.csv

One row = one data source (paper/official dataset) × country × year × food × PFAS, one statistic (means for official data).
Value columns are in ng/g wet weight: value_LB / value_MB / value_UB (non-detects LB = 0, UB = limit of detection).
Rows with include_main = True can be used directly for exposure calculations.

Run: python 02_Analysis_Code/lit_extraction/step5_master.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE))
from step3_clean import norm_compound, norm_country, CMP, EFSA4  # noqa: E402
from step4_official import classify_food, fbs_of, processing_of  # noqa: E402

PROJECT_ROOT = HERE.parents[1]
P = PROJECT_ROOT / "01_Data" / "02_Processed"
LIT = P / "FoodPFAS_literature_extracted_long.csv"
OFF = P / "FoodPFAS_official_groups.csv"
OLD = P / "FoodPFAS_processed_official_summary.csv"
MANUAL_LIT = PROJECT_ROOT / "01_Data" / "03_Literature" / "manual_curated"   # papers compiled by hand from the source (produced by curate_lit_*.py)
CHECKS = P / "FoodPFAS_official_checks.csv"
OUT_XLSX = P / "FoodPFAS_master.xlsx"
OUT_CSV = P / "FoodPFAS_master_long.csv"

MASTER_COLS = [
    "record_id", "data_type", "dataset_id", "source", "source_detail", "doi",
    "iso3", "country_std", "region", "location", "origin_iso3",
    "year_start", "year_end", "year_mid",
    "food_category", "fbs_group", "food_name_original", "product_detail", "species_common", "species_latin",
    "tissue", "wild_farmed", "sample_source", "sampling_strategy", "processing",
    "compound", "compound_class", "n_carbon", "is_efsa4",
    "statistic", "n_samples", "n_detected", "detection_freq_pct",
    "value_LB_ng_g", "value_MB_ng_g", "value_UB_ng_g", "lod_ng_g",
    "data_origin", "include_main", "exclude_reason", "check"]

DATASET_NOTES = {
    "D01": "Rebuilt from the EFSA 2024 sample-level raw data (2000–2016, 16 countries); duplicates flagged for deletion in the 2024 release removed; "
           "EFSA 2020 exclusion rules applied (sampling before 2007, suspect sampling and LOQ > 1 µg/kg not in the main analysis); "
           "method verified against EFSA 2020 Annex A Table A.4: mean LB agrees (±1%) for 73 of 91 fish/seafood categories without imputation, the remaining differences reflect revisions of raw values in the 2024 release",
    "D02": "FDA TDS sets 1–14 read from the FDA xlsx files (FY2018, FY2020, FY2021, FY2024; 1,346 food samples, bottled water excluded) + 2022 seafood retail survey (81 samples, PDF); "
           "non-detects LB = 0, UB = MDL; sample numbers and samples with detections of each set checked against the source notes (set 5 states 92, the table has 92 foods + 1 bottled water); values in ng/kg divided by 1000",
    "D03": "Rebuilt from FSANZ 27th ATDS Appendix 3 (112 foods, 2019–2020); only PFOS detected; PFOA/PFHxS all non-detects, LOR 0.10/0.05 µg/kg; "
           "the 25th and 26th ATDS contain no PFAS data (values in the legacy summary for these reports could not be found in the source and were discarded)",
    "D04": "Rebuilt from UK FSA sample-level raw data (2022–2023, 152 seafood samples); FoodEx2 codes translated to species names; total PFOS = linear + branched",
    "D12": "Swedish Market Basket Survey 2022 (L 2024 nr 08): 17 food groups × 14 PFAS, 3 composite samples per group; LB/UB of detected groups from the 3 sample values of Table 29, "
           "non-detect groups LB = 0, UB = LOQ (Table 28); values checked one by one against the means of Table 29; produced by curate_sweden_mb2022.py",
    "D06": "Japan MAFF survey of PFAS in domestic agricultural, livestock and fishery products, FY Reiwa 6–7 (2024–2025): 37 items × 4 PFAS, 30–90 samples per item; "
           "report means computed with <LOD→LOD and <LOQ→LOQ, i.e. UB; LB back-calculated from the number of samples below LOQ (midpoint of the range, range given in source_detail); "
           "sweetfish PFOS/PFOA/PFNA use data without 3 outlying high values; produced by curate_japan_maff.py",
    "D07": "Japan MAFF FY Reiwa 3–4 (2021–2022), 80 fishery samples (mixture of 6 fish and shellfish species), PFOS and PFOA, LB/UB given in the report; produced by curate_japan_maff.py",
    "D08": "Legacy summary: 6th China Total Diet Study (China CDC Weekly 2022); no source file in 01_Raw, values not verified",
    "D09": "Legacy summary: Singapore TDS (Foods 2025, 14, 4165; foods-14-04165 is in the literature library and its extracted results can be used directly)",
    "D10": "New Zealand MPI 2016 TDS (Technical Paper 2018/07): 12 foods × 8 composite samples, cooked as consumed; EFSA-4 all non-detects (LOR 0.1 µg/kg for butter and cheese, 0.25 for others); "
           "only one beef rump sample with PFHxA 0.42 µg/kg; rebuilt from the original report by curate_nz_mpi_2016.py, replacing the legacy summary",
    "D13": "Canada CFIA targeted survey 2013–2016: 7 retail product types (cereals, canned seafood, flour, popcorn, potatoes, root vegetables, vegetable products), 1,418 samples, PFOA and PFOS only, "
           "all < LOD 0.25 µg/kg (LB = 0, UB = 0.25); produced by curate_canada_cfia_2013.py",
    "D11": "Legacy summary: Norway IMR farmed fish monitoring 2023; the legacy summary notes that some means are estimates; no source file in 01_Raw",
}

def literature():
    if not LIT.exists():
        print(f"  [skipped] {LIT.name} not found (run step3 first)"); return pd.DataFrame()
    d = pd.read_csv(LIT, low_memory=False)
    v, nd, lim = d["value_ng_g"], d["nondetect"].astype(str).eq("True"), d["nd_limit_ng_g"]
    d["value_LB_ng_g"] = np.where(nd, 0.0, v)
    d["value_UB_ng_g"] = np.where(nd, lim, v)
    d["value_MB_ng_g"] = (d["value_LB_ng_g"] + d["value_UB_ng_g"]) / 2
    d["lod_ng_g"] = lim
    d["data_type"] = "literature"
    d["dataset_id"] = "L:" + d["paper_id"].astype(str)
    d["source"] = d["paper_id"]
    d["source_detail"] = d["source_label"].fillna("").astype(str) + " | " + d["block_file"].fillna("").astype(str)
    d["sampling_strategy"] = d["study_type"]
    d["include_main"] = d["include_main"].astype(str).eq("True")
    print(f"  literature: {len(d)} rows, {d['paper_id'].nunique()} papers, {int(d['include_main'].sum())} in the main analysis")
    return d

def manual_literature():
    """Papers compiled by hand (01_Data/03_Literature/manual_curated/*_curated.csv), merged as literature data"""
    files = sorted(MANUAL_LIT.glob("*_curated.csv")) if MANUAL_LIT.exists() else []
    if not files:
        return pd.DataFrame()
    d = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    d["data_type"] = "literature"
    d["data_origin"] = "manual_curated"
    d["dataset_id"] = "L:" + d["paper_id"].astype(str)
    d["source"] = d["paper_id"]
    d["include_main"] = d["include_main"].astype(str).eq("True")
    d["year_mid"] = (d["year_start"] + d["year_end"]) / 2
    d["contaminated"] = False
    print(f"  papers compiled by hand: {len(files)} papers, {len(d)} rows, {int(d['include_main'].sum())} in the main analysis")
    return d

def official():
    if not OFF.exists():
        print(f"  [skipped] {OFF.name} not found (run step4 first)"); return pd.DataFrame()
    d = pd.read_csv(OFF, low_memory=False)
    d["data_type"] = "official"
    d["data_origin"] = "official"
    d["include_main"] = d["include"].astype(str).eq("True")
    d["year_mid"] = (d["year_start"] + d["year_end"]) / 2
    print(f"  official (rebuilt from raw files): {len(d)} rows, {int(d['include_main'].sum())} in the main analysis")
    return d

def old_summary():
    """D08, D09 and D11 of the legacy summary (China TDS, Singapore, Norway): source files not in 01_Raw; included but not in the main analysis"""
    if not OLD.exists():
        return pd.DataFrame()
    o = pd.read_csv(OLD)
    # D06/D07 (Japan MAFF) and D10 (New Zealand MPI) have been rebuilt from the original reports by curate_*.py and verified; these items of the legacy summary are no longer used
    o = o[o["dataset_id"].isin(["D08", "D09", "D11"])].copy()
    if o.empty:
        return o
    food = o["notes"].str.extract(r"food_en: ([^;]+)")[0].fillna(o["notes"].str.extract(r"food_ja: ([^;]+)")[0]).fillna(o["food_category"])
    cc = o["country_name"].map(norm_country)
    d = pd.DataFrame({
        "data_type": "official (unverified)", "dataset_id": o["dataset_id"], "source": o["source"], "source_detail": o["notes"],
        "iso3": [c[0] for c in cc], "country_std": [c[1] for c in cc], "year_start": o["year_min"], "year_end": o["year_max"],
        "food_name_original": food, "compound": o["pfas_acronym"].map(norm_compound), "statistic": "mean",
        "n_samples": o["n_samples"], "n_detected": o["n_detected"], "detection_freq_pct": 100 - o["left_censored_pct"],
        "value_LB_ng_g": o["mean_LB_ug_kg"], "value_UB_ng_g": o["mean_UB_ug_kg"]})
    d["food_category"] = [classify_food(f) if classify_food(f) != "other" else classify_food(c)
                          for f, c in zip(d["food_name_original"], o["food_category"])]
    d["fbs_group"] = [fbs_of(c, n) for c, n in zip(d["food_category"], d["food_name_original"])]
    d["processing"] = d["food_name_original"].map(processing_of)
    d["value_MB_ng_g"] = (d["value_LB_ng_g"] + d["value_UB_ng_g"]) / 2
    d["year_mid"] = (d["year_start"] + d["year_end"]) / 2
    d["include_main"] = False
    d["exclude_reason"] = "Legacy summary (source files not in 01_Raw/, values not verified)"
    print(f"  legacy summary D08/D09/D11: {len(d)} rows (to be verified once source files are added; not in the main analysis)")
    return d

def coverage(m):
    x = m[m["include_main"] & m["is_efsa4"]]
    t = x.pivot_table(index=["iso3", "country_std"], columns="fbs_group", values="value_LB_ng_g", aggfunc="size", fill_value=0)
    t.insert(0, "Total", t.sum(axis=1))
    return t.sort_values("Total", ascending=False).reset_index()

def main():
    print("=" * 65); print("  Step 5 - literature + official → master table"); print("=" * 65)
    lit, man = literature(), manual_literature()
    if len(man) and len(lit):   # papers compiled by hand replace their AI-extracted results, to avoid duplicates
        dup = lit.dataset_id.isin(set(man.dataset_id))
        print(f"  removed AI-extracted results of papers compiled by hand: {int(dup.sum())} rows ({lit.loc[dup, 'dataset_id'].nunique()} papers)")
        lit = lit[~dup]
    m = pd.concat([x for x in [lit, man, official(), old_summary()] if len(x)], ignore_index=True)
    # contamination-related data are removed from the master table (original records remain in the literature long table for traceability)
    lit_c = m["contaminated"].astype(str).eq("True") if "contaminated" in m else pd.Series(False, index=m.index)
    off_c = m["sampling_strategy"].astype(str).str.lower().str.contains("suspect") & m["data_type"].eq("official")
    drop = lit_c | off_c
    print(f"  removed contamination-related data: literature contaminated sites/manual decisions {int(lit_c.sum())} rows, official suspect sampling {int(off_c.sum())} rows")
    m = m[~drop].reset_index(drop=True)
    info = CMP.set_index("std_name")
    m["compound_class"] = m["compound"].map(info["class"])
    m["n_carbon"] = m["compound"].map(info["n_carbon"])
    m["is_efsa4"] = m["compound"].isin(EFSA4)
    for c in MASTER_COLS:
        if c not in m:
            m[c] = np.nan
    m["include_main"] = m["include_main"].fillna(False).astype(bool)
    m = m.sort_values(["data_type", "dataset_id", "iso3", "food_category", "compound"]).reset_index(drop=True)
    m["record_id"] = [f"M{i:07d}" for i in range(1, len(m) + 1)]
    m = m[MASTER_COLS]
    m.to_csv(OUT_CSV, index=False, encoding="utf-8-sig")

    ds = m.groupby(["data_type", "dataset_id", "source"], dropna=False).agg(
        n_rows=("record_id", "size"), n_main=("include_main", "sum"), countries=("iso3", lambda s: ", ".join(sorted(set(map(str, s.dropna())))[:12])),
        year_min=("year_start", "min"), year_max=("year_end", "max")).reset_index()
    ds["Verification"] = ds["dataset_id"].map(DATASET_NOTES).fillna(
        ds["data_type"].map({"literature": "AI-extracted; each value checked against the source text (check column gives notes)"}))
    readme = pd.DataFrame({"Sheet": ["Main", "All", "Sources", "Country_x_food_coverage", "Columns"], "Content": [
        "include_main = True: directly usable for exposure calculations (ng/g wet weight; LB/MB/UB)",
        "All records, with exclusion reasons (exclude_reason)",
        "Rows, countries, years and verification of each paper/official dataset",
        "EFSA-4 records in the main analysis: country × FAO food balance sheet group (to see where data are missing)",
        "Meaning of each column"]})
    cols = pd.DataFrame({"Column": MASTER_COLS, "Description": [
        "Record ID", "literature / official / official (unverified)", "Dataset: D01 EFSA, D02 FDA, D03 FSANZ, D04 UK FSA, D06/D07 Japan MAFF, D10 New Zealand MPI, D12 Sweden, D13 Canada CFIA, D08/D09/D11 legacy summary; literature as L:file name",
        "Source name", "Table/file location", "DOI (literature)",
        "ISO3 country code (linked to FAOSTAT)", "FAO standard country name", "Province/state", "Location", "Country of origin (imported food)",
        "First sampling year", "Last sampling year", "Mid year",
        "Unified food category", "FAO food balance sheet item", "Food name in the source", "Product description (part, packaging, processing)", "Species common name", "Species Latin name",
        "Tissue (muscle/edible_portion/offal…)", "Wild/farmed", "Source (retail/catch/farm…)", "Sampling strategy or study type", "Processing",
        "Standard PFAS name", "Class (PFCA/PFSA…)", "Carbon number", "EFSA-4 or not (PFOS/PFOA/PFNA/PFHxS)",
        "Statistic (mean/median/single_value…)", "Number of samples", "Number of detections", "Detection frequency %",
        "Lower bound ng/g (non-detect = 0)", "Middle bound ng/g (non-detect = ½ limit of detection)", "Upper bound ng/g (non-detect = limit of detection)", "Limit of detection/quantification ng/g",
        "Data origin: table/text, figure_printed (numbers printed in figures), figure_estimated (read from coordinates), official",
        "Included in the main analysis", "Reason for exclusion", "Notes for manual checking"]})
    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        m[m["include_main"]].to_excel(xw, sheet_name="Main", index=False)
        m.to_excel(xw, sheet_name="All", index=False)
        ds.to_excel(xw, sheet_name="Sources", index=False)
        coverage(m).to_excel(xw, sheet_name="Country_x_food_coverage", index=False)
        cols.to_excel(xw, sheet_name="Columns", index=False)
        if CHECKS.exists():
            pd.read_csv(CHECKS).to_excel(xw, sheet_name="Official_data_checks", index=False)
    print(f"\n  master table {len(m)} rows, {int(m['include_main'].sum())} in the main analysis, "
          f"{m.loc[m['include_main'], 'iso3'].nunique()} countries")
    print(f"  → {OUT_XLSX}")

if __name__ == "__main__":
    main()
