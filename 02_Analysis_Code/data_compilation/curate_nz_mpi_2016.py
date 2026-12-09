# -*- coding: utf-8 -*-
"""
New Zealand MPI: PFAS in selected New Zealand foods (2016 NZTDS, Technical Paper 2018/07) → unified-format CSV
Source: 01_Data/01_Raw/NZ_MPI/NewZealand_MPI_PFAS_selected_foods_2016NZTDS.pdf
  - Table 2 (p. 3): 12 foods, 8 composite samples each (4 cities × 2 periods), cooked as consumed
  - Table 3 (p. 4): compounds with limits of reporting above 0.25 µg/kg or not reportable (EFSA-4 not among them)
  - Table 4 (p. 4): the only detection: PFHxA 0.42 µg/kg in one beef rump sample (LOR 0.25)
  - section 5.1.2: PFOS, PFOA and PFHxS all non-detects; LOR 0.1 µg/kg for butter and cheese, 0.25 µg/kg for other foods
PFNA was not detected either (section 4 reports PFHxA as the only detection); the report gives no separate LOR for PFNA, so the same standard LOR is used (butter and cheese 0.1, others 0.25).
These data replace the unverified D10 of the legacy summary (same data source); dataset_id remains D10.
Output: 01_Data/01_Raw/NZ_MPI/NZL_MPI2016_PFAS_curated.csv (read automatically by step4)
"""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "01_Data" / "01_Raw" / "NZ_MPI" / "NZL_MPI2016_PFAS_curated.csv"
N = 8

# food, food_category, fbs_group (empty = assigned by category in step4), preparation (Table 2)
FOODS = [
    ("Beef, rump", "beef", "Bovine Meat", "dry fried"),
    ("Butter", "dairy_product", "Butter, Ghee", "as purchased"),
    ("Cheese", "dairy_product", "", "as purchased"),
    ("Egg", "egg", "Eggs", "boiled"),
    ("Fish, fresh", "fish", "Fish, Seafood (mixed)", "dry fried"),
    ("Hamburger, plain", "mixed_dish", "", "as purchased"),
    ("Lamb/mutton", "lamb_mutton", "Mutton & Goat Meat", "dry fried / roasted"),
    ("Lettuce", "vegetable", "Vegetables", "raw"),
    ("Mussels", "mollusc", "Molluscs, Other", "steamed"),
    ("Pork roast", "pork", "Pigmeat", "roasted"),
    ("Potato, with skin", "root_tuber", "Starchy Roots", "baked"),
    ("Sausages", "processed_meat", "", "dry fried"),
]
COMPOUNDS = ["PFOS", "PFOA", "PFHxS", "PFNA", "PFHxA"]
DETECTED = {("Beef, rump", "PFHxA"): [0.42]}  # Table 4，µg/kg = ng/g

rows = []
for food, cat, fbs, proc in FOODS:
    lor = 0.1 if food in ("Butter", "Cheese") else 0.25
    for comp in COMPOUNDS:
        det = DETECTED.get((food, comp), [])
        nd = N - len(det)
        lb = sum(det) / N
        ub = (sum(det) + nd * lor) / N
        rows.append({"dataset_id": "D10", "source": "NZ MPI: PFAS in selected New Zealand foods (2016 NZTDS, Technical report 2018/07)",
                     "source_detail": "Table 2/4 + section 5.1.2 LOR; mean of 8 composite samples; non-detects LB = 0, UB = LOR"
                                      + ("; LOR of PFNA taken as the standard LOR" if comp == "PFNA" else ""),
                     "iso3": "NZL", "country_std": "New Zealand", "year_start": 2016, "year_end": 2016,
                     "food_name_original": food, "food_category": cat, "n_samples": N, "n_detected": len(det),
                     "detection_freq_pct": round(len(det) / N * 100, 1), "compound": comp, "statistic": "mean",
                     "value_LB_ng_g": round(lb, 6), "value_MB_ng_g": round((lb + ub) / 2, 6), "value_UB_ng_g": round(ub, 6),
                     "lod_ng_g": lor, "sample_source": "retail_market", "sampling_strategy": "total diet study (composites)",
                     "fbs_group": fbs, "tissue": "edible_portion", "processing": proc})
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"  New Zealand MPI 2016 TDS: {len(FOODS)} foods × {len(COMPOUNDS)} PFAS = {len(rows)} rows (96 composite samples, one PFHxA detection) → {OUT}")
