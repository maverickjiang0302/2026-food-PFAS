# -*- coding: utf-8 -*-
"""
Canada CFIA targeted survey: PFOA and PFOS in selected foods (2013-04-01 to 2016-03-31) → unified-format CSV
Source: 01_Data/01_Raw/Canada_CFIA/Canada_CFIA_PFOA_PFOS_selected_foods_2013-2016.pdf
  - Table 1 (p. 4): sample numbers of 7 product types (domestic / imported / unknown origin)
  - p. 5: LOD = 0.25 ppb (= 0.25 ng/g); PFOA and PFOS < LOD in all 1,418 samples
  - samples are retail products "as sold", not cooked
Only PFOA and PFOS were measured (no PFNA, PFHxS), so EFSA-4 for Canada covers these two only.
Calculation: all non-detects → LB = 0, UB = LOD = 0.25 ng/g.
Output: 01_Data/01_Raw/Canada_CFIA/CAN_CFIA2013_PFAS_curated.csv (read automatically by step4, dataset_id = D13)
"""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "01_Data" / "01_Raw" / "Canada_CFIA" / "CAN_CFIA2013_PFAS_curated.csv"
LOD = 0.25  # ng/g

# product type, description in the source, food_category, fbs_group, domestic, imported, unknown, total (Table 1)
GROUPS = [
    ("Cereals", "Breakfast cereals, infant cereals", "cereal_grain", "Cereals - Excluding Beer", 41, 193, 65, 299),
    ("Fish/seafood products", "Canned and jarred fish/seafood (tuna, sardines, salmon, herring, pilchards, kipper, oysters, clams, crab)",
     "fish", "Fish, Seafood (mixed)", 7, 43, 0, 50),
    ("Flour", "White, wheat, semolina, all-purpose, whole wheat, cake/pastry flour", "cereal_grain", "Wheat and products", 126, 26, 47, 199),
    ("Popcorn", "Microwaveable and non-microwaveable popcorn (plain, buttered, organic, flavoured, kettle corn, gourmet)",
     "cereal_grain", "Maize and products", 11, 77, 12, 100),
    ("Potatoes", "Fresh potatoes, potato chips, potato products (canned, dehydrated, fries and hash browns, pancake mix, gnocchi)",
     "root_tuber", "Starchy Roots", 181, 236, 104, 521),
    ("Root vegetables", "Fresh/frozen/canned celeriac, parsnip, radish, rutabaga, or turnip", "vegetable", "Vegetables", 86, 44, 71, 201),
    ("Vegetable products", "Fresh/frozen/pickled mixed vegetables", "vegetable", "Vegetables", 19, 27, 2, 48),
]
assert sum(g[7] for g in GROUPS) == 1418, "total sample number should be 1,418 (Table 1)"

rows = []
for name, desc, cat, fbs, dom, imp, unk, n in GROUPS:
    for comp in ("PFOA", "PFOS"):
        rows.append({"dataset_id": "D13", "source": "CFIA targeted survey: PFOA and PFOS in selected foods (2013-2016)",
                     "source_detail": f"Table 1 sample numbers (domestic {dom}, imported {imp}, unknown {unk}); p. 5 LOD 0.25 ppb, all non-detects",
                     "iso3": "CAN", "country_std": "Canada", "year_start": 2013, "year_end": 2016,
                     "food_name_original": f"{name}: {desc}", "food_category": cat, "n_samples": n, "n_detected": 0,
                     "detection_freq_pct": 0.0, "compound": comp, "statistic": "mean",
                     "value_LB_ng_g": 0.0, "value_MB_ng_g": LOD / 2, "value_UB_ng_g": LOD, "lod_ng_g": LOD,
                     "sample_source": "retail_market", "sampling_strategy": "targeted survey (retail)",
                     "fbs_group": fbs, "tissue": "edible_portion", "processing": "as purchased"})
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"  Canada CFIA 2013-2016: {len(GROUPS)} product types × 2 PFAS = {len(rows)} rows (1,418 samples, all non-detects) → {OUT}")
