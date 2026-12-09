# -*- coding: utf-8 -*-
"""
Literature compiled by hand: Haron et al. 2023, PFAS, bisphenol, and paraben in Malaysian food and estimated dietary intake.
Food Additives & Contaminants: Part B 16(2):161–175. DOI 10.1080/19393210.2023.2188611
Source: 01_Data/03_Literature/literature/PFAS_bisphenol_and_paraben_in_Malaysian_food_and_estimated_dietary_intake.pdf
  - samples: August–October 2021, retail shops and markets in Selangor, all produced in Malaysia (Sample collection section)
  - Table 1: food categories and sample numbers; Table 4: LOD / LOQ (ng/g); Table 8: detection frequency, mean, maximum and sum of each PFAS by food category
  - note to Table 8: all PFAS were non-detects in canned drinks, vegetables, meat and regular eggs
Calculation:
  the "mean" in the source is defined inconsistently (the mean of detected samples for eggs, sum ÷ n for other categories), so all values are recomputed from the "sum" in Table 8:
  LB = sum / n (non-detects 0); UB = (sum + number of non-detect samples × LOD) / n; detected samples = detection frequency × n (rounded)
Quality note: recoveries in Table 4 are low (solid samples PFOA 43%, PFHxS 31%, PFOS 46%), so concentrations may be underestimated; noted in source_detail.
Canned foods (tuna, chicken curry and pasta sauce combined) and canned drinks cannot be assigned to a single food item and are not in the main analysis.
Output: 01_Data/03_Literature/manual_curated/LIT_19393210-23-2188611_curated.csv (read automatically by step5 as literature data)
"""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "01_Data" / "03_Literature" / "manual_curated" / "LIT_19393210-23-2188611_curated.csv"
PAPER = "19393210-23-2188611"

COMPS = ["PFBA", "PFHxA", "PFOA", "PFNA", "PFDA", "PFUnDA", "PFDoDA", "PFHxS", "PFOS"]
LOD = dict(zip(COMPS, [0.04, 0.09, 0.06, 0.06, 0.17, 0.16, 0.04, 0.06, 0.11]))   # Table 4，ng/g

# category, n, food_category, fbs_group, food description (Table 1), reason for exclusion from the main analysis, {compound: (detection frequency %, sum ng/g)} (Table 8)
GROUPS = [
    ("Canned food", 16, "mixed_dish", "", "Tuna, chicken curry, pasta sauces (canned)", "Mixed canned foods (tuna, chicken curry, pasta sauce), cannot be assigned to a single food item",
     {"PFBA": (43.8, 18.5), "PFHxA": (6.25, 27.2), "PFNA": (50.0, 5.31), "PFDA": (6.25, 0.17), "PFUnDA": (25.0, 8.98),
      "PFDoDA": (12.5, 0.93), "PFHxS": (12.5, 5.60), "PFOS": (50.0, 16.3)}),
    ("Canned drinks", 16, "beverage", "", "Soft drinks, fruit juice (canned)", "Beverage", {}),
    ("Dairy products", 14, "dairy_product", "Milk - Excluding Butter", "Milk, infant formula, cheese, yoghurt", "",
     {"PFBA": (21.4, 2.98), "PFOA": (28.6, 3.01), "PFNA": (14.3, 2.64)}),
    ("Fresh fruits", 16, "fruit", "Fruits - Excluding Wine", "Apple, pear, pineapple, guava, grape, banana", "",
     {"PFHxA": (12.5, 12.0), "PFHxS": (6.25, 0.18)}),   # PFHxS: the table gives a detection frequency of 0 but a maximum and sum of 0.18, so treated as one detected sample
    ("Fresh vegetables", 22, "vegetable", "Vegetables", "Potato, tomato, carrot, mushroom, onion, cabbage", "", {}),
    ("Chicken eggs, commercial", 29, "egg", "Eggs", "Chicken eggs (commercial)", "", {}),
    ("Chicken eggs, free-range", 10, "egg", "Eggs", "Chicken eggs (free-range)", "",
     {"PFNA": (70.0, 1.82), "PFUnDA": (20.0, 1.42), "PFDoDA": (30.0, 0.67), "PFOS": (60.0, 3.28)}),
    ("Marine fish", 12, "fish", "Fish, Seafood (mixed)", "Stingray, pomfret, sea bass, sardine, mackerel", "",
     {"PFUnDA": (25.0, 1.83), "PFOS": (41.7, 20.6)}),
    ("Seafood", 4, "shellfish_mixed", "Fish, Seafood (mixed)", "Prawn, squid, crab, mussels", "", {"PFOS": (25.0, 2.93)}),
    ("Meat", 7, "meat_mixed", "Meat (mixed)", "Chicken, beef", "", {}),
]

rows = []
for name, n, cat, fbs, items, excl, det in GROUPS:
    for comp in COMPS:
        dfp, total = det.get(comp, (0.0, 0.0))
        n_det = int(round(dfp / 100 * n))
        lb = total / n
        ub = (total + (n - n_det) * LOD[comp]) / n
        note = (f"Table 8 sum {total} ng/g, detection frequency {dfp}%; LB = sum/n, UB with non-detects at LOD {LOD[comp]}; "
                f"Table 4 recoveries of solid samples are low (PFOA 43%, PFHxS 31%, PFOS 46%), concentrations may be underestimated")
        if name == "Fresh fruits" and comp == "PFHxS":
            note += "; the table gives a detection frequency of 0, but the maximum and sum are 0.18, so treated as one detected sample"
        rows.append({"paper_id": PAPER, "doi": "10.1080/19393210.2023.2188611", "pub_year": 2023,
                     "source_detail": note, "iso3": "MYS", "country_std": "Malaysia", "location": "Selangor",
                     "origin_iso3": "MYS", "year_start": 2021, "year_end": 2021,
                     "food_name_original": f"{name}: {items}", "food_category": cat, "fbs_group": fbs,
                     "tissue": "edible_portion", "wild_farmed": "unknown", "sample_source": "retail_market",
                     "sampling_strategy": "market survey", "processing": "canned" if name.startswith("Canned") else "raw",
                     "compound": comp, "statistic": "mean", "n_samples": n, "n_detected": n_det,
                     "detection_freq_pct": round(n_det / n * 100, 1),
                     "value_LB_ng_g": round(lb, 6), "value_MB_ng_g": round((lb + ub) / 2, 6), "value_UB_ng_g": round(ub, 6),
                     "lod_ng_g": LOD[comp], "include_main": excl == "", "exclude_reason": excl})
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"  Malaysia Haron 2023: {len(GROUPS)} food categories × {len(COMPS)} PFAS = {len(rows)} rows, "
      f"{sum(r['include_main'] for r in rows)} rows in the main analysis → {OUT}")
