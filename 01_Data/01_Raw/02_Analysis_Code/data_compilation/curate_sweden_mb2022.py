# -*- coding: utf-8 -*-
"""
Swedish Market Basket Survey 2022 (Livsmedelsverket L 2024 nr 08) PFAS results → unified-format CSV
Data sources (report pages): Table 1 (food groups and per capita consumption, p. ~20), Table 28 (LOQ, p. 148), Table 29 (concentrations of detected groups, p. 149), text 8.9.1
N = 3 composite samples per food group; Table 29 gives the min/median/max of the 3 samples, i.e. the 3 single values, so LB/UB can be computed directly.
Output: 01_Data/01_Raw/Sweden_SFA/SWE_MB2022_PFAS_curated.csv  (read automatically by step4, dataset_id = D12)
"""
from pathlib import Path
import csv
HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "01_Data" / "01_Raw" / "Sweden_SFA" / "SWE_MB2022_PFAS_curated.csv"

GROUPS = [  # name, food_category, liquid or not (LOQ from the Liquids column)
    ("Cereal products (flour, grain, breakfast cereals, pasta, bread)", "cereal_grain", False),
    ("Pastries (biscuits, buns, cakes, pizza, hand pies)", "cereal_grain", False),
    ("Meat (beef, pork, lamb, poultry, game, processed meats)", "other_meat", False),
    ("Lean fish (cod, Alaska pollock, canned tuna, shrimps, fish sticks)", "fish", False),
    ("Fatty fish (salmon, smoked salmon, herring, mackerel, caviar)", "fish", False),
    ("Meat substitutes (tofu, soy mince, vegetarian products)", "legume", False),
    ("Lean dairy products (milk, sour milk, yoghurt)", "milk", False),
    ("Fatty dairy products (cheese, cream, sour cream)", "dairy_product", False),
    ("Plant-based drinks (oat, soy, almond drinks)", "other_beverage", True),
    ("Eggs (fresh eggs)", "egg", False),
    ("Fats and oils (butter, margarine, oil, mayonnaise)", "oil_fat", False),
    ("Vegetables (fresh, frozen, canned, ketchup)", "vegetable", False),
    ("Fruits (fresh, frozen, canned, dried, nuts, juice, jam)", "fruit", False),
    ("Potatoes (potatoes, French fries, crisps)", "root_tuber", False),
    ("Sugar and sweets (sugar, chocolate, candy, ice-cream)", "sugar_confectionery", False),
    ("Beverages (soft drinks, mineral water, beer <=3.5%)", "other_beverage", True),
    ("Coffee and tea (brewed, as consumed)", "tea_coffee", True),
]
# Table 28 LOQ (ng/kg wet weight; liquids ng/L)
LOQ = {"PFHxA": (0.2, 20), "PFHpA": (0.2, 20), "PFOA": (0.2, 20), "PFNA": (0.2, 20), "PFDA": (0.2, 20),
       "PFUnDA": (0.2, 20), "PFDoDA": (0.2, 20), "PFTrDA": (0.4, 20), "PFTeDA": (0.4, 20), "PFBS": (0.2, 20),
       "PFHxS": (0.2, 20), "PFOS": (0.2, 20), "PFDS": (0.2, 20), "FOSA": (0.4, 50)}
# Table 29: min/median/max of the three samples (ng/kg); None = <LOQ
DET = {
 "Lean fish": {"PFOA": (None, 26, 26), "PFNA": (53, 63, 78), "PFDA": (36, 54, 61), "PFUnDA": (219, 224, 232),
               "PFDoDA": (47, 50, 56), "PFTrDA": (62, 107, 164), "PFTeDA": (24, 34, 49), "PFOS": (182, 205, 268),
               "FOSA": (None, 28, 40)},
 "Fatty fish": {"PFOS": (63, 80, 103)},
 "Eggs": {"PFOS": (48, 48, 56)},
}
rows = []
for name, cat, liquid in GROUPS:
    key = name.split(" (")[0]
    for comp, (lq_l, lq_s) in LOQ.items():
        loq = (lq_l if liquid else lq_s) / 1000.0          # → ng/g (liquids ng/L ≈ ng/kg → /1000)
        vals = DET.get(key, {}).get(comp)
        note = ""
        if vals:
            v = [x / 1000.0 for x in [loq * 1000 if x is None else x for x in vals]]
            lb = sum(0 if x is None else x / 1000.0 for x in vals) / 3
            ub = sum(v) / 3
            ndet = sum(x is not None for x in vals)
        elif key == "Coffee and tea" and comp == "PFOA":
            lb, ub, ndet = 0.45e-3, 1.1e-3, 3                  # text 8.9.1: 0.45–1.1 ng/L (from the water used for brewing)
            note = "the text gives only the range 0.45-1.1 ng/L; LB/UB are the ends of the range; possibly from the water used for brewing"
        else:
            lb, ub, ndet = 0.0, loq, 0
        rows.append({"dataset_id": "D12", "source": "Swedish Food Agency, Market Basket 2022 (L 2024 nr 08)",
                     "source_detail": "Table 29 (3 sample values of detected groups); non-detect groups use Table 28 LOQ" + ("; " + note if note else ""),
                     "iso3": "SWE", "country_std": "Sweden", "year_start": 2022, "year_end": 2022,
                     "food_name_original": name, "food_category": cat, "n_samples": 3, "n_detected": ndet,
                     "detection_freq_pct": round(ndet / 3 * 100, 1), "compound": comp, "statistic": "mean",
                     "value_LB_ng_g": round(lb, 6), "value_MB_ng_g": round((lb + ub) / 2, 6), "value_UB_ng_g": round(ub, 6),
                     "lod_ng_g": loq, "sample_source": "retail_market", "sampling_strategy": "market basket (composites)",
                     "fbs_group": {"Lean fish": "Fish, Seafood (mixed)", "Fatty fish": "Fish, Seafood (mixed)",
                                   "Meat": "Meat (mixed)", "Pastries": "Cereals - Excluding Beer",
                                   "Cereal products": "Cereals - Excluding Beer"}.get(key, ""),
                     "tissue": "edible_portion", "processing": "as consumed" if key == "Coffee and tea" else "as purchased"})
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"  Swedish Market Basket 2022: {len(GROUPS)} food groups × {len(LOQ)} PFAS = {len(rows)} rows → {OUT}")
