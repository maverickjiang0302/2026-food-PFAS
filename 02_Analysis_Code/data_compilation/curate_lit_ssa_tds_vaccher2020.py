# -*- coding: utf-8 -*-
"""
Literature compiled by hand: Vaccher et al. 2020, Levels of persistent organic pollutants (POPs) in foods from the first regional
Sub-Saharan Africa Total Diet Study. Environment International 135:105413. DOI 10.1016/j.envint.2019.105413
Source: 01_Data/03_Literature/literature/1-s2.0-S0160412019323645-main.pdf
  - Sub-Saharan Africa Total Diet Study (SSA-TDS), 8 study centres in Benin, Cameroon, Mali and Nigeria; foods analysed as consumed after local preparation,
    each composite sample pooling 12 subsamples in equal amounts (section 2.1)
  - Table 5: 9 fish composites (marine, freshwater, smoked fish) × 14 PFAS; Table 6: 7 beef composites × 14 PFAS, in µg/kg wet weight = ng/g
  - the other 28 composites (eggs, milk, oils, etc.) are given only as overall summaries in Table 4, not by country and food, and are not extracted
Processing:
  "< x" is a non-detect: LB = 0, UB = x (x is the LOQ of the sample); detected values LB = UB = reported value. One row per composite sample, n_samples = 1 (representing 12 subsamples).
  The earlier AI extraction gave only 10 rows for Mali; this script covers the whole paper (step5 drops the AI-extracted results of papers compiled by hand).
Sampling year: not stated in the source, left empty (the rule excluding samples before 2007 does not apply to this paper).
Quality notes: recoveries 30–80% (section 3.4); smoked fish are dried, so wet-weight concentrations are higher than for fresh fish, while FBS fish are in live weight, so intake may be overestimated.
"""
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "01_Data" / "03_Literature" / "manual_curated" / "LIT_S0160412019323645_curated.csv"
PAPER = "S0160412019323645"
DOI = "10.1016/j.envint.2019.105413"

COMPS = ["PFBS", "PFHxS", "PFHpS", "PFOS", "PFDS", "PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA", "PFUnDA", "PFDoDA"]
ISO = {"Cameroon": "CMR", "Mali": "MLI", "Benin": "BEN", "Nigeria": "NGA"}

# Table 5 (fish) and Table 6 (beef), in source order: PFBS PFHxS PFHpS PFOS PFDS PFBA PFPA PFHxA PFHpA PFOA PFNA PFDA PFUnA PFDoA
T = """Cameroon|Douala|Sea fish|<0.01 <0.01 <0.01 0.13 <0.01 <0.65 0.31 <0.07 <0.07 <0.01 <0.01 <0.01 0.02 <0.01
Cameroon|Douala|Smoked fish|<0.01 <0.01 <0.03 <0.02 <0.01 <0.61 <0.01 <0.07 <0.06 <0.01 0.03 <0.01 0.02 <0.01
Cameroon|Garoua|Fresh water fish|<0.01 <0.01 <0.03 0.07 <0.02 <0.52 <0.01 <0.06 <0.05 <0.01 0.02 0.04 0.05 0.02
Cameroon|Garoua|Smoked fish|<0.01 <0.01 <0.01 0.12 <0.02 <0.82 <0.02 <0.09 <0.08 <0.01 0.03 0.06 0.09 0.03
Mali|Bamako|Smoked fish|<0.01 <0.01 <0.02 0.92 <0.07 <0.53 <0.60 <0.40 <0.06 <0.08 0.09 0.89 0.54 0.34
Mali|Sikasso|Smoked fish|<0.01 <0.07 <0.01 10.44 <0.04 <0.22 <0.09 <0.34 <0.04 <0.04 0.08 0.83 0.47 0.23
Benin|Borgou|Smoked fish|<0.01 <0.01 <0.01 0.39 <0.11 <0.51 <0.85 <0.14 <0.04 <0.05 <0.04 0.09 0.11 0.07
Benin|Cotonou|Smoked fish|<0.01 <0.01 <0.01 0.04 <0.04 <0.12 2.6 <0.08 <0.01 <0.02 <0.01 <0.01 <0.03 <0.01
Nigeria|Lagos|Sea fish|<0.01 <0.01 <0.01 0.12 <0.01 <0.75 <0.20 <0.04 <0.01 <0.01 0.03 0.02 0.04 0.01
Cameroon|Douala|Beef|<0.01 <0.01 <0.05 <0.01 <0.02 <0.69 <0.01 <0.08 <0.07 <0.01 <0.01 <0.01 <0.01 <0.01
Cameroon|Garoua|Beef|<0.01 <0.01 <0.04 <0.02 <0.02 <0.57 <0.01 <0.06 <0.06 <0.01 <0.01 <0.01 <0.01 <0.01
Mali|Bamako|Beef|<0.01 <0.01 <0.02 <0.05 <0.05 <0.06 <0.06 <0.03 <0.02 <0.01 <0.01 <0.01 <0.01 <0.01
Benin|Borgou|Beef|<0.01 <0.01 <0.01 <0.01 <0.03 <0.01 <0.03 <0.01 <0.01 <0.01 <0.01 <0.01 <0.01 <0.01
Benin|Cotonou|Beef|<0.01 <0.01 <0.01 <0.01 <0.03 <0.06 <0.05 <0.06 <0.01 <0.01 <0.01 <0.01 <0.01 <0.01
Nigeria|Kano|Beef|<0.01 <0.01 <0.01 0.1 <0.04 <1.00 <0.07 <0.02 <0.01 <0.02 <0.02 <0.02 <0.01 <0.02
Nigeria|Lagos|Beef|<0.01 <0.02 <0.01 0.11 <0.03 <0.91 <0.20 <0.07 <0.01 <0.02 0.03 <0.02 <0.01 <0.01"""

# food → food_category, fbs_group, processing
FOOD = {"Sea fish": ("fish", "Marine Fish, Other", "cooked"),
        "Fresh water fish": ("fish", "Freshwater Fish", "cooked"),
        "Smoked fish": ("fish", "Fish, Seafood (mixed)", "smoked"),   # species not given in the source, assigned to mixed fish
        "Beef": ("meat", "Bovine Meat", "cooked")}

rows = []
for line in T.splitlines():
    country, town, food, vals = line.split("|")
    cat, fbs, proc = FOOD[food]
    for comp, v in zip(COMPS, vals.split()):
        nd = v.startswith("<")
        x = float(v.lstrip("<"))
        lb, ub = (0.0, x) if nd else (x, x)
        rows.append({"paper_id": PAPER, "doi": DOI, "pub_year": 2020,
                     "source_detail": f"Table {'6' if food == 'Beef' else '5'}, composite sample from {town} (12 subsamples), analysed after local preparation; "
                                      f"recoveries 30–80%" + ("; smoked fish are dried, wet-weight concentrations are higher" if food == "Smoked fish" else ""),
                     "iso3": ISO[country], "country_std": country, "location": town, "origin_iso3": ISO[country],
                     "year_start": "", "year_end": "",   # sampling year not stated in the source (published 2020)
                      "food_name_original": f"{food} ({town})",
                     "food_category": cat, "fbs_group": fbs, "tissue": "edible_portion", "wild_farmed": "unknown",
                     "sample_source": "total_diet_study", "sampling_strategy": "total diet study (composite)",
                     "processing": proc, "compound": comp, "statistic": "single composite", "n_samples": 1,
                     "n_detected": 0 if nd else 1, "detection_freq_pct": 0.0 if nd else 100.0,
                     "value_LB_ng_g": lb, "value_MB_ng_g": (lb + ub) / 2, "value_UB_ng_g": ub,
                     "lod_ng_g": x if nd else "", "include_main": True, "exclude_reason": ""})
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"  SSA-TDS Vaccher 2020: {len(T.splitlines())} composite samples × {len(COMPS)} PFAS = {len(rows)} rows → {OUT}")
