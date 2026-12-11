# -*- coding: utf-8 -*-
"""
step6: dietary PFAS intake by country (without trade, first version)
Inputs
  01_Data/02_Processed/FoodPFAS_master_long.csv          concentrations (produced by step5)
  01_Data/01_Raw/FoodBalanceSheets_E_All_Data_(Normalized).zip   food balance sheets (FBS), FAOSTAT release of July 2024 covering 2010–2022
      (Zenodo archive 10.5281/zenodo.13941470, snapshot of 2024-10-16). The FAOSTAT release of October 2025 (2010–2023) temporarily lacks Japan, Benin,
      Mali and eight other countries under review, so the previous release is used throughout; to switch once they are restored, change FBS_ZIP and YEARS (the old file remains in 01_Raw/FAOSTAT/).
Outputs (01_Data/02_Processed/)
  FoodPFAS_intake_conc_country_item.csv    concentration (LB/UB) and source level by country × FBS food item × compound
  FoodPFAS_intake_country_item.csv         intake by country × food item × compound
  FoodPFAS_intake_country.csv              total EFSA-4 intake (LB/UB) and coverage by country
  FoodPFAS_intake_data_coverage.csv        number of food groups with cleaned concentration data by country (including countries without FBS; used for figures)
Methods
  1. Concentrations: only main-analysis EFSA-4 records (PFOS, PFOA, PFNA, PFHxS). Whole fish (whole_body), fish liver and summary values from the EFSA 2018/2020 opinions
     (duplicates of the D01 raw data) are removed. Following the EFSA 2020 data cleaning: samples taken before 2007 are removed; non-detects with high limits of detection
     (LOD > 0.1 ng/g for plant foods and milk, > 1 ng/g for meat, eggs and fish) keep a lower bound of 0 and an upper bound capped at this threshold; detected results are unchanged. Values are averaged weighted by sample number within a dataset and then across datasets (literature without a sample number counts as 1).
     Representativeness has three tiers, and each country × food item uses only the highest tier available:
       Tier 1 national data: official monitoring (excluding EFSA Selective sampling, i.e. sampling targeted at contamination) and total diet studies;
     (samples flagged as contaminated_site or experimental are excluded from all sources)
       Tier 2 market data: retail/market and fishery-landing samples in the literature;
       Tier 3 other: local catch, farms, background sites and unknown sources. Game offal (wild boar liver, deer liver, etc.) has no matching FBS item and is not used for intake.
     De-duplication: the AI-extracted literature sometimes repeats the same value (same paper, food, compound, statistic and value); only one is kept (preferably the one with a sample number).
     Manual exclusions: see MANUAL_EXCLUDE (studies with clearly implausible values; wildlife monitoring studies such as sharks and alligators) and MANUAL_EXCLUDE_RECORDS
     (German milk PFOA of 2013, which EFSA 2020 reports was withdrawn by the data provider).
     Reclassification: fish liver classified as livestock offal (e.g. cod liver) is removed; herbal medicine (ginseng) is not a starchy root and is removed; vendace is reassigned to freshwater fish.
     Suspected contaminated sites: records of a single PFAS (mean or single sample) > 10 ng/g are removed as suspected contamination, fish included (except livestock offal, as liver accumulates PFAS).
     Rationale: EFSA 2020 notes that only fish and game offal from contaminated areas exceed this level, whereas this study estimates the national average of the market supply.
     Milk: FBS milk is in fresh-milk equivalents (cheese etc. converted to fresh milk), so only liquid milk concentrations are used; cheese, milk powder, ice cream, etc. are not used for this item.
  2. Offal is treated separately: FBS has a separate "Offals, Edible" item (liver, kidney, heart, etc. combined), which is matched only to offal concentrations; when bovine, pig, poultry and sheep meat
     borrow from "the same food group in the country/worldwide", only muscle (not offal) concentrations are used, so that high liver concentrations are not applied to meat (pool column).
     Missing concentrations are borrowed in order (following the subregional approach of Chen 2019, the income-group approach of Chen 2025 and the global means of Zhang 2021):
       1 same food item in the country → 2 same food group in the country → 3 same food item in the same UN subregion → 4 same food item in the same World Bank income group
       → 5 same food item worldwide → 6 same food group worldwide; levels 3–6 are medians of country values, and levels 3 and 4 require data from at least 2 countries.
     Leave-one-country-out cross-validation: each country × food item with own data is treated as missing, filled from levels 3–6 and compared with the measurement (MB); results are written to
     FoodPFAS_intake_imputation_validation.csv。
  3. Consumption: mean FBS Food supply quantity (kg/person/year) for 2020–2022, for 9 food groups only (cereals, starchy roots, pulses and nuts, vegetables, fruits,
     meat, fish and seafood, eggs, milk), excluding beverages, sugar, oils and drinking water. FBS gives supply without subtracting waste, and fish is in live weight, so intake tends to be overestimated (see notes).
  4. Intake: following Qiu et al. 2025 Science, the estimated daily intake EDI (ng/kg bw/day) = Σ concentration (ng/g) × consumption (g/day) / body weight,
     with a body weight of 65 kg for adults in all countries (a uniform body weight does not change the ranking of countries and is used only for comparison with the health-based guidance value); ng/person/day (independent of body weight) is also given,
     as is ng/kg bw/week (= EDI × 7, directly comparable with the EFSA 2020 TWI of 4.4 ng/kg bw/week; the TWI corresponds to 0.63 per day).
     Country-specific body weights (NCD-RisC, as in Chen 2025) are used in a sensitivity analysis.
  5. Own-data coverage = share of total consumption of the 9 food groups computed from the country's own concentrations (levels 1 and 2). All FBS countries are included and graded by data reliability:
     A = coverage ≥ 50% and own data for at least 5 of the 9 groups (main result, main_result = True); B = some own data; C = fully borrowed.
  6. Mean dietary concentration (ng/g) = Σ concentration × consumption / Σ consumption, i.e. the mean EFSA-4 concentration in the 9 food groups eaten per person per day;
     intake per person per day (ng/person/day) = Σ concentration × consumption; neither depends on the body-weight assumption.
  7. Food items with too few measurements are excluded: an FBS food item is removed entirely, without estimation, if any EFSA-4 compound is measured in fewer than 3 countries (e.g. barley, rye, millet, sorghum, other cereals,
     nuts, other aquatic animals); their consumption is not counted in intake, and the share of consumption removed is reported (excluded_g_day_pct).
  8. Comparison with the EFSA 2020 TWI (4.4 ng/kg bw/week, sum of EFSA-4).
"""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
FBS_ZIP = ROOT / "01_Data" / "01_Raw" / "FoodBalanceSheets_E_All_Data_(Normalized).zip"   # 2010–2022 release
YEARS = [2020, 2021, 2022]
BW = 65.0   # mean adult body weight, the same for all countries (as in Qiu et al. 2025 Science)
TWI = 4.4
EFSA4 = ["PFOS", "PFOA", "PFNA", "PFHxS"]
MIN_YEAR = 2007                     # EFSA 2020 removed samples taken before 2007
LOD_MAX = {"Cereals": 0.1, "Starchy roots": 0.1, "Pulses & nuts": 0.1, "Vegetables": 0.1, "Fruits": 0.1, "Milk": 0.1,
           "Meat": 1.0, "Eggs": 1.0, "Fish & seafood": 1.0}   # maximum limit of detection allowed for non-detects (ng/g)

MARKET_SOURCES = {"retail_market", "fishery_landing"}   # tier 2
MAX_SINGLE = 10.0   # ng/g, upper limit for a single-PFAS record (suspected contaminated site)
GAME = r"game|wild boar|deer|roe|elk|moose|reindeer|hare|wild"
MANUAL_EXCLUDE = {
    "L:S1021949818300279": "Taiwan 2018 market survey: PFOA in rice, flour and all meats is 7–12 ng/g, 2–3 orders of magnitude above other countries; suspected unit or method problem",
    "L:4c02044": "Ecological monitoring study of sharks (thresher and reef sharks), apex predators not representative of fish eaten by people",
    "L:S1001074217316741": "Wildlife monitoring study of alligator tail meat, not market food",
    # studies whose authors attribute the levels to nearby fluorochemical industry (Shandong, Yellow-Bohai Sea coast)
    "L:S026974912300516X": "Yellow-Bohai Sea aquatic products; high levels attributed to fluoropolymer manufacture",
    "L:S0025326X23008998": "Shandong shellfish; sources attributed to metal plating, textile and fluoropolymer industries",
    "L:S0025326X24004107": "Shandong bivalves; hazard ratios > 1, local sources",
    "L:S0025326X25010744": "Portuguese coast non-target screening (semi-quantitative PFAS, single fish); not a quantitative survey",
}
# Record-level manual exclusions (dataset, country, FBS food item, compound, sampling year): reason given after each
MANUAL_EXCLUDE_RECORDS = [
    ("D01", "DEU", "Milk - Excluding Butter", "PFOA", 2013,
     "Milk PFOA reported by the German BVL for 2013 (mean 0.77 ng/g, an order of magnitude above other countries); EFSA 2020 states that the data provider withdrew its milk PFOA data"),
]
NON_FOOD = r"ginseng"                                 # herbal medicine, not a staple (previously classified as a starchy root)
FISH_WORDS = r"cod|fish|salmon|herring|eel|trout|tuna|pike|perch|burbot"   # identifies fish liver classified as livestock offal
RECLASS = {r"\bvendace\b|coregonus albula": "Freshwater Fish"}   # correction of misclassification: vendace is a freshwater fish

# FBS consumption item → 9 food groups (individual items, to avoid double counting with aggregate items)
ITEMS = {
    "Cereals": ["Wheat and products", "Rice and products", "Barley and products", "Maize and products", "Oats",
           "Millet and products", "Rye and products", "Sorghum and products", "Cereals, other"],
    "Starchy roots": ["Starchy Roots"],
    "Pulses & nuts": ["Pulses", "Treenuts"],
    "Vegetables": ["Vegetables"],
    "Fruits": ["Fruits - Excluding Wine"],
    "Meat": ["Bovine Meat", "Mutton & Goat Meat", "Pigmeat", "Poultry Meat", "Meat, Other", "Offals, Edible"],
    "Fish & seafood": ["Freshwater Fish", "Demersal Fish", "Pelagic Fish", "Marine Fish, Other", "Crustaceans",
             "Cephalopods", "Molluscs, Other", "Aquatic Animals, Others"],
    "Eggs": ["Eggs"],
    "Milk": ["Milk - Excluding Butter", "Butter, Ghee"],
}
ITEM2MOD = {i: m for m, v in ITEMS.items() for i in v}
MODS = list(ITEMS)
# fbs_group in the concentration data → FBS consumption item; None = usable only at the "same food group" level
GROUP2ITEM = {g: g for g in ITEM2MOD}
GROUP2ITEM.update({"Cereals - Excluding Beer": None, "Fish, Seafood (mixed)": None, "Meat (mixed)": None,
                   "Meat, Other (processed)": None, "Aquatic Plants": None, "Meat, Aquatic Mammals": None,
                   "Fish, Body Oil": None, "Fish, Liver Oil": None, "Marine Fish, Other": "Marine Fish, Other"})
GROUP2MOD = dict(ITEM2MOD)
GROUP2MOD.update({"Cereals - Excluding Beer": "Cereals", "Fish, Seafood (mixed)": "Fish & seafood", "Meat (mixed)": "Meat",
                  "Meat, Other (processed)": "Meat", "Aquatic Plants": "Vegetables", "Meat, Aquatic Mammals": "Meat"})

# FBS country name → ISO3 (only countries with concentration data)
FBS_ISO = {"Australia": "AUS", "Austria": "AUT", "Belgium": "BEL", "Bangladesh": "BGD", "Bahamas": "BHS", "Brazil": "BRA",
    "Canada": "CAN", "Switzerland": "CHE", "China, mainland": "CHN", "Cyprus": "CYP", "Czechia": "CZE", "Germany": "DEU",
    "Denmark": "DNK", "Spain": "ESP", "Estonia": "EST", "Ethiopia": "ETH", "Finland": "FIN", "Fiji": "FJI", "France": "FRA",
    "United Kingdom of Great Britain and Northern Ireland": "GBR", "Greece": "GRC", "Ireland": "IRL",
    "Iran (Islamic Republic of)": "IRN", "Italy": "ITA", "Jamaica": "JAM", "Jordan": "JOR", "Japan": "JPN", "Kenya": "KEN",
    "Republic of Korea": "KOR", "Lebanon": "LBN", "Mexico": "MEX", "Malta": "MLT", "Malaysia": "MYS", "Nigeria": "NGA",
    "Netherlands (Kingdom of the)": "NLD", "Norway": "NOR", "New Zealand": "NZL", "Poland": "POL", "Portugal": "PRT",
    "Russian Federation": "RUS", "Saudi Arabia": "SAU", "Slovenia": "SVN", "Sweden": "SWE", "Seychelles": "SYC",
    "Tunisia": "TUN", "China, Taiwan Province of": "TWN", "Uganda": "UGA", "United States of America": "USA",
    "South Africa": "ZAF", "Zambia": "ZMB", "Benin": "BEN", "Cameroon": "CMR"}


def china_tds6():
    """6th China Total Diet Study 2016-2019, 24 provinces, composite samples (China CDC Weekly 4, 168-171; Table S1, mean, ng/g ww).
    (DF >= 50%: detected mean; 0 < DF < 50%: [0, mean]; DF = 0: [0, reporting limit])"""
    G = {"Meats": "Meat (mixed)", "Eggs": "Eggs", "Aquatic food": "Fish, Seafood (mixed)", "Milk": "Milk - Excluding Butter",
         "Cereals": "Cereals - Excluding Beer", "Potatoes": "Starchy Roots", "Legumes": "Pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits - Excluding Wine"}
    #            PFOS (df, mean/limit)     PFOA              PFNA             PFHxS
    T = {"Meats": {"PFOS": (79.2, .06), "PFOA": (75.0, .04), "PFNA": (41.7, .01), "PFHxS": (4.2, .004)},
         "Eggs": {"PFOS": (95.8, .07), "PFOA": (83.3, .18), "PFNA": (29.2, .004), "PFHxS": (8.3, .002)},
         "Aquatic food": {"PFOS": (100, .48), "PFOA": (66.7, .05), "PFNA": (91.7, .06), "PFHxS": (0, .003)},
         "Milk": {"PFOS": (0, .004), "PFOA": (0, .006), "PFNA": (0, .002), "PFHxS": (0, .003)},
         "Cereals": {"PFOS": (4.2, .001), "PFOA": (12.5, .01), "PFNA": (0, .002), "PFHxS": (8.3, .01)},
         "Legumes": {"PFOS": (4.2, .01), "PFOA": (12.5, .01), "PFNA": (0, .002), "PFHxS": (12.5, .01)},
         "Potatoes": {"PFOS": (0, .004), "PFOA": (16.7, .004), "PFNA": (0, .002), "PFHxS": (4.2, .002)},
         "Vegetables": {"PFOS": (0, .004), "PFOA": (20.8, .01), "PFNA": (0, .002), "PFHxS": (4.2, .006)},
         "Fruits": {"PFOS": (4.2, .002), "PFOA": (0, .006), "PFNA": (0, .002), "PFHxS": (0, .003)}}
    rows = []
    for cat, d in T.items():
        for comp, (df, v) in d.items():
            lb = v if df >= 50 else 0.0
            rows.append(dict(record_id=f"TDS6_{cat}_{comp}", data_type="official", dataset_id="L:ccdcw2022.042", doi="10.46234/ccdcw2022.042",
                             iso3="CHN", year_mid=2017.5, fbs_group=G[cat], food_name_original=f"TDS composite: {cat}", tissue="edible",
                             sample_source="total_diet_study", sampling_strategy="total diet study", compound=comp, is_efsa4=True,
                             include_main=True, statistic="mean", n_samples=24, value_LB_ng_g=lb, value_UB_ng_g=v, value_MB_ng_g=(lb + v) / 2))
    return pd.DataFrame(rows)


def load_conc():
    m = pd.read_csv(P / "FoodPFAS_master_long.csv", low_memory=False)
    m = pd.concat([m, china_tds6()], ignore_index=True)          # 6th China Total Diet Study (Wang et al. 2022)
    x = m[(m.is_efsa4.astype(str) == "True") & (m.include_main.astype(str) == "True")].copy()
    x = x.dropna(subset=["value_LB_ng_g", "value_UB_ng_g", "iso3"])
    x = x[~x.tissue.isin(["whole_body"])]
    x = x[~((x.tissue == "liver") & x.fbs_group.map(GROUP2MOD).eq("Fish & seafood"))]
    x = x[~x.dataset_id.astype(str).str.startswith("L:EFSA_Journal")]
    name = (x.food_name_original.fillna("").astype(str) + " " + x.species_common.fillna("").astype(str) + " "
            + x.species_latin.fillna("").astype(str)).str.lower()
    game_offal = x.fbs_group.eq("Offals, Edible") & x.food_name_original.astype(str).str.lower().str.contains(GAME)
    fish_liver = x.fbs_group.eq("Offals, Edible") & name.str.contains(FISH_WORDS)
    nonfood = name.str.contains(NON_FOOD)
    for pat, grp in RECLASS.items():
        x.loc[name.str.contains(pat), "fbs_group"] = grp
    rec = pd.Series(False, index=x.index)
    for ds, iso, grp, comp, yr, _ in MANUAL_EXCLUDE_RECORDS:
        rec |= x.dataset_id.eq(ds) & x.iso3.eq(iso) & x.fbs_group.eq(grp) & x.compound.eq(comp) & x.year_mid.eq(yr)
    x = x[~game_offal & ~fish_liver & ~nonfood & ~rec & ~x.dataset_id.isin(MANUAL_EXCLUDE)]
    print(f"  removed game offal {int(game_offal.sum())}, fish liver classified as livestock offal {int(fish_liver.sum())}, non-food (herbal medicine) {int(nonfood.sum())} records; "
          f"manually excluded {len(MANUAL_EXCLUDE)} studies and {int(rec.sum())} records (see MANUAL_EXCLUDE_RECORDS)")
    key = ["dataset_id", "iso3", "food_name_original", "compound", "statistic", "value_LB_ng_g", "value_UB_ng_g"]
    lit = x.data_type.eq("literature")
    x = x.assign(_hasn=x.n_samples.notna()).sort_values("_hasn", ascending=False)
    dup = lit.reindex(x.index) & x.duplicated(key, keep="first")
    x = x[~dup].drop(columns="_hasn").sort_index()
    print(f"  removed duplicate literature values: {int(dup.sum())}")
    x["module"] = x.fbs_group.map(GROUP2MOD)
    x["item"] = x.fbs_group.map(GROUP2ITEM)
    x = x.dropna(subset=["module"])
    nm = x.food_name_original.astype(str).str.lower()
    liquid = nm.str.contains("milk") & ~nm.str.contains(r"cheese|powder|formula|ice|yog|cream|butter|dairy|chocolate|condensed|evaporated|infant")
    not_liq = x.item.eq("Milk - Excluding Butter") & ~liquid
    susp = ~x.fbs_group.eq("Offals, Edible") & (x.value_LB_ng_g > MAX_SINGLE)
    x = x[~not_liq & ~susp]
    print(f"  removed dairy products other than liquid milk: {int(not_liq.sum())}; records with a single PFAS > {MAX_SINGLE:g} ng/g (suspected contaminated site, except livestock offal): {int(susp.sum())}")
    n0 = len(x)
    old = x.year_mid.notna() & (x.year_mid < MIN_YEAR)
    nd = x.value_LB_ng_g.eq(0)
    high = nd & (x.value_UB_ng_g > x.module.map(LOD_MAX))
    x.loc[high, "value_UB_ng_g"] = x.loc[high, "module"].map(LOD_MAX)
    x = x[~old]
    print(f"  removed samples before {MIN_YEAR}: {int(old.sum())}; upper bound capped for non-detects with high limits of detection: {int((high & ~old).sum())} (of {n0})")
    # samples from contaminated sites and controlled experiments do not represent the diet of the general population (consistent with the EFSA 2020 exclusion of targeted sampling); literature data are excluded likewise
    site = x.sampling_strategy.astype(str).str.contains("contaminated|experimental", case=False)
    x = x[~site]
    print(f"  removed contaminated-site/experimental samples: {int(site.sum())}")
    off = x.data_type.eq("official")
    sel = x.sampling_strategy.astype(str).str.contains("Selective", case=False)
    x["tier"] = np.select([(off & ~sel) | x.sample_source.eq("total_diet_study"), ~off & x.sample_source.isin(MARKET_SOURCES)], [1, 2], 3)
    x["rep"] = x.tier <= 2
    # R2: analytical method-development papers with samples of unknown origin are not used
    mdev = x.sampling_strategy.astype(str).str.contains("method_development") & x.tier.eq(3)
    x = x[~mdev]
    # R3: where national (tier 1) data for a food group exist only as composites, they replace lower-tier item data of that group
    pool_ = np.where(x.fbs_group.eq("Offals, Edible"), "Offal", x.module)
    k = pd.Series(list(zip(x.iso3, pool_)), index=x.index)
    t1mix = set(k[(x.tier == 1) & x["item"].isna()]); t1item = set(k[(x.tier == 1) & x["item"].notna()])
    only = t1mix - t1item
    drop = k.isin(only) & (x.tier > 1)
    x = x[~drop]
    print(f"  removed method-development records of unknown origin: {int(mdev.sum())}; lower-tier records replaced by national composites: {int(drop.sum())} in {sorted(only)}")
    x["pool"] = np.where(x.fbs_group.eq("Offals, Edible"), "Offal", x.module)
    x["w"] = pd.to_numeric(x.n_samples, errors="coerce").fillna(1).clip(lower=1)
    print(f"  concentration records: {len(x)}, {x.iso3.nunique()} countries/areas")
    return x


def wmean(d, keys):
    """Weight by sample number within each dataset, then by total sample number across datasets"""
    d = d.assign(lbw=d.value_LB_ng_g * d.w, ubw=d.value_UB_ng_g * d.w)
    s = d.groupby(keys + ["dataset_id"]).agg(lbw=("lbw", "sum"), ubw=("ubw", "sum"), w=("w", "sum")).reset_index()
    t = s.groupby(keys).agg(lbw=("lbw", "sum"), ubw=("ubw", "sum"), n=("w", "sum"), n_datasets=("dataset_id", "nunique")).reset_index()
    t["LB"] = t.lbw / t.n
    t["UB"] = t.ubw / t.n
    return t.drop(columns=["lbw", "ubw"])


MIN_COUNTRIES = 2
ADEQ_MIN = 3   # minimum number of countries with measurements of each EFSA-4 compound for a food item; otherwise the whole item is excluded


def adequate_items(c_item):
    """FBS food items with measurements of every EFSA-4 compound in at least ADEQ_MIN countries"""
    n = c_item[c_item["item"].isin(ITEM2MOD)].groupby(["item", "compound"]).iso3.nunique().unstack().reindex(columns=EFSA4)
    ok = n.ge(ADEQ_MIN).all(axis=1)
    return set(ok[ok].index), n
LEVEL_LABEL = {1: "Same food item, own country", 2: "Same food group, own country", 3: "Median of same food item, same subregion", 4: "Median of same food item, same income group",
               5: "Median of same food item, global", 6: "Median of same food group, global"}


def validate(c_item):
    """Leave-one-country-out cross-validation: for each measured country × food item × compound, remove the country, fill from levels 3–5 and compare with the measurement (MB = (LB+UB)/2)"""
    c = c_item.assign(MB=(c_item.LB + c_item.UB) / 2)
    rows = []
    for (item, comp), g in c.groupby(["item", "compound"]):
        for _, r in g.iterrows():
            o = g[g.iso3 != r.iso3]
            if o.empty:
                continue
            pred, lvl = None, None
            for name, key in [("Same subregion", "subregion"), ("Same income group", "income")]:
                s_ = o[o[key] == r[key]]
                if s_.iso3.nunique() >= MIN_COUNTRIES:
                    pred, lvl = s_.MB.median(), name
                    break
            glob = o.MB.median()
            if pred is None:
                pred, lvl = glob, "Global"
            rows.append({"iso3": r.iso3, "item": item, "compound": comp, "obs_MB": r.MB, "pred_hier": pred,
                         "level_used": lvl, "pred_global": glob})
    v = pd.DataFrame(rows)
    v = v[(v.obs_MB > 0) & (v.pred_hier > 0) & (v.pred_global > 0)]
    for k in ["hier", "global"]:
        v[f"ratio_{k}"] = v[f"pred_{k}"] / v.obs_MB
        v[f"within2_{k}"] = v[f"ratio_{k}"].between(0.5, 2)
        v[f"within10_{k}"] = v[f"ratio_{k}"].between(0.1, 10)
    v.to_csv(P / "FoodPFAS_intake_imputation_validation.csv", index=False, encoding="utf-8-sig")
    s_ = v.groupby("level_used").agg(n=("iso3", "size"), within2_hier=("within2_hier", "mean"), within10_hier=("within10_hier", "mean"),
                                     within2_global=("within2_global", "mean"), within10_global=("within10_global", "mean"))
    print("  leave-one-country-out cross-validation (MB):\n" + (s_.round(2)).to_string())
    print(f"  total {len(v)}: hierarchical borrowing within 2x {v.within2_hier.mean():.0%}, within 10x {v.within10_hier.mean():.0%}; "
          f"global median only within 2x {v.within2_global.mean():.0%}, within 10x {v.within10_global.mean():.0%}")


def wmean_rep(d, keys):
    """Representativeness tiers: each key combination uses only the highest tier available (1 national > 2 market > 3 other)"""
    best = d.groupby(keys).tier.transform("min")
    out = wmean(d[d.tier == best], keys)
    t = d[d.tier == best].groupby(keys).tier.first().reset_index()
    return out.merge(t, on=keys, how="left")


ATT = ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_50m_country_attributes.csv"
WB_ZIP = ROOT / "01_Data" / "01_Raw" / "API_NY.GNP.PCAP.CD_DS2_en_csv_v2_62327.zip"   # World Bank income groups (UN subregions come from M49)
M49_FIX = {"250": "FRA", "578": "NOR", "36": "AUS", "156": None}   # special cases of UN M49 → ISO3 (mainland China and Taiwan are identified by name, see load_fbs)


def load_att():
    a = pd.read_csv(ATT, dtype={"iso_n3": str})
    a = a[a.iso3.str.len() == 3].drop_duplicates("iso3").set_index("iso3")
    # income groups: current World Bank classification (World Development Indicators country metadata, updated 2026-11-11);
    # Natural Earth's older World Bank groups only where the World Bank gives none (Taiwan)
    inc_ne = a.income_grp.astype(str).str[:1].map({"1": "High", "2": "High", "3": "Upper middle", "4": "Lower middle", "5": "Low"})
    with zipfile.ZipFile(WB_ZIP) as z:
        wbm = pd.read_csv(z.open([n for n in z.namelist() if n.startswith("Metadata_Country")][0])).set_index("Country Code").IncomeGroup
    inc = wbm.map({"High income": "High", "Upper middle income": "Upper middle", "Lower middle income": "Lower middle",
                   "Low income": "Low"}).reindex(a.index).fillna(inc_ne)
    cont = a.continent.where(a.continent != "Seven seas (open ocean)", a.region_un.map({"Africa": "Africa", "Asia": "Asia", "Americas": "South America", "Oceania": "Oceania"}))
    return pd.DataFrame({"subregion": a.subregion, "income": inc, "continent": cont, "iso_n3": a.iso_n3})


def load_fbs():
    att = load_att()
    n3 = att.reset_index().dropna(subset=["iso_n3"]).query("iso_n3 != '-99'").set_index("iso_n3").iso3.to_dict()
    with zipfile.ZipFile(FBS_ZIP) as z:
        name = [n for n in z.namelist() if n.endswith("All_Data_(Normalized).csv")][0]
        cols = ["Area Code", "Area Code (M49)", "Area", "Item", "Element", "Year", "Value"]
        chunks = []
        for c in pd.read_csv(z.open(name), encoding="latin1", usecols=cols, chunksize=1_000_000, dtype={"Area Code (M49)": str}):
            chunks.append(c[(c.Element == "Food supply quantity (kg/capita/yr)") & c.Year.isin(YEARS) &
                            (c["Area Code"] < 5000) & c.Item.isin(ITEM2MOD)])   # Area Code ≥ 5000 are regional aggregates
    f = pd.concat(chunks)
    f["m49"] = f["Area Code (M49)"].str.strip("'").str.lstrip("0")
    f["iso3"] = f.m49.map(lambda m: M49_FIX[m] if m in M49_FIX else n3.get(m.zfill(3)))
    f.loc[f.Area.eq("China, mainland"), "iso3"] = "CHN"
    f.loc[f.Area.eq("China, Taiwan Province of"), "iso3"] = "TWN"
    f = f[f.iso3.notna() & ~f.Area.eq("China")]
    f = f.groupby(["iso3", "Item"]).Value.mean().reset_index()
    f["module"] = f.Item.map(ITEM2MOD)
    f["g_day"] = f.Value * 1000 / 365
    print(f"  FBS: {f.iso3.nunique()} countries, mean of {YEARS[0]}–{YEARS[-1]}")
    return f.rename(columns={"Item": "item"})[["iso3", "item", "module", "g_day"]]


def main():
    x = load_conc()
    f = load_fbs()
    x = x[~(x.data_type.eq("official") & x.sampling_strategy.astype(str).str.contains("Selective", case=False))]
    cv = x.groupby("iso3").agg(n_values=("module", "size"), modules_data=("module", "nunique"),
                               n_datasets=("dataset_id", "nunique")).reset_index()
    cv.to_csv(P / "FoodPFAS_intake_data_coverage.csv", index=False, encoding="utf-8-sig")
    att = load_att()
    c_item = wmean_rep(x.dropna(subset=["item"]), ["iso3", "item", "compound"]).join(att[["subregion", "income"]], on="iso3")
    c_mod = wmean_rep(x, ["iso3", "pool", "compound"])
    g_item = c_item.groupby(["item", "compound"])[["LB", "UB"]].median().reset_index()
    g_mod = c_mod.groupby(["pool", "compound"])[["LB", "UB"]].median().reset_index()

    def group_median(keys):
        t = c_item.groupby(keys + ["item", "compound"]).agg(LB=("LB", "median"), UB=("UB", "median"), k=("iso3", "nunique")).reset_index()
        return t[t.k >= MIN_COUNTRIES]
    r_item, i_item = group_median(["subregion"]), group_median(["income"])

    keep, ncount = adequate_items(c_item)
    drop_items = sorted(set(ITEM2MOD) - keep)
    excl = f[f["item"].isin(drop_items)].groupby("iso3").g_day.sum() / f.groupby("iso3").g_day.sum() * 100
    print(f"  food items with too few measurements, excluded: {', '.join(drop_items)}; share of consumption removed by country: median {excl.median():.1f}%, max {excl.max():.1f}%")
    f = f[f["item"].isin(keep)]
    grid = f.merge(pd.DataFrame({"compound": EFSA4}), how="cross").join(att[["subregion", "income"]], on="iso3")
    grid["pool"] = np.where(grid["item"].eq("Offals, Edible"), "Offal", grid["module"])
    LEVELS = [(1, c_item, ["iso3", "item", "compound"]), (2, c_mod, ["iso3", "pool", "compound"]),
              (3, r_item, ["subregion", "item", "compound"]), (4, i_item, ["income", "item", "compound"]),
              (5, g_item, ["item", "compound"]), (6, g_mod, ["pool", "compound"])]
    for lvl, tab, keys in LEVELS:
        grid = grid.merge(tab[keys + ["LB", "UB"]].rename(columns={"LB": f"LB{lvl}", "UB": f"UB{lvl}"}), on=keys, how="left")
    grid["level"] = np.select([grid[f"LB{l}"].notna() for l, _, _ in LEVELS], [l for l, _, _ in LEVELS], 0)
    for b in ["LB", "UB"]:
        grid[f"conc_{b}"] = np.nan
        for l, _, _ in LEVELS[::-1]:
            grid[f"conc_{b}"] = grid[f"{b}{l}"].where(grid[f"{b}{l}"].notna(), grid[f"conc_{b}"])
    grid["level_label"] = grid.level.map(LEVEL_LABEL)
    validate(c_item)
    grid = grid.drop(columns=[c for c in grid if c[:2] in ("LB", "UB") and c[2:].isdigit()])
    for b in ["LB", "UB"]:
        grid[f"intake_{b}_ng_kgbw_wk"] = grid[f"conc_{b}"] * grid.g_day * 7 / BW
        grid[f"EDI_{b}_ng_kgbw_day"] = grid[f"conc_{b}"] * grid.g_day / BW
    grid.to_csv(P / "FoodPFAS_intake_country_item.csv", index=False, encoding="utf-8-sig")

    # country totals
    one = grid.groupby(["iso3", "item", "module"]).agg(level=("level", "min"), g_day=("g_day", "first")).reset_index()
    cov = one.assign(own=one.level.le(2) * one.g_day).groupby("iso3").agg(g_day=("g_day", "sum"), own=("own", "sum"))
    cov["coverage_pct"] = 100 * cov.own / cov.g_day
    mods_own = one[one.level.le(2)].groupby("iso3").module.nunique().rename("modules_own")
    s = grid.groupby("iso3")[["intake_LB_ng_kgbw_wk", "intake_UB_ng_kgbw_wk"]].sum()
    pc = grid.pivot_table(index="iso3", columns="compound", values=["intake_LB_ng_kgbw_wk", "intake_UB_ng_kgbw_wk"], aggfunc="sum")
    pc.columns = [f"{c}_{'LB' if 'LB' in v else 'UB'}" for v, c in pc.columns]
    pm = grid.pivot_table(index="iso3", columns="module", values="intake_UB_ng_kgbw_wk", aggfunc="sum")
    pm.columns = [f"UB_{c}" for c in pm.columns]
    own_share = grid.assign(o=grid.level.le(2) * grid.intake_UB_ng_kgbw_wk).groupby("iso3").o.sum() / s.intake_UB_ng_kgbw_wk
    r = s.join(cov[["g_day", "coverage_pct"]]).join(mods_own).join(pc).join(pm)
    r["modules_own"] = r.modules_own.fillna(0).astype(int)
    r["intake_own_data_pct"] = 100 * own_share
    for b in ["LB", "UB"]:
        r[f"intake_{b}_ng_person_day"] = r[f"intake_{b}_ng_kgbw_wk"] * BW / 7
        r[f"EDI_{b}_ng_kgbw_day"] = r[f"intake_{b}_ng_kgbw_wk"] / 7
        r[f"diet_conc_{b}_ng_g"] = r[f"intake_{b}_ng_person_day"] / r.g_day
    r["pct_TWI_LB"] = 100 * r.intake_LB_ng_kgbw_wk / TWI
    r["pct_TWI_UB"] = 100 * r.intake_UB_ng_kgbw_wk / TWI
    r["main_result"] = (r.coverage_pct >= 50) & (r.modules_own >= 5)
    r["grade"] = np.where(r.main_result, "A", np.where(r.coverage_pct > 0, "B", "C"))
    r["excluded_g_day_pct"] = excl.reindex(r.index).fillna(0)
    r = r.join(att[["continent", "subregion", "income"]])
    r = r.reset_index().sort_values("intake_UB_ng_kgbw_wk", ascending=False)
    r.to_csv(P / "FoodPFAS_intake_country.csv", index=False, encoding="utf-8-sig")

    # concentration table (country × food item)
    conc = grid[["iso3", "module", "item", "compound", "level", "level_label", "conc_LB", "conc_UB", "g_day"]]
    conc.to_csv(P / "FoodPFAS_intake_conc_country_item.csv", index=False, encoding="utf-8-sig")
    print("  grades: " + ", ".join(f"{g} {n} countries" for g, n in r.grade.value_counts().sort_index().items()))
    k = r[r.main_result]
    print(f"  countries in the main result: {len(k)} (coverage ≥ 50% and own data for ≥ 5 food groups)")
    print(f"  median EFSA-4 intake: LB {k.intake_LB_ng_kgbw_wk.median():.2f}, UB {k.intake_UB_ng_kgbw_wk.median():.2f} ng/kg bw/week"
          f"（TWI {TWI}）")
    print(r[["iso3", "intake_LB_ng_kgbw_wk", "intake_UB_ng_kgbw_wk", "coverage_pct", "modules_own", "intake_own_data_pct", "main_result"]]
          .round(2).to_string(index=False))


if __name__ == "__main__":
    main()
