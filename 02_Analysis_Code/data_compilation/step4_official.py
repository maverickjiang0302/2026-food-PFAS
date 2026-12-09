"""
Step 4 - convert official data to the same unified format as the literature
=================================================================
Reads the official raw files in 01_Data/01_Raw/ (raw files are not modified) and writes:

  01_Data/02_Processed/FoodPFAS_official_samples_long.csv
      sample level: one row = one sample × one PFAS (EFSA, UK FSA and FDA have sample-level data)
  01_Data/02_Processed/FoodPFAS_official_groups.csv
      sample-group level: one row = dataset × country × year × food × PFAS, with n, number of detections and mean LB/MB/UB
      (FSANZ has only summary values from the report, which enter this level directly)

Dataset IDs follow 01_Data/Dataset_ID_Legend.md:
  D01 EFSA 2024 (zenodo 10635287)  sample-level csv
  D02 FDA TDS sets 1–14 (FY2018, FY2020, FY2021, FY2024, xlsx, ng/kg) + 2022 seafood retail survey (PDF)
  D03 FSANZ 27th ATDS, Appendix 3        PDF summary tables
  D04 UK FSA 2022-2023 monitoring              sample-level csv (FoodEx2 codes)
  D05 Japan NIHS: news summary only, no data, not processed
  D06/D07 Japan MAFF 2021–2025, D10 New Zealand MPI 2016 TDS, D12 Swedish Market Basket 2022, D13 Canada CFIA 2013-2016:
      compiled from the reports by curate_*.py into 01_Raw/*/*_PFAS_curated.csv and read here automatically

Non-detects (as in EFSA 2020, verified against its Annex A Table A.4):
  LB: all non-detects/non-quantified → 0
  UB: <LOD → LOD; <LOQ → LOQ
EFSA data also follow the EFSA 2020 exclusion rules (flagged, not deleted): sampled before 2007, suspect sampling, LOQ > 1 µg/kg.
  MB：(LB+UB)/2
Units are standardized to ng/g wet weight (= µg/kg).

Run: python 02_Analysis_Code/lit_extraction/step4_official.py
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).absolute().parent
sys.path.insert(0, str(HERE))
from step3_clean import norm_compound, norm_country, fbs_group, CMP, EFSA4, load_species_map  # noqa: E402

PROJECT_ROOT = HERE.parents[1]
RAW = PROJECT_ROOT / "01_Data" / "01_Raw"
OUT_DIR = PROJECT_ROOT / "01_Data" / "02_Processed"
OUT_SAMPLES = OUT_DIR / "FoodPFAS_official_samples_long.csv"
OUT_GROUPS = OUT_DIR / "FoodPFAS_official_groups.csv"

SAMPLE_COLS = ["dataset_id", "source", "source_file", "sample_id", "iso3", "country_std", "origin_iso3",
               "year", "food_category", "food_name_original", "species_common", "tissue", "processing",
               "sample_source", "sampling_strategy", "wild_farmed", "compound_raw", "compound",
               "result_type", "value_ng_g", "lod_ng_g", "loq_ng_g", "LB", "UB", "MB", "include", "exclude_reason"]

# ══════════════════════════════════════════════════════════
#  Food name → unified food_category (same categories as the literature in step2)
# ══════════════════════════════════════════════════════════
FOOD_RULES = [   # matched in order, specific before general; all with word boundaries, so that "milkshake" does not match "hake" or "peel" match "eel"
    # names easily misclassified by later rules come first
    ("vegetable",           r"egg ?plant|fruit used as vegetable|sweetcorn"),
    ("egg",                 r"^eggs?\b"),
    ("cereal_grain",        r"^bread\b"),
    ("oil_fat",             r"^oils?\b"),
    ("nut_seed",            r"peanut butter"),
    ("sugar_confectionery", r"^chocolate"),
    ("other_beverage",      r"^juice|\bjuice,|soft drink|^soy beverage"),
    ("fruit",               r"sultana"),
    ("drinking_water",      r"^water\b|\btap water|bottled (drinking )?water|well water|water, (tap|bottled)|drinking water"),
    ("infant_food",         r"\binfant|baby food|toddler|follow-on|young children"),
    ("supplement_fish_oil", r"fish oil|cod liver oil"),
    ("mixed_dish",          r"\bpizza|sandwich|burrito|lasagn|casserole|\bdinner\b|\bmeal\b|\bstew\b|\bsoup\b|spring rolls?|"
                            r"\bsushi|\bpie\b|pie,|hamburger$|^hamburger|dim sim|curry|stir.?fry|salad, |prepared salad|composite|dish"),
    ("cephalopod",          r"\bsquid|octopus|cuttlefish|calamari|sepia|loligo"),
    ("crustacean",          r"\bshrimps?\b|\bprawns?\b|\bcrabs?\b|crabmeat|lobster|crayfish|crawfish|langoustine|crustacean"),
    ("mollusc",             r"\bclams?\b|oysters?|mussels?|scallops?|cockles?|abalone|whelk|mollusc"),
    ("seaweed",             r"seaweed|\bnori\b|\bkelp\b|\balgae\b"),
    ("offal",               r"\bliver\b|\bkidneys?\b|\boffal|giblet|\bheart\b"),
    ("fish",                r"\bfish\b|\bfish |tuna|salmon|\bcod\b|tilapia|pollock|catfish|sardines?|herring|mackerel|\btrout|haddock|"
                            r"\bhakes?\b|\bsole\b|sea ?bass|\bcarp\b|anchov|halibut|plaice|\beels?\b|\bperch\b|whiting|monkfish|"
                            r"anglerfish|\brays?\b|\bskates?\b|dogfish|gurnard|\bbream\b|\bsprats?\b|swordfish|snapper|flounder|\bpike\b|barramundi"),
    ("processed_meat",      r"\bbacon|\bham\b|sausage|salami|frankfurter|hot ?dog\b|bologna|luncheon|pepperoni|jerky|"
                            r"p[aâ]t[eé]\b|preserved meat|\bcured\b"),
    ("poultry_meat",        r"chicken|turkey|\bduck\b|poultry|\bgoose\b"),
    ("pork",                r"\bpork\b|\bpig\b|piglet"),
    ("lamb_mutton",         r"\blamb\b|mutton|\bgoat\b"),
    ("beef",                r"\bbeef\b|\bveal\b|\bsteak\b|mince\b"),
    ("other_meat",          r"kangaroo|venison|rabbit|\bhorse\b|\bboar\b|\bgame\b|reindeer|\bmeat\b"),
    ("egg",                 r"^eggs?\b|\beggs?,|\begg\b(?! ?plant)|omelette"),
    ("dairy_product",       r"cheese|yog(h)?urt|\bcream\b|\bbutter\b|ice cream|milk ?shake|dessert, milk|fermented milk|kefir|custard"),
    ("milk",                r"\bmilk\b"),
    ("rice",                r"\brice\b"),
    ("cereal_grain",        r"\bbread|cereal|\boats?\b|pasta|noodle|wheat|flour|biscuit|\bcake|muffin|cracker|granola|muesli|"
                            r"\bbuns?\b|\brolls?\b|pancake|waffle|tortilla|bakery|\bgrains?\b|cookie|pastry|doughnut|bagel|croissant|"
                            r"oatmeal|quinoa|pretzel|cornbread|brownie"),
    ("root_tuber",          r"potato|cassava|\byams?\b|\btaro\b|french fries|\bchips\b|starchy root"),
    ("legume",              r"lentil|chickpea|\btofu\b|\bsoy|baked beans|legumes?, canned|beans, dried|kidney beans?|\bpulses?\b|"
                            r"lima beans|beans, (black|pinto|white|refried)|veggie burger"),
    ("nut_seed",            r"almond|peanut|\bnuts?\b|\bseeds\b(?!less)|coconut|walnut|cashew|pistachio|hazelnut"),
    ("fruit",               r"\bapples?\b|banana|\boranges?\b|\bgrapes?\b|\bpears?\b|peach|pineapple|\bmangoe?s?\b|kiwi|melon|"
                            r"cantaloupe|strawberr|berr(y|ies)|\bplums?\b|cherr|lemon|avocado|nectarine|apricot|raisin|\bfruit|citrus|"
                            r"\bpome\b|grapefruit|mandarin|\bdates?\b|\bfigs?\b"),
    ("vegetable",           r"cabbage|lettuce|broccoli|carrot|tomato|cucumber|\bonions?\b|garlic|spinach|celery|pumpkin|zucchini|squash|"
                            r"capsicum|\bpeppers?\b|mushroom|fung|cauliflower|beetroot|\bbeets?\b|\bcorn\b|\bpeas\b|green beans|collards|"
                            r"\bherbs?\b|\bolives?\b|bok choi|asparagus|egg ?plant|vegetable|brassica|\bleaf\b|\bstem\b|\bbulb\b|sweet corn|"
                            r"\bkale\b|brussels|sprouts|leek|radish|turnip|artichoke|okra|chard|endive|parsley|\bbeans?, green"),
    ("oil_fat",             r"\boils?\b|margarine|\blard\b|animal fat|dripping|\bfat\b"),
    ("sugar_confectionery", r"\bsugar|chocolate|candy|\bhoney\b|\bjam\b|confection|syrup|marmalade|lollies"),
    ("tea_coffee",          r"coffee|\btea\b|teabags?"),
    ("other_beverage",      r"juice|\bbeer\b|\bwine\b|\bsoda\b|\bcola\b|soft drink|\bdrink|beverage|alcoholic|cordial|spirits"),
]
FOOD_RE = [(c, re.compile(p, re.I)) for c, p in FOOD_RULES]

def classify_food(name):
    s = str(name or "")
    for c, rx in FOOD_RE:
        if rx.search(s):
            return c
    return "other"

def processing_of(name):
    s = str(name or "").lower()
    for k, rx in [("canned", r"canned|\bcan\b|in brine|in water|in oil"), ("smoked", r"smok"),
                  ("dried", r"dried|powder"), ("fried", r"fried|frying"), ("cooked", r"cooked|boiled|baked|roast|grill|bbq|steamed|broiled"),
                  ("frozen", r"frozen"), ("raw", r"\braw\b|fresh|unprocessed")]:
        if re.search(rx, s):
            return k
    return "unknown"

SPECIES_MAP = load_species_map()

def fbs_of(cat, name, species=None):
    return fbs_group({"food_category": cat, "species_latin": species, "species_common": species,
                      "food_name_original": name}, SPECIES_MAP)

def bounds(result_type, value, lod, loq):
    """Return (LB, UB). result_type: VAL / LOD / LOQ"""
    if result_type == "VAL":
        return value, value
    if result_type == "LOD":
        return 0.0, lod if pd.notna(lod) else loq
    if result_type == "LOQ":
        return 0.0, (loq if pd.notna(loq) else lod)
    return np.nan, np.nan

def fnum(x):
    try:
        v = float(str(x).replace(",", "").strip())
        return v if np.isfinite(v) else np.nan
    except Exception:
        return np.nan

# ══════════════════════════════════════════════════════════
#  D01 EFSA (sample level)
# ══════════════════════════════════════════════════════════
EFSA_L2_CAT = {
    "Fish meat": "fish", "Fish offal": "fish", "Fish products": "fish", "Crustaceans": "crustacean",
    "Water molluscs": "mollusc", "Fish and other seafood (including amphibians, reptiles, snails and insects)": "fish",
    "Poultry": "poultry_meat", "Game mammals": "other_meat", "Game birds": "other_meat",
    "Edible offal, farmed animals": "offal", "Edible offal, game animals": "offal",
    "Preserved meat": "processed_meat", "Sausages": "processed_meat", "Pastes, pâtés and terrines": "processed_meat",
    "Meat and meat products (including edible offal)": "other_meat",
    "Eggs and egg products": "egg", "Eggs, fresh": "egg", "Eggs, powder": "egg",
    "Liquid milk": "milk", "Concentrated milk": "milk", "Cheese": "dairy_product", "Cream and cream products": "dairy_product",
    "Fermented milk products": "dairy_product", "Milk and dairy products": "dairy_product", "Milk and milk product imitates": "other",
    "Potatoes and potatoes products": "root_tuber", "Other starchy roots and tubers": "root_tuber",
    "Legumes, beans, dried": "legume", "Legumes, beans, green, with pods": "vegetable",
    "Animal fat": "oil_fat", "Fish oil": "supplement_fish_oil", "Margarine and similar products": "oil_fat", "Vegetable oil": "oil_fat",
    "Beer and beer-like beverage": "other_beverage", "Wine": "other_beverage", "Concentrated fruit juice": "other_beverage",
    "Honey": "sugar_confectionery", "Chocolate (Cocoa) products": "sugar_confectionery",
    "Confectionery (non-chocolate)": "sugar_confectionery", "Dessert sauces": "sugar_confectionery",
}
EFSA_L1_CAT = {
    "Drinking water (water without any additives except carbon dioxide; includes water ice for consumption)": "drinking_water",
    "Grains and grain-based products": "cereal_grain", "Vegetables and vegetable products (including fungi)": "vegetable",
    "Fruit and fruit products": "fruit", "Food for infants and small children": "infant_food",
    "Composite food (including frozen products)": "mixed_dish", "Snacks, desserts, and other foods": "other",
    "Herbs, spices and condiments": "other", "Sugar and confectionary": "sugar_confectionery",
    "Alcoholic beverages": "other_beverage", "Fruit and vegetable juices": "other_beverage",
}
EFSA_LIVESTOCK = [(r"pork|piglet", "pork"), (r"beef|veal", "beef"), (r"mutton|lamb|goat", "lamb_mutton")]
EFSA_POINT = {"Retail": "retail_market", "Distribution: wholesale and retail sale": "retail_market", "Wholesale": "retail_market",
              "Mobile retailer or market/street vendor": "retail_market", "Fishing": "local_catch", "Fishery activities": "local_catch",
              "Fishing and fish processing": "local_catch", "Hunting": "local_catch", "Primary production": "farm", "Farm": "farm",
              "Aquaculture": "farm", "Hatchery": "farm", "Growing crops": "farm", "Slaughterhouse": "farm"}

def efsa():
    f = RAW / "EFSA" / "FoodPFAS_D01_2024_EFSA_Occurrence_enriched.csv"
    if not f.exists():
        print(f"  [skipped] {f} not found"); return pd.DataFrame(columns=SAMPLE_COLS)
    cols = ["Acronym", "ANALYSISLEVEL1_ID", "ANALYSISLEVEL2_ID", "ANALYSISLEVEL3_ID", "sampCountry_id", "origCountry_id",
            "prodTreat_id", "SAMPY", "progSampStrategy_id", "sampPoint_id", "RESLOD", "RESLOQ", "RESVAL", "resType_id",
            "labSampCode_a", "outcome", "paramType_id", "FILENAME"]
    e = pd.read_csv(f, usecols=cols, low_memory=False)
    n0 = len(e)
    # paramType "Sum" occurs in these data only for PFOS (sum of isomers = total PFOS) and is kept; "Part of a sum" are its components and are removed to avoid double counting
    e = e[(e["outcome"] != "Delete") & (e["paramType_id"] != "Part of a sum")].copy()
    print(f"  D01 EFSA: {n0} rows → {len(e)} rows after removing duplicates flagged for deletion in the 2024 release")
    l2, l3 = e["ANALYSISLEVEL2_ID"].astype(str), e["ANALYSISLEVEL3_ID"].astype(str)
    cat = l2.map(EFSA_L2_CAT)
    cat = cat.fillna(e["ANALYSISLEVEL1_ID"].map(EFSA_L1_CAT))
    is_live = l2.eq("Livestock meat")
    lv = l3.str.lower()
    live_cat = np.select([lv.str.contains(p) for p, _ in EFSA_LIVESTOCK], [c for _, c in EFSA_LIVESTOCK], "other_meat")
    cat = np.where(is_live, live_cat, cat)
    cat = pd.Series(cat, index=e.index).fillna("other")
    cat = np.where(l3.str.contains("Cuttlefish|Squid", case=False), "cephalopod", cat)
    e["food_category"] = cat
    name = pd.Series(np.where(l3.eq(l2) | l3.isin(["nan", ""]), l2, l3), index=e.index)
    name = name.replace({"Fish and other seafood (including amphibians, reptiles, snails and insects)": "Fish and seafood (unspecified)"})
    e["food_name_original"] = name
    # a few EFSA category names do not match the FAO food balance sheet categories and are corrected by name
    fix = {"Butter": "dairy_product", "Ice cream, milk-based": "dairy_product", "Potato crisps": "root_tuber",
           "Popcorn": "cereal_grain", "Omelette, plain": "egg"}
    e["food_category"] = [fix.get(n, c) for n, c in zip(name, e["food_category"])]
    e["tissue"] = np.where(l2.eq("Fish offal"), "offal", np.where(l2.eq("Fish meat"), "muscle", "edible_portion"))
    e["tissue"] = np.where(e["food_category"].eq("offal"), "offal", e["tissue"])
    cc = e["sampCountry_id"].map(norm_country)
    e["iso3"] = [c[0] for c in cc]; e["country_std"] = [c[1] for c in cc]
    e["origin_iso3"] = [norm_country(c)[0] if str(c) not in ("Unknown", "Not Available", "nan") else ""
                        for c in e["origCountry_id"]]
    rt = e["resType_id"].map({"Numerical Value": "VAL", "Non Detected Value ( less than LOD)": "LOD",
                              "Non Quantified Value ( less than LOQ)": "LOQ"})
    val, lod, loq = e["RESVAL"].map(fnum), e["RESLOD"].map(fnum), e["RESLOQ"].map(fnum)   # µg/kg = ng/g
    lb_ub = [bounds(r, v, d, q) for r, v, d, q in zip(rt, val, lod, loq)]
    strat = e["progSampStrategy_id"].astype(str)
    out = pd.DataFrame({
        "dataset_id": "D01", "source": "EFSA 2024 occurrence (zenodo 10635287)", "source_file": e["FILENAME"],
        "sample_id": e["labSampCode_a"].astype(str), "iso3": e["iso3"], "country_std": e["country_std"],
        "origin_iso3": e["origin_iso3"], "year": e["SAMPY"], "food_category": e["food_category"],
        "food_name_original": e["food_name_original"], "species_common": np.where(e["food_category"].isin(["fish", "crustacean", "mollusc", "cephalopod"]), e["food_name_original"], ""),
        "tissue": e["tissue"], "processing": e["prodTreat_id"].astype(str).str.lower(),
        "sample_source": e["sampPoint_id"].map(EFSA_POINT).fillna("unknown"), "sampling_strategy": strat,
        "wild_farmed": np.where(e["sampPoint_id"].eq("Aquaculture"), "farmed", "unknown"),
        "compound_raw": e["Acronym"], "result_type": rt, "value_ng_g": val, "lod_ng_g": lod, "loq_ng_g": loq,
        "LB": [a for a, _ in lb_ub], "UB": [b for _, b in lb_ub]})
    why = pd.Series("", index=e.index)
    why = why.mask(e["SAMPY"] < 2007, "Sampled before 2007 (also excluded by EFSA 2020)")
    hi = (loq > 1) | (loq.isna() & (val > 1))
    why = why.mask(hi & why.eq(""), "LOQ > 1 µg/kg (also excluded by EFSA 2020)")
    why = why.mask(strat.eq("Suspect sampling") & why.eq(""), "Suspect/targeted sampling (also excluded by EFSA 2020)")
    out["exclude_reason"] = why.values
    dup = out.duplicated(["sample_id", "compound_raw", "iso3", "year", "food_name_original"], keep="first") & out["sample_id"].ne("nan")
    if dup.any():
        print(f"  D01 EFSA: {int(dup.sum())} duplicate rows of the same sample and compound, first kept")
        out = out[~dup]
    return out

# ══════════════════════════════════════════════════════════
#  D04 UK FSA (sample level, FoodEx2 codes)
# ══════════════════════════════════════════════════════════
# Code meanings from data.food.gov.uk/codes/foodtype/id/<code> (FSA FoodEx2 register)
FOODEX2 = {"A02FL": "Crabs, sea-spiders", "A02DB": "European sardine", "A02CV": "Mackerel, atlantic", "A02BX": "Cod, atlantic",
           "A02JB": "Cuttlefish, common", "A08BL": "European seabass", "A02DF": "Herring, atlantic",
           "A02BJ": "Anglerfish and monkfish", "A02CB": "Hakes", "A02FR": "Lobster, european", "A08QL": "Dover sole",
           "A02BE": "Plaice, european", "A0VZS": "Gurnards", "A0FVE": "Dogfishes and hounds", "A02CA": "Haddock",
           "A08QH": "Lemon sole", "A02JH": "Squids", "A0G2X": "Rays and skates", "A09CL": "Spotted ray", "A02DQ": "Rays"}
UK_COMPOUND = {"Perfluorooctane sulfonate (PFOS) - linear": "L-PFOS", "Perfluorooctane sulfonate (PFOS) - branched": "br-PFOS",
               "Perfluorobutanoic acid": "PFBA", "Perfluoropentanoic acid": "PFPeA", "Perfluorohexanoic acid": "PFHxA",
               "Perfluoroheptanoic acid": "PFHpA", "Perfluorooctanoic acid": "PFOA", "Perfluorononanoic acid": "PFNA",
               "Perfluorododecanoic acid": "PFDoDA", "Perfluorohexane sulfonate": "PFHxS"}

def uk_fsa():
    f = RAW / "UK_FSA" / "FoodPFAS_D04_UK_FSA_PFAS.csv"
    if not f.exists():
        print(f"  [skipped] {f} not found"); return pd.DataFrame(columns=SAMPLE_COLS)
    u = pd.read_csv(f, encoding="latin1", low_memory=False)
    u.columns = [c.replace("ï»¿", "").replace("﻿", "") for c in u.columns]
    base = u["sampMatCode"].str.split("#").str[0]
    name = base.map(FOODEX2).fillna(base)
    cat = name.map(classify_food)
    val, loq = u["resVal"].map(fnum), u["resLOQ"].map(fnum)            # G050A = µg/kg
    rt = u["resType"].map({"VAL": "VAL", "LOQ": "LOQ", "LOD": "LOD"})
    lb_ub = [bounds(r, v, np.nan, q) for r, v, q in zip(rt, val, loq)]
    out = pd.DataFrame({
        "dataset_id": "D04", "source": "UK FSA PFAS monitoring 2022-2023", "source_file": f.name,
        "sample_id": u["sampId"], "iso3": "GBR", "country_std": "United Kingdom of Great Britain and Northern Ireland",
        "origin_iso3": u["origCountry"].map(lambda c: "GBR" if c == "GB" else norm_country(c)[0]),
        "year": u["sampY"], "food_category": cat, "food_name_original": name, "species_common": name,
        "tissue": "muscle", "processing": "raw", "sample_source": "unknown", "sampling_strategy": "monitoring",
        "wild_farmed": "unknown", "compound_raw": u["paramText"].map(UK_COMPOUND).fillna(u["paramText"]),
        "result_type": rt, "value_ng_g": val, "lod_ng_g": np.nan, "loq_ng_g": loq,
        "LB": [a for a, _ in lb_ub], "UB": [b for _, b in lb_ub], "exclude_reason": ""})
    print(f"  D04 UK FSA: {len(out)} rows, {u['sampId'].nunique()} samples")
    return out

# ══════════════════════════════════════════════════════════
#  D02 FDA (PDF tables, ng/kg)
# ══════════════════════════════════════════════════════════
FDA_FILES = [  # file, sampling year, note
    # TDS sets 2, 6 and 7 were previously read from PDF; all 14 sets are now read from the FDA xlsx files (fda_xlsx), so only the seafood survey remains here
    ("FoodPFAS_D02_FDA_additional.pdf", 2021, "FDA 2022 seafood survey, retail, 81 samples (2021-2022)"),
]
LIM_RX = re.compile(r"(?:MDL|LCMRL|LCRML)\s*=\s*([\d.]+)", re.I)

def _cell(x):
    return re.sub(r"\s+", " ", str(x or "")).strip()

def _fda_header(row):
    """Header: return [(column number, compound, limit of detection ng/kg)]"""
    out = []
    for j, c in enumerate(row):
        c = _cell(c)
        if j == 0 or not c:
            continue
        name = c.split(" ")[0]
        if not re.match(r"^(PF|HFPO|NaDONA|\d+Cl|\d+:\d|\d+ ?:?\d*FTS|FOSA|PFOSA)", name, re.I):
            if re.match(r"^\d+:\d", c):
                name = c.split(" MDL")[0]
            else:
                continue
        if re.match(r"^\d+:\d+$", name) or re.match(r"^10:2$", name):
            name = c.split(" MDL")[0]
        m = LIM_RX.search(c)
        out.append((j, name, float(m.group(1)) if m else np.nan))
    return out

def fda():
    import pdfplumber
    rows = []
    for fname, year, note in FDA_FILES:
        f = RAW / "FDA_TDS" / fname
        if not f.exists():
            print(f"  [skipped] {f} not found"); continue
        seafood = "seafood" in note
        with pdfplumber.open(f) as pdf:
            for pg in pdf.pages:
                for t in pg.extract_tables():
                    if not t or len(t[0]) < 6:
                        continue
                    head = [_cell(c) for c in t[0]]
                    hdr = _fda_header(t[0])
                    # in the 2019 release the limit of detection is on the second row
                    start = 1
                    if t[1] and all(LIM_RX.search(_cell(c)) or not _cell(c) for c in t[1][1:]):
                        for k, (j, n, lim) in enumerate(hdr):
                            m = LIM_RX.search(_cell(t[1][j]))
                            if m: hdr[k] = (j, n, float(m.group(1)))
                        start = 2
                    if not hdr:
                        continue
                    group = head[0]
                    meta_cols = {}
                    if seafood:
                        for j, h in enumerate(head):
                            if "Description" in h: meta_cols["desc"] = j
                            if "Wild" in h: meta_cols["wf"] = j
                            if "Origin" in h: meta_cols["orig"] = j
                            if "Packaging" in h: meta_cols["pack"] = j
                    body = t[start:]
                    # seafood table: the limit of detection is in the "MDL (ng/kg) Instrument n" row below the table
                    inst_lim = {}
                    for r in body:
                        c0 = _cell(r[0])
                        if c0.startswith("MDL") or c0.startswith("(LCMRL") or "LCMRL" in c0:
                            key = "2" if "**" in c0 or "Instrument 2" in c0 else "1"
                            lims = {}
                            for j, n, _ in hdr:
                                v = fnum(re.sub(r"[^\d.]", "", _cell(r[j]))) if j < len(r) else np.nan
                                m = LIM_RX.search(_cell(r[j])) if j < len(r) else None
                                lims[n] = float(m.group(1)) if m else v
                            inst_lim[key] = lims
                    for r in body:
                        c0 = _cell(r[0])
                        if not c0 or c0.startswith(("MDL", "(LCMRL", "*")) or "LCMRL" in c0 or c0.lower().startswith("detection limits"):
                            continue
                        inst = "2" if c0.endswith("**") else "1"
                        sid = c0.rstrip("* ").strip()
                        if seafood:
                            desc = _cell(r[meta_cols.get("desc", 1)])
                            sp = re.match(r"^([a-z]+)", sid)
                            food = f"{sp.group(1)}: {desc}" if sp else desc
                            orig = _cell(r[meta_cols["orig"]]) if "orig" in meta_cols else ""
                            orig = "" if orig in ("NI", "not available") else re.sub(r"[+]|\(.*?\)", "", orig).strip()
                            wf = {"W": "wild", "A": "farmed"}.get(_cell(r[meta_cols.get("wf", 2)]), "unknown")
                            pack = _cell(r[meta_cols["pack"]]) if "pack" in meta_cols else ""
                        else:
                            food, orig, wf, pack = sid, "", "unknown", ""
                        for j, comp, lim in hdr:
                            if j >= len(r):
                                continue
                            v = _cell(r[j]).replace("< ", "<")
                            if not v or "Not Determined" in v or "Interference" in v:
                                continue
                            lims_i = inst_lim.get(inst) or (next(iter(inst_lim.values())) if inst_lim else {})
                            lim2 = lims_i.get(comp, lim) if seafood else lim
                            if pd.isna(lim2):
                                lim2 = lim
                            if v.startswith("<"):
                                rt, val = "LOD", np.nan
                            else:
                                val = fnum(re.sub(r"[^\d.]", "", v))
                                if pd.isna(val):
                                    continue
                                rt = "VAL"
                            rows.append({"dataset_id": "D02", "source": note, "source_file": fname,
                                         "sample_id": f"{fname}|p{pg.page_number}|{sid}", "year": year, "food_name_original": food,
                                         "origin_iso3": norm_country(orig)[0] if orig else "", "wild_farmed": wf,
                                         "processing": "canned" if pack.lower() in ("can", "foil pouch") else processing_of(food),
                                         "compound_raw": comp, "result_type": rt, "value_ng_g": val / 1000 if rt == "VAL" else np.nan,
                                         "lod_ng_g": lim2 / 1000 if pd.notna(lim2) else np.nan, "loq_ng_g": np.nan,
                                         "group": group})
    if not rows:
        return pd.DataFrame(columns=SAMPLE_COLS)
    d = pd.DataFrame(rows)
    d["iso3"], d["country_std"] = "USA", "United States of America"
    d["food_category"] = d["food_name_original"].map(classify_food)
    d["species_common"] = np.where(d["food_category"].isin(["fish", "crustacean", "mollusc", "cephalopod"]),
                                   d["food_name_original"].str.split(":").str[0], "")
    d["tissue"] = "edible_portion"
    d["sample_source"] = "retail_market"
    d["sampling_strategy"] = np.where(d["source"].str.contains("seafood"), "targeted survey (retail)", "total diet study")
    lb_ub = [bounds(r, v, l, np.nan) for r, v, l in zip(d["result_type"], d["value_ng_g"], d["lod_ng_g"])]
    d["LB"] = [a for a, _ in lb_ub]; d["UB"] = [b for _, b in lb_ub]
    d["exclude_reason"] = ""
    print(f"  D02 FDA: {len(d)} rows, {d['sample_id'].nunique()} samples, {(d['result_type'] == 'VAL').sum()} detected values")
    return d.drop(columns=["group"])

# ══════════════════════════════════════════════════════════
#  D02 FDA TDS sets 1–14 (FDA xlsx, ng/kg)
#  Non-detects written as <MDL: LB = 0, UB = MDL; NR / Not Determined = not reported, skipped; bottled water is not food, skipped
# ══════════════════════════════════════════════════════════
FDA_XLSX_DIR = RAW / "FDA_TDS" / "xlsx_2019-2024"

def _comp_name(c):
    c = _cell(c)
    c = re.split(r"\s+MDL|\s+Interference|\s+LCMRL", c)[0]
    return re.sub(r"[*†‡]+", "", c).strip()

def fda_xlsx():
    import openpyxl
    rows, checks = [], []
    files = sorted(FDA_XLSX_DIR.glob("FDA_TDS_ds*.xlsx"))
    if not files:
        print(f"  [skipped] {FDA_XLSX_DIR} not found"); return pd.DataFrame(columns=SAMPLE_COLS)
    for f in files:
        wb = openpyxl.load_workbook(f, read_only=True, data_only=True)
        ds_no = int(re.search(r"ds(\d+)", f.name).group(1))
        first = [list(r) for r in wb.worksheets[0].iter_rows(values_only=True)]
        note = " ".join(_cell(r[0]) for r in first[:3] if r and r[0])
        fy = re.search(r"FY\s?(\d{4})", note)
        year = int(fy.group(1)) if fy else np.nan
        n_rep = re.search(r"The (\d+) samples", note)
        det_rep = re.search(r"while (\d+) samples?", note)
        n_water = 0
        for ws in wb.worksheets:
            if ws.title.lower().startswith("bottled water"):      # bottled water is not food; counted only to check sample numbers
                n_water += sum(1 for r in ws.iter_rows(values_only=True)
                               if r[0] and any(isinstance(x, (int, float)) or (isinstance(x, str) and x.strip().startswith("<")) for x in r[1:]))
                continue
            if ws.title.lower().startswith("legend"):
                continue
            grid = [list(r) for r in ws.iter_rows(values_only=True)]
            hdr, lims, loqs, start = {}, {}, {}, None
            for i, r in enumerate(grid):
                c0 = _cell(r[0]) if r else ""
                cells = [_cell(x) for x in r]
                if not hdr and sum(bool(LIM_RX.search(x)) for x in cells[1:]) >= 3:      # old format: header cells contain "PFOA MDL=20"
                    for j, x in enumerate(cells[1:], 1):
                        if x and x.lower() != "none":
                            hdr[j] = _comp_name(x)
                            m = LIM_RX.search(x)
                            lims[j] = float(m.group(1)) if m else np.nan
                    start = i + 1
                elif not hdr and c0 == "Analyte":                                          # new format: Analyte / MDL / LOQ rows
                    hdr = {j: _comp_name(x) for j, x in enumerate(cells[1:], 1) if x}
                    start = i + 1
                elif hdr and c0 in ("MDL", "LOQ"):
                    for j in hdr:
                        v = fnum(re.sub(r"[^\d.]", "", cells[j])) if j < len(cells) else np.nan
                        (lims if c0 == "MDL" else loqs)[j] = v
                    start = i + 1
            if not hdr:
                continue
            for i, r in enumerate(grid[start:], start):
                c0 = _cell(r[0]) if r else ""
                if not c0 or c0.startswith(("*", "†", "‡", "Note", "Measured", "MDL", "LOQ", "NR", "<")) or len(c0) > 150:
                    continue
                vals = {j: _cell(r[j]) for j in hdr if j < len(r) and _cell(r[j])}
                if not vals:
                    continue
                sid = f"{f.name}|{ws.title}|r{i + 1}"
                for j, v in vals.items():
                    comp = hdr[j]
                    if v.upper().startswith("NR") or "Not Determined" in v or "Interference" in v:
                        continue
                    lod, loq = lims.get(j, np.nan), loqs.get(j, np.nan)
                    if v.startswith("<"):
                        rt, val = ("LOQ" if "LOQ" in v.upper() else "LOD"), np.nan
                    else:
                        val = fnum(re.sub(r"[^\d.]", "", v))
                        if pd.isna(val):
                            continue
                        rt = "VAL"
                    rows.append({"dataset_id": "D02", "source": f"FDA Total Diet Study PFAS, Dataset {ds_no} (FY{year} samples)",
                                 "source_file": f.name, "sample_id": sid, "year": year, "food_name_original": c0,
                                 "origin_iso3": "", "wild_farmed": "unknown", "processing": processing_of(c0),
                                 "compound_raw": comp, "result_type": rt,
                                 "value_ng_g": val / 1000 if rt == "VAL" else np.nan,
                                 "lod_ng_g": lod / 1000 if pd.notna(lod) else np.nan,
                                 "loq_ng_g": loq / 1000 if pd.notna(loq) else np.nan})
        x = [r for r in rows if r["source_file"] == f.name]
        n_s = len({r["sample_id"] for r in x}); n_d = len({r["sample_id"] for r in x if r["result_type"] == "VAL"})
        checks.append((f.name, int(n_rep.group(1)) if n_rep else np.nan, n_s + n_water, int(det_rep.group(1)) if det_rep else np.nan, n_d))
    d = pd.DataFrame(rows)
    d["iso3"], d["country_std"] = "USA", "United States of America"
    d["food_category"] = d["food_name_original"].map(classify_food)
    d["species_common"] = np.where(d["food_category"].isin(["fish", "crustacean", "mollusc", "cephalopod"]),
                                   d["food_name_original"].str.split(r"[,;(]").str[0], "")
    d["tissue"], d["sample_source"], d["sampling_strategy"] = "edible_portion", "retail_market", "total diet study"
    lb_ub = [bounds(r, v, l, q) for r, v, l, q in zip(d["result_type"], d["value_ng_g"], d["lod_ng_g"], d["loq_ng_g"])]
    d["LB"] = [a for a, _ in lb_ub]; d["UB"] = [b for _, b in lb_ub]
    d["exclude_reason"] = ""
    fda_xlsx.checks = checks
    print(f"  D02 FDA TDS xlsx: {len(files)} sets, {len(d)} rows, {d['sample_id'].nunique()} samples, {(d['result_type'] == 'VAL').sum()} detected values")
    for fn, nr, ns, dr, nd_ in checks:
        flag = "" if (nr == ns and dr == nd_) else "  ← inconsistent with the source note, please check"
        print(f"     {fn}: samples {ns} (incl. bottled water; source {nr}), with detections {nd_} (source {dr}){flag}")
    return d

# ══════════════════════════════════════════════════════════
#  D03 FSANZ 27th ATDS (summary values only)
# ══════════════════════════════════════════════════════════
def fsanz_groups():
    import pdfplumber
    f = RAW / "FSANZ_AUS" / "FoodPFAS_D03_2023_FSANZ_27th_ATDS_Appendix3.pdf"
    if not f.exists():
        print(f"  [skipped] {f} not found"); return pd.DataFrame()
    recs = []
    with pdfplumber.open(f) as pdf:
        full = False
        for pg in pdf.pages[:5]:
            txt = pg.extract_text() or ""
            if "3.1-2" in txt:
                full = True
            for t in pg.extract_tables():
                for r in t:
                    if not r or len(r) != 9 or not r[0] or not re.match(r"^\d+$", _cell(r[1])):
                        continue
                    if not full:
                        continue                                    # only the full version 3.1-2 is used
                    food = _cell(r[0]).replace("- ", "-").replace("non-poultry", "non-poultry")
                    n = int(_cell(r[1])); det = fnum(_cell(r[2]).rstrip("%"))
                    lb, mb, ub = fnum(r[3]), fnum(r[4]), fnum(r[5])
                    recs.append({"food_name_original": food, "n_samples": n, "detection_freq_pct": det,
                                 "compound": "PFOS", "value_LB_ng_g": lb, "value_MB_ng_g": mb, "value_UB_ng_g": ub,
                                 "lod_ng_g": 0.05 if "water" not in food.lower() else 0.001})
    d = pd.DataFrame(recs).drop_duplicates(["food_name_original", "compound"])
    d = d[~d["food_name_original"].str.match(r"^(All other foods|Water \(tap and bottled\))")]   # combined rows of the short tables
    # PFOA and PFHxS were not detected in any food (report section 3.2); LOR from Appendix 3.3-1: PFOA 0.10, PFHxS = 0.10-0.05 = 0.05 µg/kg
    nd = []
    for _, r in d.iterrows():
        water = "water" in r["food_name_original"].lower()
        for comp, lor in [("PFOA", 0.001 if water else 0.10), ("PFHxS", 0.001 if water else 0.05), ("PFNA", np.nan)]:
            nd.append({**r.to_dict(), "compound": comp, "detection_freq_pct": 0.0, "value_LB_ng_g": 0.0,
                       "value_MB_ng_g": lor / 2 if pd.notna(lor) else np.nan, "value_UB_ng_g": lor, "lod_ng_g": lor})
    d = pd.concat([d, pd.DataFrame(nd)], ignore_index=True)
    d["n_detected"] = (d["n_samples"] * d["detection_freq_pct"] / 100).round()
    d["dataset_id"], d["source"] = "D03", "FSANZ 27th ATDS (2019-2020), Appendix 3"
    d["source_detail"] = f.name + "; PFOS: App. 3.1-2; PFOA/PFHxS: not detected, LOR from App. 3.3-1; PFNA: not detected, LOR not reported"
    d["iso3"], d["country_std"] = "AUS", "Australia"
    d["year_start"], d["year_end"] = 2019, 2020
    d["food_category"] = d["food_name_original"].map(classify_food)
    d["tissue"] = np.where(d["food_category"].eq("offal"), "offal", "edible_portion")
    d["processing"] = d["food_name_original"].map(processing_of)
    d["sample_source"], d["sampling_strategy"], d["statistic"] = "retail_market", "total diet study (composites)", "mean"
    print(f"  D03 FSANZ: {d['food_name_original'].nunique()} foods, {len(d)} rows of summary values")
    return d

# ══════════════════════════════════════════════════════════
#  Summary tables compiled by hand (01_Raw/*/*_PFAS_curated.csv, produced by the corresponding curate_*.py)
#  e.g. D12 Swedish Market Basket 2022
# ══════════════════════════════════════════════════════════
def curated_groups():
    fs = sorted(RAW.glob("*/*_PFAS_curated.csv"))
    if not fs:
        return pd.DataFrame()
    d = pd.concat([pd.read_csv(f, encoding="utf-8-sig") for f in fs], ignore_index=True)
    d["compound"] = d["compound"].replace({"FOSA": "FOSA"})
    for ds, x in d.groupby("dataset_id"):
        print(f"  {ds} {x['source'].iloc[0]}: {x['food_name_original'].nunique()} food groups, {len(x)} rows")
    return d

# ══════════════════════════════════════════════════════════
#  Aggregation: sample level → sample-group level
# ══════════════════════════════════════════════════════════
def finalize_samples(s):
    s = s.copy()
    s["compound"] = s["compound_raw"].map(norm_compound)
    # UK gives only linear and branched PFOS: both are added per sample to give total PFOS
    add = []
    for (ds, sid), g in s[s["compound"].isin(["PFOS_linear", "PFOS_branched"])].groupby(["dataset_id", "sample_id"]):
        if set(g["compound"]) == {"PFOS_linear", "PFOS_branched"} and not ((s["dataset_id"] == ds) & (s["sample_id"] == sid) & (s["compound"] == "PFOS")).any():
            r = g.iloc[0].to_dict()
            r.update({"compound_raw": "L-PFOS + br-PFOS", "compound": "PFOS", "LB": g["LB"].sum(), "UB": g["UB"].sum(),
                      "result_type": "VAL" if (g["result_type"] == "VAL").any() else "LOQ",
                      "value_ng_g": g["value_ng_g"].sum(min_count=1), "loq_ng_g": np.nan})
            add.append(r)
    if add:
        s = pd.concat([s, pd.DataFrame(add)], ignore_index=True)
        print(f"  total PFOS from linear + branched: {len(add)} samples")
    s["MB"] = (s["LB"] + s["UB"]) / 2
    s["fbs_group"] = [fbs_of(c, n, sp) for c, n, sp in zip(s["food_category"], s["food_name_original"], s["species_common"])]
    why = []
    for _, r in s.iterrows():
        w = [r["exclude_reason"]] if r["exclude_reason"] else []
        if str(r["compound"]).startswith(("UNMATCHED", "SUM")): w.append("Compound not in dictionary/sum value")
        if r["tissue"] == "offal" and r["food_category"] in ("fish", "crustacean", "mollusc", "cephalopod"): w.append("Aquatic animal offal")
        if r["food_category"] == "drinking_water": w.append("Drinking water (not food, analysed separately)")
        if pd.isna(r["UB"]): w.append("Limit of detection missing")
        why.append("; ".join(w))
    s["exclude_reason"] = why
    s["include"] = s["exclude_reason"].eq("")
    return s

GROUP_KEYS = ["dataset_id", "source", "iso3", "country_std", "origin_iso3", "year", "food_category", "fbs_group",
              "food_name_original", "species_common", "tissue", "processing", "sample_source", "sampling_strategy",
              "wild_farmed", "compound"]

def to_groups(s):
    s = s.copy()
    for k in GROUP_KEYS:
        s[k] = s[k].fillna("").astype(str) if k != "year" else s[k]
    s["det"] = s["result_type"].eq("VAL")
    g = s.groupby(GROUP_KEYS + ["include", "exclude_reason"], dropna=False).agg(
        n_samples=("sample_id", "nunique"), n_detected=("det", "sum"),
        value_LB_ng_g=("LB", "mean"), value_MB_ng_g=("MB", "mean"), value_UB_ng_g=("UB", "mean"),
        median_LB_ng_g=("LB", "median"), max_ng_g=("value_ng_g", "max"),
        lod_ng_g=("UB", lambda x: np.nan), source_files=("source_file", lambda x: "; ".join(sorted(set(map(str, x)))[:3]))
    ).reset_index()
    lim = s.assign(lim=s["loq_ng_g"].fillna(s["lod_ng_g"])).groupby(GROUP_KEYS, dropna=False)["lim"].median().reset_index()
    g = g.drop(columns="lod_ng_g").merge(lim.rename(columns={"lim": "lod_ng_g"}), on=GROUP_KEYS, how="left")
    g["detection_freq_pct"] = 100 * g["n_detected"] / g["n_samples"]
    g["year_start"] = g["year_end"] = g["year"]
    g["statistic"] = "mean"
    g["source_detail"] = g["source_files"]
    return g.drop(columns=["year", "source_files"])

OUT_CHECKS = OUT_DIR / "FoodPFAS_official_checks.csv"

def run_checks(s, g):
    """Automatic checks against numbers stated in the raw files/reports."""
    rows = []
    def add(item, expected, observed, note=""):
        ok = (abs(float(expected) - float(observed)) <= 1e-6 * max(1, abs(float(expected)))) if pd.notna(observed) else False
        rows.append({"Check": item, "Report/source": expected, "This dataset": observed, "Consistent": "yes" if ok else "no", "Note": note})
    fda = s[s["dataset_id"] == "D02"]
    for fn, nr, ns, dr, nd_ in getattr(fda_xlsx, "checks", []):
        add(f"FDA {fn} samples (incl. bottled water)", nr, ns, "source header note (Note row); set 5 states 92, but the table matches set 6 (92 foods + 1 bottled water), probably a typo in the source")
        add(f"FDA {fn} samples with detections", dr, nd_, "source header note (Note row)")
    for fn, n, det, note in [("FoodPFAS_D02_FDA_additional.pdf", 81, 60, "source: 81 samples, 60 with at least one PFAS detected")]:
        x = fda[fda["source_file"] == fn]
        add(f"FDA {fn} samples", n, x["sample_id"].nunique(), note)
        add(f"FDA {fn} samples with detections", det, x.loc[x["result_type"] == "VAL", "sample_id"].nunique(), note)
    fz = g[(g["dataset_id"] == "D03") & (g["compound"] == "PFOS")]
    add("FSANZ 27th ATDS foods", 112, len(fz), "report: 112 foods and beverages")
    add("FSANZ 27th ATDS composite samples", 1336, fz["n_samples"].sum(), "report: 1,336 composite samples")
    add("FSANZ foods with PFOS detected", 5, int((fz["value_LB_ng_g"] > 0).sum()), "report: PFOS detected in 5 foods")
    for food, lb in [("Liver or other offal, non-poultry", 0.63), ("Tuna, canned in brine", 0.070), ("Prawns, cooked", 0.018),
                     ("Fish fillets, saltwater", 0.011), ("Eggs, chicken", 0.0069)]:
        v = fz.loc[fz["food_name_original"] == food, "value_LB_ng_g"]
        add(f"FSANZ PFOS mean LB: {food}", lb, v.iloc[0] if len(v) else np.nan, "report executive summary")
    cf = g[g["dataset_id"] == "D13"]
    if len(cf):
        add("Canada CFIA samples", 1418, cf.loc[cf["compound"] == "PFOS", "n_samples"].sum(), "report Table 1")
        add("Canada CFIA detections", 0, cf["n_detected"].sum(), "report page 5: all < LOD 0.25 ppb")
    nz = g[g["dataset_id"] == "D10"]
    if len(nz):
        add("New Zealand MPI composite samples", 96, nz.loc[nz["compound"] == "PFOS", "n_samples"].sum(), "report section 3.2: 96 composite samples")
        add("New Zealand MPI detections", 1, nz["n_detected"].sum(), "report Table 4: only PFHxA 0.42 µg/kg in beef rump")
    uk = s[s["dataset_id"] == "D04"]
    add("UK FSA samples", 152, uk["sample_id"].nunique(), "unique sampId in the raw csv")
    # EFSA: carp PFOS recomputed with the EFSA 2020 exclusion rules and compared with its Annex A Table A.4 (this category was not revised in the 2024 release)
    ef = s[(s["dataset_id"] == "D01") & (s["compound"] == "PFOS") & (s["food_name_original"] == "Carp (Cyprinus)")
           & ~s["exclude_reason"].fillna("").str.contains("EFSA 2020")]
    add("EFSA carp PFOS samples", 145, len(ef), "EFSA 2020 Annex A Table A.4")
    add("EFSA carp PFOS mean LB", 14.117862, round(ef["LB"].mean(), 6), "EFSA 2020 Annex A Table A.4")
    add("EFSA carp PFOS mean UB", 14.214552, round(ef["UB"].mean(), 6), "EFSA 2020 Annex A Table A.4")
    add("records with LB > UB", 0, int((s["LB"] > s["UB"] + 1e-12).sum()))
    add("negative values", 0, int(((s["LB"] < 0) | (s["UB"] < 0)).sum()))
    c = pd.DataFrame(rows)
    c.to_csv(OUT_CHECKS, index=False, encoding="utf-8-sig")
    print(f"  {len(c)} automatic checks, {int((c['Consistent'] == 'no').sum())} inconsistent → {OUT_CHECKS.name}")
    return c

def main():
    print("=" * 65); print("  Step 4 - official data → unified format"); print("=" * 65)
    parts = [efsa(), uk_fsa(), fda(), fda_xlsx()]
    s = pd.concat([p for p in parts if len(p)], ignore_index=True)
    s = finalize_samples(s)
    g = to_groups(s)
    fz = fsanz_groups()
    if len(fz):
        fz["fbs_group"] = [fbs_of(c, n) for c, n in zip(fz["food_category"], fz["food_name_original"])]
        fz["exclude_reason"] = np.where(fz["food_category"].eq("drinking_water"), "Drinking water (not food, analysed separately)",
                                np.where(fz["value_UB_ng_g"].isna(), "Non-detect without reported limit of detection (LB only)", ""))
        fz["include"] = fz["exclude_reason"].eq("")
        g = pd.concat([g, fz], ignore_index=True)
    cu = curated_groups()
    if len(cu):
        if "fbs_group" not in cu: cu["fbs_group"] = ""
        cu["fbs_group"] = [f if isinstance(f, str) and f else fbs_of(c, n)
                           for f, c, n in zip(cu["fbs_group"].fillna(""), cu["food_category"], cu["food_name_original"])]
        cu["exclude_reason"] = np.where(cu["food_category"].eq("drinking_water"), "Drinking water (not food, analysed separately)", "")
        cu["include"] = cu["exclude_reason"].eq("")
        g = pd.concat([g, cu], ignore_index=True)
    info = CMP.set_index("std_name")
    g["compound_class"] = g["compound"].map(info["class"])
    g["is_efsa4"] = g["compound"].isin(EFSA4)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    s[SAMPLE_COLS + ["fbs_group", "MB"]].to_csv(OUT_SAMPLES, index=False, encoding="utf-8-sig")
    g.to_csv(OUT_GROUPS, index=False, encoding="utf-8-sig")
    run_checks(s, g)
    print(f"\n  sample level {len(s)} rows → {OUT_SAMPLES.name}")
    print(f"  sample-group level {len(g)} rows ({int(g['include'].sum())} included) → {OUT_GROUPS.name}")
    print(g.groupby("dataset_id").agg(rows=("compound", "size"), countries=("iso3", "nunique"),
                                      foods=("food_name_original", "nunique")).to_string())
    um = s[s["compound"].str.startswith("UNMATCHED")]["compound_raw"].value_counts()
    if len(um):
        print("  compound names not in dictionary:", um.to_dict())
    print("  next: python 02_Analysis_Code/lit_extraction/step5_master.py")

if __name__ == "__main__":
    main()
