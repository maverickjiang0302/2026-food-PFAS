#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 3 - aggregate, standardize units and compound names, group fish by FAO food balance sheet items, and flag data to be checked
====================================================================================
Input:   01_Data/03_Literature/extraction/papers_lit/*/ai_records.json   (output of step2)
       02_Analysis_Code/lit_extraction/species_fbs_map.csv           (optional: species → FBS group added by hand)
Output:  01_Data/02_Processed/FoodPFAS_literature_extracted.xlsx
       01_Data/02_Processed/FoodPFAS_literature_extracted_long.csv
       02_Analysis_Code/lit_extraction/species_unmatched.csv         (species not grouped automatically; fill in and copy to species_fbs_map.csv)

Inclusion rules for the main analysis (include_main = True requires all of):
  value verified in the source text; not apparently a value cited from another study; edible part (fish organs such as liver and kidney excluded);
  not a contaminated site or experimental study; wet weight (or as consumed); convertible unit; statistic is mean/median/geometric mean/single-sample value

Usage:  python 02_Analysis_Code/lit_extraction/step3_clean.py
Requires: pip install pandas openpyxl
"""

import re, csv, json
from pathlib import Path
import pandas as pd

PROJECT_ROOT = Path(__file__).absolute().parents[2]
PAPERS_DIR   = PROJECT_ROOT / "01_Data" / "03_Literature" / "extraction" / "papers_lit"
OUT_DIR      = PROJECT_ROOT / "01_Data" / "02_Processed"
OUT_XLSX     = OUT_DIR / "FoodPFAS_literature_extracted.xlsx"
OUT_CSV      = OUT_DIR / "FoodPFAS_literature_extracted_long.csv"
CODE_DIR     = Path(__file__).absolute().parent
SPECIES_MAP  = CODE_DIR / "species_fbs_map.csv"
UNMATCHED    = CODE_DIR / "species_unmatched.csv"

# ══════════════════════════════════════════════════════════
#  1. Standardize compound names
# ══════════════════════════════════════════════════════════
COMPOUND_DICT = CODE_DIR / "pfas_compound_dictionary.csv"     # standard PFAS names (aliases can be added)
COUNTRY_DICT  = CODE_DIR / "country_dictionary.csv"           # country name → ISO3 + FAO name
COMPOUND_UNMATCHED = CODE_DIR / "compound_unmatched.csv"
COUNTRY_UNMATCHED  = CODE_DIR / "country_unmatched.csv"

def _ckey(x):
    """Key for matching: upper case, without spaces, hyphens, underscores and units in parentheses"""
    u = str(x or "").strip().upper().replace("–", "-").replace("−", "-").replace("Σ", "∑")
    u = re.sub(r"\s*\((NG|PG|µG|UG|MG)[^)]*\)$", "", u)
    return re.sub(r"[\s\-_.,]", "", u)

CMP = pd.read_csv(COMPOUND_DICT, encoding="utf-8-sig", dtype=str).fillna("")
CMP["efsa4"] = CMP["efsa4"] == "1"; CMP["order"] = CMP["order"].astype(float)
ALIAS = {}
for _, r in CMP.iterrows():
    for a in [r["std_name"], r["full_name"]] + [x for x in r["aliases"].split(";") if x.strip()]:
        if str(a).strip():
            ALIAS[_ckey(a)] = r["std_name"]
EFSA4 = set(CMP.loc[CMP["efsa4"], "std_name"])

DIPAP = re.compile(r"^(\d+):2/(\d+):2(?:-?di-?PAPs?)?$", re.I)
SUM_RX = re.compile(r"[∑Σ]|\bSUM\b|TOTAL|^\s*(LB|UB|MB)\b|\d+\s*PFAS|PFASS?\b|PFCAS\b|PFSAS\b|PRECURSORS|EMERGING|"
                    r"^\s*(EFSA|EU)[- ]?4|C\d+\s*-\s*C\d+", re.I)

def _variants(s):
    """Clean-ups of names as written: footnote letters, spaces instead of colons, 0 instead of O, L-/lin- prefixes (other than PFOS/PFOA/PFHxS)"""
    s = s.strip().replace("–", "-").replace("−", "-")
    out = [s]
    t = re.sub(r"\s*\((?:minor|major)[^)]*\)", "", s, flags=re.I)                      # (minor component F-53B)
    t = re.sub(r"(?<=[A-Za-z\)])(?:,?[a-d](?:,[a-d])*)$", "", t) if not re.search(r"(DA|SA|IA|EA|PA|NA|BA|HxA|OA|UA)$", t) else t
    out.append(t)
    for x in list(out):
        if re.search(r"[a-d]$", x) and len(x) > 4:
            out.append(re.sub(r",?[a-d](?:,[a-d])*$", "", x))                              # PFTrDAa → PFTrDA, PFBAc → PFBA
    for x in list(out):
        out.append(re.sub(r"^(\d+)\s+(\d+)\s*", r"\1:\2 ", x))                          # "10 2FTS" → "10:2 FTS"
        out.append(re.sub(r"PF3?0", lambda m: m.group(0).replace("0", "O"), x))           # 9Cl-PF30NS → 9Cl-PF3ONS
    for x in list(out):
        m = re.match(r"^(?:L|lin|n)-(.+)$", x)
        if m and _ckey(m.group(1)) not in ("PFOS", "PFOA", "PFHXS"):
            out.append(m.group(1))                                                       # L-PFBS → PFBS
        m = re.match(r"^(?:Na|K|NH4)(.+)$", x)
        if m: out.append(m.group(1))                                                     # NaDONA → DONA
    return out

QA_RX = re.compile(r"^\s*(\[?13C\d*\]?[\s-]|M\d*-|MPF|d\d+-|D\d+-|\(13C)", re.I)       # isotope-labelled internal standards
NON_PFAS_RX = re.compile(r"^\s*(LAS|Pb|Cd|Hg|As|PCDD|PCB|PBDE|TCB|TCEP|TCIPP|TPHP|benzothiazole|diphenylguanidine|EIS|N/?A|"
                         r"none|nan|-)\b", re.I)
GROUP_RX = re.compile(r"^\s*(PFCAs?|PFSAs?|PFAAs|FTSs|PAPs|PFECAs|PFESAs|PFPAs|PFPiAs|FASAs|Others?|PFAS_(Max|Min)|SumPF\w*|"
                      r"C\d+\s*[–-]\s*C\d+[- ]?\w*|short-chain \w+|long-chain \w+|legacy \w+|emerging \w+)\s*$", re.I)

def norm_compound(c):
    s = str(c or "").strip()
    if QA_RX.match(s):
        return "QA: " + s
    if NON_PFAS_RX.match(s):
        return "NON_PFAS: " + s
    if GROUP_RX.match(s):
        return "SUM: " + s
    s = re.sub(r"^\*+", "", s)                                   # *10H-PFDA (3304)
    s0 = s
    s = re.sub(r"\s*\((?:\d+|[A-Za-z][\w ,+-]*)\)\s*$", "", s) or s0   # PFBS (NonaFBS) / EtFOSA (Sulfluramide) / … (3304)
    m = DIPAP.match(s.replace(" ", ""))
    if m:
        a, b = m.groups()
        s = f"{a}:2 diPAP" if a == b else f"{a}:2/{b}:2 diPAP"
    for v in _variants(s):
        k = _ckey(v)
        if k in ALIAS:
            return ALIAS[k]
    for v in (s0, s):
        m = re.match(r"^\(?(\d(?:\+\d)?)\)?m-?(PFOS|PFOA|PFHxS)$|^(iso|tb|m2)-(PFOS|PFOA|PFHxS)$", v.replace(" ", ""), re.I)
        if m:
            base = (m.group(2) or m.group(4)).upper().replace("PFHXS", "PFHxS")
            return f"{base}_br_isomer"                             # single branched isomer (1m-, 4m-, iso-, …)
        m = re.match(r"^(PFOS|PFOA|PFHxS)[- ]?B$", v, re.I)
        if m:
            return {"PFOS": "PFOS_branched", "PFOA": "PFOA_branched", "PFHXS": "PFHxS_branched"}[m.group(1).upper()]
        if re.match(r"^T-?PFOS|^TPFOS", v, re.I):
            return "PFOS"
    if SUM_RX.search(s):
        return "SUM: " + s
    return "UNMATCHED: " + s

CTY = pd.read_csv(COUNTRY_DICT, encoding="utf-8-sig", dtype=str).fillna("")
CTY_ALIAS = {}
for _, r in CTY.iterrows():
    for a in [r["iso3"], r["country_std"]] + [x for x in r["aliases"].split(";") if x.strip()]:
        CTY_ALIAS[a.strip().lower()] = (r["iso3"], r["country_std"])

def norm_country(c):
    """Return (iso3, standard country name); several countries → ('MULTI', original); not recognized → ('', original)"""
    s = str(c or "").strip()
    if not s or s.lower() in ("none", "nan", "unknown"):
        return "", ""
    if s.lower() in CTY_ALIAS:
        return CTY_ALIAS[s.lower()]
    parts = [x.strip() for x in re.split(r",|;|/| and |&", s) if x.strip()]
    hits = {CTY_ALIAS[x.lower()] for x in parts if x.lower() in CTY_ALIAS}
    if len(parts) > 1 and hits:
        return ("MULTI", s) if len(hits) > 1 else hits.pop()
    for k, v in CTY_ALIAS.items():                       # e.g. "Shanghai, China"
        if len(k) > 3 and re.search(r"\b" + re.escape(k) + r"\b", s.lower()):
            return v
    return "", s

def parse_years(y, y0=None, y1=None):
    ys = [int(x) for x in re.findall(r"(?<!\d)(19[5-9]\d|20[0-3]\d)(?!\d)", str(y or ""))]
    if ys:
        return min(ys), max(ys)
    a = int(y0) if str(y0 or "").isdigit() else None
    b = int(y1) if str(y1 or "").isdigit() else a
    return a, b

# ══════════════════════════════════════════════════════════
#  2. Unit conversion → ng/g wet weight (liquids ng/mL ≈ ng/g)
# ══════════════════════════════════════════════════════════
def unit_factor(unit):
    """Return (conversion factor → ng/g, liquid or not, weight basis read from the unit ww/dw/lw/None)"""
    u = str(unit or "").lower().replace("μ", "µ").replace("ug", "µg").replace("·", "/").replace(" ", "")
    u = re.sub(r"g[-−–]1", "/g", u); u = re.sub(r"kg[-−–]1", "/kg", u)
    u = re.sub(r"m?l[-−–]1", lambda m: "/" + m.group(0)[:-2], u)
    basis = "dw" if re.search(r"dw|dry", u) else ("lw" if re.search(r"lw|lipid", u) else
            ("ww" if re.search(r"ww|wet|fw|fresh", u) else None))
    table = [(r"pg/kg", 1e-6, False), (r"ng/kg", 1e-3, False), (r"pg/g", 1e-3, False), (r"µg/kg", 1, False),
             (r"mg/kg", 1e3, False), (r"ng/g", 1, False), (r"µg/g", 1e3, False),
             (r"pg/ml", 1e-3, True), (r"ng/ml", 1, True), (r"µg/l", 1, True), (r"ng/l", 1e-3, True), (r"pg/l", 1e-6, True),
             (r"ppt", 1e-3, False), (r"ppb", 1, False), (r"ppm", 1e3, False)]
    for pat, f, liq in table:
        if pat in u:
            return f, liq, basis
    return None, False, basis

# ══════════════════════════════════════════════════════════
#  3. Fish and other aquatic products → FAO food balance sheet (FBS) groups
#     Based on ISSCAAP: freshwater and diadromous fish 11-25; demersal fish 31-34; pelagic fish 35-37; other marine fish 38-39;
#     crustaceans 41-47; molluscs 51-56, 58; cephalopods 57; other aquatic animals 7x
# ══════════════════════════════════════════════════════════
FBS_RULES = [
 ("Cephalopods",            r"squid|octopus|cuttlefish|loligo|todarodes|illex|sepia|octopus"),
 ("Crustaceans",            r"shrimp|prawn|crab|lobster|crayfish|crawfish|krill|langoustine|scampi|penaeus|litopenaeus|"
                            r"pandalus|crangon|callinectes|cancer pagurus|homarus|nephrops|procambarus|eriocheir|portunus|scylla"),
 ("Molluscs, Other",        r"mussel|oyster|clam|scallop|cockle|abalone|whelk|periwinkle|winkle|conch|snail|bivalve|razor|"
                            r"mytilus|crassostrea|ostrea|magallana|ruditapes|venerupis|mercenaria|pecten|cerastoderma|haliotis|perna"),
 ("Aquatic Animals, Others",r"sea cucumber|sea urchin|jellyfish|frog|turtle|holothur"),
 ("Aquatic Plants",         r"seaweed|kelp|nori|laver|wakame|algae|porphyra|laminaria|undaria"),
 ("Marine Fish, Other",     r"isurus|mako|alopias|thresher|telatrygon|stingray|shark|selachoidei|\brays?\b|skates?|dogfish|chimaera|squalus|raja|rajidae|prionace"),
 ("Pelagic Fish",           r"konosirus|gizzard shad|thryssa|alepes|\bscad\b|megalaspis|selaroides|trachinotus|pompano|seriola|amberjack|"
                            r"sphyraen|barracuda|chirocentrus|wolf herring|coilia|pelagic fish|"
                            r"herring|sardine|pilchard|anchov|sprat|mackerel|tuna|bonito|skipjack|albacore|swordfish|marlin|"
                            r"sailfish|\bjack\b|scad|horse mackerel|trevally|saury|mahi|dolphinfish|garfish|needlefish|menhaden|"
                            r"clupea|sardina|sardinops|engraulis|sprattus|scomber|thunnus|katsuwonus|euthynnus|sarda|xiphias|"
                            r"trachurus|decapterus|caranx|cololabis|coryphaena|scomberomorus|rastrelliger|belone|brevoortia|pomatomus|bluefish"),
 ("Demersal Fish",          r"pisodonophis|snake eel|trisopterus|\bpout\b|cynoglossus|tonguefish|platic?hthys|platichtys|flatfish|pseudorhombus|pennahia|johnius|"
                            r"croaker|evynnis|parargyrops|pagrosomus|pagrus|seabream|sea bream|rhabdosargus|branchiostegus|tilefish|"
                            r"grammoplites|leiognathus|nuchequula|ponyfish|parachaeturichthys|synechogobius|trypauchen|zoarces|eelpout|"
                            r"coryphaenoides|grenadier|hoplostethus|orange roughy|aphanopus|scabbard|scorpaena|scorpionfish|helicolenus|"
                            r"priacanthus|bigeye|sillago|\barius\b|harpadon|bombay duck|anoplopoma|sablefish|cephalopholis|oplegnathus|"
                            r"beakfish|\bboops\b|bogue|spicara|picarel|leiostomus|trematomus|chionodraco|european bass|demersal fish|"
                            r"\bcod\b|haddock|hake|pollock|pollack|saithe|coley|whiting|plaice|\bsole\b|flounder|halibut|turbot|"
                            r"\bdab\b|brill|\bling\b|tusk|monkfish|anglerfish|lophiiformes|grouper|snapper|sea ?bream|seabream|porgy|sea ?bass|bass \(marone\)|"
                            r"seabass|croaker|redfish|ocean perch|rockfish|wolffish|lingcod|tilefish|mullet|red mullet|gurnard|"
                            r"john dory|weever|conger|hairtail|cutlassfish|scabbardfish|pomfret|drum|weakfish|grunt|emperor|"
                            r"gadus|melanogrammus|merluccius|theragra|gadus chalcogrammus|pollachius|merlangius|pleuronectes|solea|"
                            r"platichthys|hippoglossus|scophthalmus|limanda|molva|brosme|lophius|epinephelus|lutjanus|sparus|pagrus|"
                            r"dentex|diplodus|pagellus|dicentrarchus|micropogonias|larimichthys|pseudosciaena|sebastes|anarhichas|"
                            r"mugil|mullus|trigla|zeus|trichiurus|pampus|lethrinus|argyrosomus|nibea|collichthys|flathead|platycephalus|"
                           r"silver-?biddy|mojarra|gerres|threadfin bream|nemipterus|lizardfish|saurida|goatfish|upeneus"),
 ("Marine Fish, Other",     r"bonefish|albula|rabbitfish|spinefoot|siganus|marine fish|sea fish|saltwater fish"),
 ("Freshwater Fish",        r"ambloplites|rock bass|moxostoma|redhorse|ameiurus|bullhead|culter|pseudohemiculter|labeo|alburnus|"
                            r"\bbleak\b|pseudorasbora|moroko|amphilophus|cirrhinus|mrigala|neosalanx|icefish|alewife|bloater|coregonus|"
                            r"protopterus|lungfish|auchenoglanis|large ?mouth bass|largemouth|goldfish|goldish|\bswai\b|\btoman\b|channa|"
                            r"sperata|nile puff|elephant fish|ambassis|australian bass|ochetobibus|great lakes fish|river fish|sucker|"
                            r"carp|tilapia|catfish|pangasius|basa|salmon|trout|\bchar\b|\beels?\b|apodes|barbel|babel|barbus|pike|perch|walleye|zander|"
                            r"pikeperch|bream|roach|whitefish|vendace|sturgeon|\bshad\b|crucian|snakehead|mandarin fish|tench|"
                            r"burbot|grayling|sucker|bluegill|crappie|sunfish|\bgar\b|loach|barramundi|smelt|ide\b|chub|"
                            r"largemouth|smallmouth|striped bass|white bass|rainbow|arctic char|"
                            r"cyprinus|carassius|ctenopharyngodon|hypophthalmichthys|aristichthys|oreochromis|tilapia|ictalurus|"
                            r"pangasianodon|pangasius|clarias|silurus|salmo\b|oncorhynchus|salvelinus|anguilla|esox|perca|sander|"
                            r"abramis|rutilus|coregonus|micropterus|lepomis|pomoxis|channa|siniperca|megalobrama|acipenser|alosa|"
                            r"lates|catostomus|leuciscus|squalius|thymallus|lota|tinca|morone|osmerus|misgurnus|parabramis|"
                            r"mylopharyngodon|pelteobagrus|tachysurus|oreochrom|sarotherodon|coptodon|tilapia|freshwater fish"),
]
FBS_RE = [(g, re.compile(p, re.I)) for g, p in FBS_RULES]
FBS_ITEM = {"beef": "Bovine Meat", "pork": "Pigmeat", "poultry_meat": "Poultry Meat", "lamb_mutton": "Mutton & Goat Meat",
            "other_meat": "Meat, Other", "processed_meat": "Meat, Other (processed)", "offal": "Offals, Edible", "egg": "Eggs",
            "milk": "Milk - Excluding Butter", "dairy_product": "Milk - Excluding Butter", "rice": "Rice and products",
            "root_tuber": "Starchy Roots", "legume": "Pulses", "fruit": "Fruits - Excluding Wine", "nut_seed": "Treenuts",
            "vegetable": "Vegetables", "oil_fat": "Vegetable Oils / Animal fats", "sugar_confectionery": "Sugar & Sweeteners",
            "seaweed": "Aquatic Plants", "crustacean": "Crustaceans", "mollusc": "Molluscs, Other", "cephalopod": "Cephalopods"}
AQUATIC = {"fish", "crustacean", "mollusc", "cephalopod", "seaweed", "supplement_fish_oil"}

def load_species_map():
    m = {}
    if SPECIES_MAP.exists():
        for r in csv.DictReader(open(SPECIES_MAP, encoding="utf-8-sig")):
            if r.get("species_key") and r.get("fbs_group"):
                m[r["species_key"].strip().lower()] = r["fbs_group"].strip()
    return m

ARCTIC_FOOD_ISO = {"GRL", "CAN", "FRO", "ISL", "USA", "RUS", "NOR"}
AQ_MAMMAL = re.compile(r"whale|beluga|narwhal|\bseals?\b|walrus|pusa hispida|erignathus|delphinapterus|monodon|balaena", re.I)

def is_aquatic_mammal_food(r):
    """Traditional Arctic Indigenous foods: muscle/meat of whales, seals, etc. (organs excluded; European stranding/ecological monitoring samples excluded)"""
    txt = f"{r['food_name_original']} {r['species_common']} {r['species_latin']}"
    return bool(AQ_MAMMAL.search(txt)) and str(r.get("iso3", "")) in ARCTIC_FOOD_ISO \
        and str(r["tissue"]).strip().lower() not in ORGANS and not re.search(r"liver|kidney|blood|brain", txt, re.I)

def fbs_group(row, manual):
    cat = row["food_category"]
    if AQ_MAMMAL.search(f"{row['food_name_original']} {row['species_common']} {row['species_latin']}"):
        return "Meat, Aquatic Mammals"
    if cat == "supplement_fish_oil":
        return "Fish, Liver Oil" if "liver" in str(row["food_name_original"]).lower() else "Fish, Body Oil"
    if cat not in AQUATIC and cat != "other":
        if cat == "cereal_grain":
            n = str(row["food_name_original"]).lower()
            for k, item in [("rice", "Rice and products"), ("wheat", "Wheat and products"), ("bread", "Wheat and products"),
                            ("noodle", "Wheat and products"), ("pasta", "Wheat and products"), ("maize", "Maize and products"),
                            ("corn", "Maize and products"), ("popcorn", "Maize and products"), ("oat", "Oats"),
                            ("rye", "Rye and products"), ("barley", "Barley and products"), ("sorghum", "Sorghum and products"),
                            ("millet", "Millet and products")]:
                if re.search(r"\b" + k, n):
                    return item
            return "Cereals - Excluding Beer"
        if cat == "dairy_product" and re.match(r"^\s*butter\b", str(row["food_name_original"]), re.I):
            return "Butter, Ghee"
        if cat == "other_beverage":
            n = str(row["food_name_original"]).lower()
            return "Beer" if "beer" in n else ("Wine" if "wine" in n else "")
        if cat == "tea_coffee":
            return "Coffee and products" if "coffee" in str(row["food_name_original"]).lower() else "Tea (including mate)"
        return FBS_ITEM.get(cat, "")
    key = " ".join(str(x) for x in [row["species_latin"], row["species_common"], row["food_name_original"]] if x and str(x) != "None")
    for k in [str(row["species_latin"] or "").lower(), str(row["species_common"] or "").lower(), str(row["food_name_original"] or "").lower()]:
        if k and k in manual:
            return manual[k]
    for g, rx in FBS_RE:
        if rx.search(key):
            return g
    if re.match(r"^\s*(fish|seafood|fish products?|fish and seafood|mixed fish|fish dishes?|lean fish|fatty fish|oily fish|"
                r"white fish|aquatic (food|products?|organisms?|animals?)|(all )?studied species|all (fish|species|aquatic|marine)|"
                r"whole[- ]fish|wild fish|farmed fish|finfish|fishes|osteichthyes|marine organisms|fishery (organisms|products)|"
                r"smoked fish|sport fish|(carnivorous|herbivorous|omnivorous|filter-feeding|predator) fish|pooled fish|"
                r"muscle fillet|biological muscle|weser|canned, smoked|\bbass\b|eilishaeformis)\b",
                f"{row['food_name_original'] or ''} {row.get('species_common') or ''}", re.I):
        return "Fish, Seafood (mixed)"
    return FBS_ITEM.get(cat, "") if cat in ("crustacean", "mollusc", "cephalopod", "seaweed") else ""

# ══════════════════════════════════════════════════════════
#  4. Read + expand
# ══════════════════════════════════════════════════════════
MAIN_STATS = {"mean", "median", "geomean", "single_value"}
# Typical moisture contents (%) used when the source gives none, from common food composition tables; used only for food categories with stable moisture
USE_DEFAULT_MOISTURE = True
DEFAULT_MOISTURE = {"fish": 78, "crustacean": 78, "mollusc": 82, "cephalopod": 80,
                    "cereal_grain": 12, "rice": 12, "legume": 12, "root_tuber": 79, "vegetable": 90}
def default_moisture(cat, tissue):
    t = str(tissue).strip().lower()
    if cat == "fish" and t in ("roe", "eggs", "ova"): return 70
    if cat == "fish" and t in ("whole_body", "whole body"): return 75
    if cat in ("fish", "crustacean", "mollusc", "cephalopod") and t in ORGANS: return None
    return DEFAULT_MOISTURE.get(cat)
STAT_ALIAS = {"average": "mean", "arithmetic mean": "mean", "avg": "mean", "am": "mean", "gm": "geomean",
              "geometric mean": "geomean", "geometric_mean": "geomean", "p50": "median", "50th percentile": "median"}
NON_FOOD = re.compile(r"\b(whole plants?|straw|stover|silage|forage|hay|fodder|feed|shoots? and roots?)\b", re.I)
ORGANS = {"liver", "kidney", "other_organ", "skin", "blood", "plasma", "serum", "bile", "gill", "gills", "brain", "gonad",
          "gonads", "intestine", "stomach", "heart", "spleen", "eggs", "ova", "carcass", "bone", "fin", "fins", "scale"}
NON_HUMAN_FOOD = re.compile(r"porpoise|phocoena|\bseals?\b|phoca\b|halichoerus|dolphin|whale|otter|\bsterna\b|\btern\b|gull|cormorant|"
                            r"\bbirds?\b|guillemot|uria aalge|eagle|haliaeetus|seabird|arenicola|polychaete|lugworm|zooplankton|phytoplankton|plankton|\bbiotas?\b|"
                            r"myctophum|lampanyctus|notoscopelus|electrona|gymnoscopelus|arctozenus|notolepis|argyropelecus|chauliodus|"
                            r"stomias|serrivomer|xenodermichthys|searsia|lanternfish|forage fish|prey fish|fundulus|killifish|"
                            r"fathead|pimephales|minnow|stickleback|culaea|sculpin|cottus|myoxocephalus|round gob|neogobius|"
                            r"pomatoschistus|\bgobius\b|carcinus maenas|scrobicularia", re.I)

def num(x):
    try:
        return float(x)
    except Exception:
        return None

# AI-read figure values (step2b) are unreliable: ranges from the text taken as figure values, wrong units (pg/g read as ng/g), misread stacked bars.
# AI-read figure values therefore never enter the main analysis and are used only to list "figures worth reading by hand".
# Figure values read by hand (WebPlotDigitizer, etc.) are entered in figure_manual_values.csv and enter the main analysis as regular data.
USE_AI_FIGURE_VALUES = False
FIGURE_MANUAL = CODE_DIR / "figure_manual_values.csv"
SUMROW_RX = re.compile(r"^\s*(average|mean|median|min(imum)?|max(imum)?|sd|s\.d\.|std|total|sum|range|geomean|count)\s*$", re.I)
MANUAL_EXCL  = CODE_DIR / "manual_exclusions.csv"     # records excluded after manual checking: paper_id, source_label (optional), food_name (optional), reason

def load_manual_excl():
    if not MANUAL_EXCL.exists():
        with open(MANUAL_EXCL, "w", newline="", encoding="utf-8-sig") as f:
            csv.writer(f).writerow(["paper_id", "source_label", "food_name", "reason"])
        return []
    return [r for r in csv.DictReader(open(MANUAL_EXCL, encoding="utf-8-sig")) if r.get("paper_id")]

def manual_excl_reason(r, rules):
    for x in rules:
        if str(r["paper_id"]) != x["paper_id"].strip(): continue
        if x.get("source_label") and x["source_label"].strip().lower() not in str(r.get("source_label", "")).lower(): continue
        if x.get("food_name") and x["food_name"].strip().lower() != str(r["food_name_original"]).strip().lower(): continue
        return "Manual exclusion: " + (x.get("reason") or "").strip()
    return ""
FIGURE_TODO = OUT_DIR / "figures_to_digitize.csv"
MANUAL_COLS = ["paper_id", "figure_label", "page", "food_name_original", "food_category", "species_common", "species_latin",
               "tissue", "wild_farmed", "sample_source", "processing", "country", "region", "location", "sampling_year",
               "n_samples", "unit", "weight_basis", "compound", "statistic", "value", "note"]

def manual_samples():
    """Read figure values read by hand; if the file is missing, create an empty template with an example row"""
    if not FIGURE_MANUAL.exists():
        pd.DataFrame(columns=MANUAL_COLS).to_csv(FIGURE_MANUAL, index=False, encoding="utf-8-sig")
        return {}
    m = pd.read_csv(FIGURE_MANUAL, dtype=str, encoding="utf-8-sig").fillna("")
    m = m[m["paper_id"].str.strip().ne("") & m["value"].str.strip().ne("")]
    out = {}
    for (pid, fig, food, sp, tis, cty, reg, yr, unit), g in m.groupby(
            ["paper_id", "figure_label", "food_name_original", "species_latin", "tissue", "country", "region", "sampling_year", "unit"]):
        r0 = g.iloc[0]
        out.setdefault(pid, []).append({
            "block": f"FIG-MANUAL|{fig}", "source_label": fig, "from_figure": True, "manual": True,
            "food_name_original": food, "food_category": r0["food_category"] or "other", "species_common": r0["species_common"] or None,
            "species_latin": sp or None, "tissue": tis or "unknown", "wild_farmed": r0["wild_farmed"] or "unknown",
            "sample_source": r0["sample_source"] or "unknown", "processing": r0["processing"] or "unknown",
            "country": cty or None, "region": reg or None, "location": r0["location"] or None, "sampling_year": yr or None,
            "n_samples": int(float(r0["n_samples"])) if r0["n_samples"].strip() else None, "unit": unit,
            "weight_basis": r0["weight_basis"] or "unknown", "evidence": f"read by hand {fig} p{r0['page']}", "evidence_found": True,
            "values": [{"compound": x["compound"], "statistic": x["statistic"] or "mean", "value": float(x["value"]),
                        "value_text": x["value"], "verified": True, "check": "read by hand from figure", "read_type": "manual"} for _, x in g.iterrows()]})
    return out

def load_rows():
    rows, papers, limits = [], [], []
    manual = manual_samples()
    for f in sorted(PAPERS_DIR.glob("*/ai_records.json")):
        r = json.loads(f.read_text(encoding="utf-8"))
        p = r.get("paper") or {}
        blocks = {b["id"]: b for b in r.get("blocks", [])}
        papers.append({"paper_id": r["paper_id"], "doi": r.get("doi"), "title": r.get("title"), "pub_year": r.get("year"),
                       "screen_category": r.get("screen_category"), "model": r.get("model"),
                       "study_country": p.get("study_country"), "study_type": p.get("study_type"),
                       "sampling_year_start": p.get("sampling_year_start"), "sampling_year_end": p.get("sampling_year_end"),
                       "has_food_data": p.get("contains_food_concentration_data"), "n_sample_groups": len(r.get("samples", []))})
        for L in r.get("limits", []) or []:
            limits.append({"paper_id": r["paper_id"], **L, "compound_std": norm_compound(L.get("compound"))})
        figs = f.parent / "figures_records.json"
        fig_samples = json.loads(figs.read_text(encoding="utf-8")).get("samples", []) if figs.exists() else []
        for s in r.get("samples", []) + fig_samples + manual.get(r["paper_id"], []):
            b = blocks.get(s.get("block"), {"file": str(s.get("block", "")).split("|")[1] if s.get("from_figure") else "main text"})
            for v in s.get("values", []) or []:
                rows.append({
                    "paper_id": r["paper_id"], "doi": r.get("doi"), "pub_year": r.get("year"),
                    "study_type": p.get("study_type"),
                    "paper_year_start": p.get("sampling_year_start"), "paper_year_end": p.get("sampling_year_end"),
                    "paper_country": p.get("study_country"), "block": s.get("block"), "block_file": b.get("file", "main text"),
                    "source_label": s.get("source_label"), "from_mapping": bool(s.get("from_mapping")),
                    "evidence": s.get("evidence"), "food_name_original": s.get("food_name_original"),
                    "food_category": s.get("food_category") or "other", "species_common": s.get("species_common"),
                    "species_latin": s.get("species_latin"), "tissue": s.get("tissue"), "wild_farmed": s.get("wild_farmed"),
                    "habitat": s.get("habitat"), "sample_source": s.get("sample_source"), "processing": s.get("processing"),
                    "weight_basis": s.get("weight_basis"), "moisture_pct": s.get("moisture_pct"), "country": s.get("country") or p.get("study_country"),
                    "region": s.get("region"), "location": s.get("location"),
                    "origin_country": s.get("origin_country"), "product_detail": s.get("product_detail"),
                    "sampling_year": s.get("sampling_year"), "n_samples": s.get("n_samples"),
                    "compound_raw": v.get("compound"), "statistic": STAT_ALIAS.get(str(v.get("statistic") or "").strip().lower(), v.get("statistic")), "value_raw": v.get("value"),
                    "value_text": v.get("value_text"), "unit_raw": s.get("unit"), "n_detected": v.get("n_detected"),
                    "detection_freq_pct": v.get("detection_freq_pct"), "verified": bool(v.get("verified")),
                    "check": v.get("check"), "evidence_found": s.get("evidence_found"),
                    "maybe_literature": bool(s.get("maybe_literature")),
                    "data_origin": ("figure_manual" if s.get("manual") else
                                    ("figure_ai_" + ("printed" if v.get("read_type") == "printed_label" else "estimated"))
                                    if s.get("from_figure") else "table/text")})
    return pd.DataFrame(rows), pd.DataFrame(papers), pd.DataFrame(limits)

def clean(df):
    manual = load_species_map()
    df["compound"] = df["compound_raw"].map(norm_compound)
    df["is_efsa4"] = df["compound"].isin(EFSA4)
    info = CMP.set_index("std_name")
    df["compound_class"] = df["compound"].map(info["class"]).fillna(df["compound"].map(lambda c: "sum" if str(c).startswith("SUM") else ""))
    df["n_carbon"] = df["compound"].map(info["n_carbon"])
    df["cas"] = df["compound"].map(info["cas"])
    df["country"] = [c if str(c or "").strip() not in ("", "None", "nan") else pc
                     for c, pc in zip(df["country"], df["paper_country"])]
    cc = df["country"].map(norm_country)
    df["iso3"] = [c[0] for c in cc]; df["country_std"] = [c[1] if c[0] else "" for c in cc]
    df["iso3"] = df["iso3"].replace({"EUR": "MULTI"})                     # EU aggregates are not a single country
    oc = df["origin_country"].map(norm_country)
    df["origin_iso3"] = [c[0] for c in oc]
    yy = [parse_years(a, b, c) for a, b, c in zip(df["sampling_year"], df["paper_year_start"], df["paper_year_end"])]
    df["year_start"] = [a for a, _ in yy]; df["year_end"] = [b for _, b in yy]
    df["year_mid"] = [((a + b) / 2) if a and b else None for a, b in yy]
    conv = df["unit_raw"].map(unit_factor)
    df["unit_factor"] = [c[0] for c in conv]
    df["is_liquid"] = [c[1] for c in conv]
    basis_u = [c[2] for c in conv]
    wb = df["weight_basis"].fillna("unknown")
    df["weight_basis_final"] = [("dry_weight" if b == "dw" else "lipid_weight" if b == "lw" else "wet_weight" if b == "ww" else w)
                                for b, w in zip(basis_u, wb)]
    df["nondetect"] = df["value_raw"].isna() & df["value_text"].notna()
    df["value_ng_g"] = [num(v) * f if num(v) is not None and f is not None else None for v, f in zip(df["value_raw"], df["unit_factor"])]
    nd_num = [num(m.group(0)) if (isinstance(t, str) and (m := re.search(r"\d+(?:\.\d+)?", t))) else None for t in df["value_text"]]
    df["nd_limit_ng_g"] = [x * f if (nd and x is not None and f is not None) else None
                           for nd, x, f in zip(df["nondetect"], nd_num, df["unit_factor"])]
    # Dry weight → wet weight: moisture content from the source if given; otherwise the typical moisture of the food category (DEFAULT_MOISTURE), noted in weight_basis
    moist = [num(m) for m in df.get("moisture_pct", pd.Series([None] * len(df)))]
    own = [(w == "dry_weight") and (m is not None) and (0 < m < 100) for w, m in zip(df["weight_basis_final"], moist)]
    dflt = [default_moisture(c, t) if (w == "dry_weight" and not o and USE_DEFAULT_MOISTURE) else None
            for w, o, c, t in zip(df["weight_basis_final"], own, df["food_category"], df["tissue"])]
    moist = [m if o else d for m, o, d in zip(moist, own, dflt)]
    df["moisture_pct"] = moist
    can = [o or (d is not None) for o, d in zip(own, dflt)]
    df["value_ng_g"] = [v * (1 - m / 100) if c and v is not None else v for v, m, c in zip(df["value_ng_g"], moist, can)]
    df["nd_limit_ng_g"] = [v * (1 - m / 100) if c and v is not None else v for v, m, c in zip(df["nd_limit_ng_g"], moist, can)]
    df["weight_basis_final"] = ["wet_weight (from dw)" if o else ("wet_weight (from dw, default moisture)" if c else w)
                                for w, o, c in zip(df["weight_basis_final"], own, can)]
    df["fbs_group"] = df.apply(lambda r: fbs_group(r, manual), axis=1)

    MEXCL = load_manual_excl()
    reasons = []
    for _, r in df.iterrows():
        why = []
        ai_fig = str(r["data_origin"]).startswith("figure_ai")
        if not r["verified"] and not ai_fig: why.append("Value not verified in the source text")
        if ai_fig and not USE_AI_FIGURE_VALUES: why.append("AI-read figure (unreliable, for reference only, manual reading needed)")
        if r["maybe_literature"]: why.append("Possibly a value cited from another study")
        if r["food_category"] in ("fish", "crustacean", "mollusc", "cephalopod") and str(r["tissue"]).strip().lower() in ORGANS: why.append("Non-edible part (organ)")
        if r["sample_source"] in ("contaminated_site", "experimental"): why.append(f"sample_source={r['sample_source']}")
        if r["study_type"] == "experimental" and r["sample_source"] not in ("retail_market", "total_diet_study"): why.append(f"study_type={r['study_type']}")
        if r["weight_basis_final"] in ("dry_weight", "lipid_weight"): why.append(f"{r['weight_basis_final']} (conversion needed)")
        if pd.isna(r["unit_factor"]): why.append("Unit not recognized")
        if r["statistic"] not in MAIN_STATS: why.append(f"statistic={r['statistic']}")
        if str(r["compound"]).startswith("SUM"): why.append("Sum value (compounds listed individually)")
        if str(r["compound"]).startswith("UNMATCHED"): why.append("Compound name not in dictionary")
        if str(r["compound"]).startswith("QA:"): why.append("Isotope-labelled internal standard (QC, not a sample concentration)")
        if str(r["compound"]).startswith("NON_PFAS"): why.append("Not a PFAS")
        if any(SUMROW_RX.match(str(r.get(c) or "")) for c in ("location", "food_name_original", "region", "species_common")):
            why.append("Summary row of a table (mean/median/min/max/SD, duplicates individual data)")
        mx = manual_excl_reason(r, MEXCL)
        if mx: why.append(mx)
        if NON_HUMAN_FOOD.search(f"{r['food_name_original']} {r['species_common']} {r['species_latin']}") and not is_aquatic_mammal_food(r): why.append("Not human food (marine mammals/birds/plankton/bait fish, etc.)")
        if NON_FOOD.search(f"{r['food_name_original']} {r['product_detail']}"): why.append("Non-edible part (whole plant/straw/feed)")
        if r["iso3"] in ("", "MULTI"): why.append("Country not identified" if r["iso3"] == "" else "Mixture of several countries")
        reasons.append("; ".join(why))
    df["exclude_reason"] = reasons
    df["contaminated"] = (df["sample_source"].astype(str) == "contaminated_site") | \
        df["exclude_reason"].str.contains("Manual exclusion: [^;]*contaminat", regex=True)
    df["include_main"] = df["exclude_reason"] == ""
    # Figure readings that duplicate table/text data of the same paper (same compound and statistic, and same food name or values within 2%) are removed
    fig = df["data_origin"].astype(str).str.startswith("figure_ai")
    if fig.any():
        tab = df[~fig]
        key = lambda x: re.sub(r"\W+", "", str(x).lower())
        tab_food = set(zip(tab["paper_id"], tab["compound"], tab["statistic"], tab["food_name_original"].map(key)))
        tab_vals = {}
        for pid, c, st, v in zip(tab["paper_id"], tab["compound"], tab["statistic"], tab["value_ng_g"]):
            if v is not None and pd.notna(v):
                tab_vals.setdefault((pid, c, st), []).append(v)
        dup = []
        for i, r in df[fig].iterrows():
            same_food = (r["paper_id"], r["compound"], r["statistic"], key(r["food_name_original"])) in tab_food
            v = r["value_ng_g"]
            same_val = v is not None and pd.notna(v) and any(abs(v - t) <= 0.02 * max(abs(t), 1e-9)
                                                             for t in tab_vals.get((r["paper_id"], r["compound"], r["statistic"]), []))
            if same_food or same_val:
                dup.append(i)
        if dup:
            print(f"  removed {len(dup)} figure readings duplicating table values")
            df = df.drop(index=dup).reset_index(drop=True)
    return df

# ══════════════════════════════════════════════════════════
#  5. Write Excel
# ══════════════════════════════════════════════════════════
# Unified format (the same columns for all papers, directly usable for exposure calculations)
COLS = [
    # paper
    "record_id", "paper_id", "doi", "pub_year", "study_type",
    # location
    "iso3", "country_std", "region", "location", "origin_iso3", "country", "origin_country",
    # time
    "year_start", "year_end", "year_mid", "sampling_year",
    # food
    "food_category", "fbs_group", "food_name_original", "product_detail", "species_common", "species_latin",
    "tissue", "wild_farmed", "habitat", "sample_source", "processing", "weight_basis_final", "moisture_pct", "n_samples",
    # PFAS
    "compound", "compound_class", "n_carbon", "cas", "is_efsa4",
    # values
    "statistic", "value_ng_g", "nondetect", "nd_limit_ng_g", "is_liquid", "n_detected", "detection_freq_pct",
    "value_raw", "value_text", "unit_raw", "compound_raw",
    # source and quality control
    "source_label", "block", "block_file", "from_mapping", "data_origin", "evidence", "verified", "check", "maybe_literature",
    "include_main", "exclude_reason", "contaminated"]

GROUP_KEYS = ["paper_id", "iso3", "country_std", "region", "location", "year_start", "year_end", "food_category",
              "fbs_group", "food_name_original", "product_detail", "species_latin", "species_common", "tissue",
              "wild_farmed", "habitat", "sample_source", "processing", "n_samples", "statistic"]

def wide_table(d):
    """One row = one sample group × one statistic; columns = standard PFAS (fixed order, EFSA-4 first), in ng/g wet weight. Non-detects are written as '<LOD value'."""
    if d.empty:
        return pd.DataFrame(columns=GROUP_KEYS)
    d = d.copy()
    d["cellv"] = [v if pd.notna(v) else (f"<{l:g}" if pd.notna(l) else ("ND" if nd else None))
                  for v, l, nd in zip(d["value_ng_g"], d["nd_limit_ng_g"], d["nondetect"])]
    keys = [k for k in GROUP_KEYS if k in d]
    d = d.dropna(subset=["cellv"])
    gid = ["|".join("" if pd.isna(x) else str(x) for x in row) for row in d[keys].itertuples(index=False)]
    d["_gid"] = pd.factorize(pd.Series(gid, index=d.index))[0]
    vals = d.pivot_table(index="_gid", columns="compound", values="cellv", aggfunc="first")
    w = d.drop_duplicates("_gid").set_index("_gid")[keys].join(vals).reset_index(drop=True)
    order = list(CMP.sort_values("order")["std_name"])
    cols = [c for c in order if c in w.columns] + sorted(c for c in w.columns if c not in keys and c not in order)
    return w[keys + cols]

def write_excel(df, papers, limits):
    from openpyxl.styles import Font, PatternFill, Alignment
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.insert(0, "record_id", [f"R{i:06d}" for i in range(1, len(df) + 1)])
    aquatic = df[df["food_category"].isin(AQUATIC) | df["fbs_group"].isin([g for g, _ in FBS_RULES])]
    sp = (aquatic.assign(species_key=aquatic["species_latin"].fillna(aquatic["species_common"]).fillna(aquatic["food_name_original"]))
          .groupby(["species_key", "fbs_group"], dropna=False).agg(n_values=("compound", "size"),
          n_papers=("paper_id", "nunique"), example_food_name=("food_name_original", "first")).reset_index()
          .sort_values(["fbs_group", "n_values"], ascending=[True, False]))
    unm = sp[sp["fbs_group"].fillna("") == ""][["species_key", "example_food_name", "n_values", "n_papers"]].copy()
    unm["fbs_group"] = ""
    unm.to_csv(UNMATCHED, index=False, encoding="utf-8-sig")
    if not SPECIES_MAP.exists():
        pd.DataFrame(columns=["species_key", "fbs_group"]).to_csv(SPECIES_MAP, index=False, encoding="utf-8-sig")

    summ = df.groupby("paper_id").agg(n_values=("compound", "size"), n_verified=("verified", "sum"),
                                      n_main=("include_main", "sum"), foods=("food_category", lambda s: ", ".join(sorted(set(s))))).reset_index()
    papers = papers.merge(summ, on="paper_id", how="left")
    review = df[(~df["verified"]) | df["maybe_literature"] | df["unit_factor"].isna() |
                df["weight_basis_final"].isin(["dry_weight", "lipid_weight"])]
    readme = pd.DataFrame({"Item": [
        "Unified format", "Conc_main", "Wide_main", "Conc_all", "To_check", "Papers", "Fish_species_map", "PFAS_dictionary", "Country_map", "Detection_limits",
        "value_ng_g", "nd_limit_ng_g", "fbs_group", "verified", "include_main / exclude_reason", "Counts"],
        "Description": [
        "Same columns for all papers: location (iso3/country_std/region/location/origin_iso3) · time (year_start/end/mid) · food (food_category/fbs_group/product_detail/species/tissue/wild_farmed/source/processing) · PFAS (standard compound name/class/carbon number/CAS/EFSA-4) · values (ng/g wet weight, non-detects, limits of detection) · source and quality control",
        "Data with include_main = True, directly usable for exposure calculations (one value per row)",
        "Wide version of the same data: one row per sample group × statistic, columns are standard PFAS names (EFSA-4 first), in ng/g wet weight; '<0.01' denotes a non-detect and its limit of detection",
        "All extracted values (one value per row)",
        "Data not verified, possibly cited from other studies, with unrecognized units, or on a dry/lipid weight basis: check against the source",
        "Country, study type, number of values extracted and number verified for each paper",
        "Aquatic species → FAO food balance sheet group; where fbs_group is empty, add it to species_fbs_map.csv and rerun step3",
        "Standard PFAS names, full names, CAS, class and carbon number, with the original spellings found in the papers; add new spellings to the aliases column of pfas_compound_dictionary.csv",
        "Country → ISO3 + FAO standard name; unrecognized names are in country_unmatched.csv and can be added to country_dictionary.csv",
        "LOD/LOQ extracted by the model (used for the upper/lower bounds of non-detects)",
        "Converted to ng/g (wet weight); liquids ng/mL ≈ ng/g",
        "Limit of detection of non-detects (e.g. <0.05 → 0.05), converted to ng/g",
        "FAO food balance sheet item; aquatic products in 8 groups by ISSCAAP",
        "Whether the value appears in the source text/table of the stated data block (large tables expanded by column mapping are read directly from cells and count as verified)",
        "Included in the main analysis or not, with the reason for exclusion",
        f"{df['paper_id'].nunique()} papers, {len(df)} values, {int(df['include_main'].sum())} in the main analysis, {int(df['verified'].sum())} verified"]})
    cu = df[df["compound"].str.startswith("UNMATCHED")].groupby("compound_raw").agg(
        n=("paper_id", "size"), papers=("paper_id", lambda s: ", ".join(sorted(set(s))[:5]))).reset_index()
    cu.to_csv(COMPOUND_UNMATCHED, index=False, encoding="utf-8-sig")
    ku = df[df["iso3"] == ""].groupby("country", dropna=False).agg(n=("paper_id", "size"),
        papers=("paper_id", lambda s: ", ".join(sorted(set(s))[:5]))).reset_index()
    ku.to_csv(COUNTRY_UNMATCHED, index=False, encoding="utf-8-sig")
    used = df.groupby("compound").agg(n_values=("paper_id", "size"), n_papers=("paper_id", "nunique"),
                                      raw_names=("compound_raw", lambda s: "; ".join(sorted(set(map(str, s)))[:15]))).reset_index()
    cmp_sheet = CMP.merge(used, left_on="std_name", right_on="compound", how="left").drop(columns=["compound", "efsa4"])
    cmp_sheet = cmp_sheet.assign(efsa4=CMP["efsa4"].values).sort_values("order")
    write_excel.n_cu, write_excel.n_ku = len(cu), len(ku)
    with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        df[df["include_main"]][COLS].to_excel(xw, sheet_name="Conc_main", index=False)
        wide_table(df[df["include_main"]]).to_excel(xw, sheet_name="Wide_main", index=False)
        df[COLS].to_excel(xw, sheet_name="Conc_all", index=False)
        review[COLS].to_excel(xw, sheet_name="To_check", index=False)
        papers.to_excel(xw, sheet_name="Papers", index=False)
        sp.to_excel(xw, sheet_name="Fish_species_map", index=False)
        cmp_sheet.to_excel(xw, sheet_name="PFAS_dictionary", index=False)
        df.groupby(["iso3", "country_std"], dropna=False).agg(n_values=("paper_id", "size"), n_papers=("paper_id", "nunique"),
            n_main=("include_main", "sum"), raw_names=("country", lambda s: "; ".join(sorted(set(map(str, s)))[:10]))
            ).reset_index().to_excel(xw, sheet_name="Country_map", index=False)
        (limits if len(limits) else pd.DataFrame(columns=["paper_id", "compound", "lod", "loq", "unit"])).to_excel(xw, sheet_name="Detection_limits", index=False)
        for ws in xw.book.worksheets:
            for c in ws[1]:
                c.font = Font(name="Arial", bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E79")
                c.alignment = Alignment(wrap_text=True, vertical="center")
            ws.freeze_panes = "B2"; ws.auto_filter.ref = ws.dimensions
            for col in ws.columns:
                w = max((len(str(c.value or "")) for c in col[:200]), default=8)
                ws.column_dimensions[col[0].column_letter].width = min(max(w, 8) + 2, 45)
        xw.book["README"].column_dimensions["B"].width = 100
    df[COLS].to_csv(OUT_CSV, index=False, encoding="utf-8-sig")
    return len(unm)

def figure_todo(df, papers):
    """List papers whose figures are worth reading by hand:
       class A: the paper reports food concentrations, but no usable values for the main analysis were extracted from tables/text (data probably only in figures)
       class B: AI judged that figures contain food concentrations not duplicated in tables"""
    tab = df[df["data_origin"].eq("table/text")]
    n_main = tab[tab["include_main"]].groupby("paper_id").size()
    ai = df[df["data_origin"].astype(str).str.startswith("figure_ai")]
    ai_n = ai.groupby("paper_id").size()
    rows = []
    for _, p in papers.iterrows():
        pid = p["paper_id"]
        figs, f = [], PAPERS_DIR / pid / "figures_records.json"
        if f.exists():
            figs = [x for x in json.loads(f.read_text(encoding="utf-8")).get("log", []) if x.endswith(" values") and not x.endswith(" 0 values")]
        nm = int(n_main.get(pid, 0))
        has = p.get("has_food_data")
        if (has in (True, "True", "true") and nm == 0) or ai_n.get(pid, 0) > 0:
            rows.append({"priority": "A no usable table data" if nm == 0 else "B figures may hold additional data",
                         "paper_id": pid, "title": p.get("title"), "study_country": p.get("study_country"),
                         "n_main_from_tables": nm, "n_ai_figure_values": int(ai_n.get(pid, 0)),
                         "figures (AI: contain food concentrations)": " | ".join(figs)[:500]})
    t = pd.DataFrame(rows).sort_values(["priority", "n_ai_figure_values"], ascending=[True, False]) if rows else pd.DataFrame(
        columns=["priority", "paper_id", "title", "study_country", "n_main_from_tables", "n_ai_figure_values", "figures (AI: contain food concentrations)"])
    t.to_csv(FIGURE_TODO, index=False, encoding="utf-8-sig")
    return t

def main():
    print("=" * 65); print("  Step 3 - aggregation, unit standardization, fish grouping"); print("=" * 65)
    df, papers, limits = load_rows()
    if df.empty:
        print("  step2 results (ai_records.json) not found"); return
    df = clean(df)
    n_unm = write_excel(df, papers, limits)
    print(f"  {df['paper_id'].nunique()} papers, {len(df)} values")
    print(f"  verified {int(df['verified'].sum())}, in the main analysis {int(df['include_main'].sum())}, EFSA-4 in the main analysis {int((df['include_main'] & df['is_efsa4']).sum())}")
    fo = df["data_origin"].value_counts().to_dict()
    print(f"  read by hand from figures {fo.get('figure_manual', 0)} (in the main analysis); AI-read figure values {fo.get('figure_ai_printed', 0) + fo.get('figure_ai_estimated', 0)} (not in the main analysis)")
    todo = figure_todo(df, papers)
    print(f"  papers with figures to read by hand: {len(todo)} → {FIGURE_TODO.name} (enter readings in {FIGURE_MANUAL.name})")
    print(f"  aquatic species not grouped automatically: {n_unm} → {UNMATCHED.name} (fill in fbs_group, copy to {SPECIES_MAP.name} and rerun)")
    print(f"  compound names not in dictionary: {write_excel.n_cu} → {COMPOUND_UNMATCHED.name}; unrecognized countries: {write_excel.n_ku} → {COUNTRY_UNMATCHED.name}")
    print(f"  → {OUT_XLSX}")

if __name__ == "__main__":
    main()
