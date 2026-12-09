#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 2 - AI extraction of food PFAS concentrations (main text + supplements), with each value checked against the source text
=================================================================
Input:   01_Data/03_Literature/extraction/papers_lit/{paper_id}/   (output of step1)
Output:  in each paper folder  ai_records.json   extraction results + check results
                      ai_log.txt        processing log of each data block
       (aggregation, unit conversion and fish grouping are done in step3)

Main differences from the previous script:
  1. The main text is not truncated: it is sent in full; each supplementary table is a separate block, and blocks are sent in packages
  2. The prompt contains no example numbers, so the model cannot copy them
  3. Every value must state the data block it comes from, and it is checked that the number really appears in that block
  4. Large tables (sample-level supplementary tables with hundreds or thousands of rows): the model sees only the header and first 30 rows and describes each column,
     and Python then reads and expands the full table, so values come directly from table cells, not from the model
  5. Each call is cached by content (ai_cache/), so reruns cost nothing

Usage (run from the P3_Food_PFAS root folder):
    python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --dry-run --limit 3   # only build prompts and estimate cost, no API calls
    python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --limit 3             # run 3 papers first as a check
    python 02_Analysis_Code/lit_extraction/step2_ai_extract.py                       # all papers
    python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --only S0269749114005223
    python 02_Analysis_Code/lit_extraction/step2_ai_extract.py --priority            # in the priority order of the screening list

API key: write one line in P3_Food_PFAS/.env  OPENAI_API_KEY=sk-...  (or set the OPENAI_API_KEY environment variable)
         optional: OPENAI_MODEL=...  (default: DEFAULT_MODEL below); OPENAI_BASE_URL=... (other services with an OpenAI-compatible API)
Requires: pip install openai pandas
"""

import re, sys, csv, json, time, hashlib, argparse, os
from pathlib import Path

# ══════════════════════════════════════════════════════════
#  Paths and parameters
# ══════════════════════════════════════════════════════════
PROJECT_ROOT = Path(__file__).absolute().parents[2]
PAPERS_DIR   = PROJECT_ROOT / "01_Data" / "03_Literature" / "extraction" / "papers_lit"
SCREEN_XLSX  = PROJECT_ROOT / "01_Data" / "03_Literature" / "Food_PFAS_文献附录筛查清单.xlsx"   # screening list of supplements (local file; name kept as on disk)

# The API key is read only from P3_Food_PFAS/.env or the OPENAI_API_KEY environment variable; never write it in this file
OPENAI_API_KEY_DIRECT = ""

DEFAULT_MODEL   = "gpt-4o"      # mini is not recommended: the previous version with gpt-4o-mini copied examples and invented values
CHUNK_CHARS     = 60_000        # maximum characters of data sent per call (excluding the prompt)
MAIN_MAX_CHARS  = 90_000        # maximum characters of main text sent (split in two if longer)
BIG_TABLE_CHARS = 25_000        # tables larger than this use the "column mapping" mode
BIG_TABLE_ROWS  = 150
PREVIEW_ROWS    = 30
MAX_OUT_TOKENS  = 16_000
PRICE_PER_M_IN  = 2.5           # used only for the --dry-run cost estimate (USD per million tokens); adjust to your model
PRICE_PER_M_OUT = 10.0

# ══════════════════════════════════════════════════════════
#  API
# ══════════════════════════════════════════════════════════
def _read_env():
    env = {}
    for p in [PROJECT_ROOT / ".env", Path(__file__).absolute().parent / ".env"]:
        if p.exists():
            raw = p.read_bytes()
            for enc in ("utf-8-sig", "utf-16"):
                try:
                    txt = raw.decode(enc); break
                except Exception:
                    continue
            for line in txt.splitlines():
                if "=" in line and not line.strip().startswith("#"):
                    k, v = line.split("=", 1)
                    env[k.strip()] = v.strip().strip('"').strip("'")
    return env

ENV = _read_env()
MODEL = ENV.get("OPENAI_MODEL") or os.environ.get("OPENAI_MODEL") or DEFAULT_MODEL
_client = None

def client():
    global _client
    if _client is None:
        try:
            from openai import OpenAI
        except ImportError:
            print("[error] pip install openai"); sys.exit(1)
        key = ENV.get("OPENAI_API_KEY") or os.environ.get("OPENAI_API_KEY") or OPENAI_API_KEY_DIRECT
        if not key:
            print("[error] API key not found: add OPENAI_API_KEY=sk-... to P3_Food_PFAS/.env"); sys.exit(1)
        base = ENV.get("OPENAI_BASE_URL") or os.environ.get("OPENAI_BASE_URL")
        _client = OpenAI(api_key=key, base_url=base) if base else OpenAI(api_key=key)
    return _client

def call_json(system: str, user: str, cache_dir: Path, force=False, retries=5):
    """Call the model and return (dict, finish_reason). Cached by content."""
    h = hashlib.sha1((MODEL + system + user).encode("utf-8")).hexdigest()[:16]
    cache = cache_dir / f"{h}.json"
    if cache.exists() and not force:
        c = json.loads(cache.read_text(encoding="utf-8"))
        return c["data"], c["finish"]
    kwargs = dict(model=MODEL, response_format={"type": "json_object"},
                  messages=[{"role": "system", "content": system}, {"role": "user", "content": user}])
    variants = [dict(temperature=0, max_completion_tokens=MAX_OUT_TOKENS),
                dict(temperature=0, max_tokens=MAX_OUT_TOKENS),
                dict(max_completion_tokens=MAX_OUT_TOKENS)]          # different models accept different parameters
    last = ""
    for attempt in range(retries):
        for extra in variants:
            try:
                r = client().chat.completions.create(**kwargs, **extra)
                txt = r.choices[0].message.content or "{}"
                finish = r.choices[0].finish_reason
                data = parse_json(txt)
                cache_dir.mkdir(exist_ok=True)
                cache.write_text(json.dumps({"data": data, "finish": finish, "raw": txt if data is None else ""},
                                            ensure_ascii=False), encoding="utf-8")
                return data, finish
            except Exception as e:
                last = str(e)
                if "unsupported" in last.lower() or "not supported" in last.lower() or "unrecognized" in last.lower():
                    continue                                       # try the next parameter set
                break
        if "401" in last or "invalid_api_key" in last:
            print("\n[error] invalid API key"); sys.exit(1)
        if "insufficient_quota" in last:
            print("\n[error] insufficient account balance"); sys.exit(1)
        wait = 20 + attempt * 20
        print(f"\n      [retry {attempt+1}] {last[:120]} … waiting {wait}s", flush=True)
        time.sleep(wait)
    return None, "error"

def parse_json(s: str):
    s = (s or "").strip()
    if s.startswith("```"):
        s = s.strip("`")
        s = s[4:] if s.lower().startswith("json") else s
    try:
        return json.loads(s)
    except Exception:
        m = re.search(r"\{.*\}", s, re.S)
        if m:
            try:
                return json.loads(m.group(0))
            except Exception:
                return None
    return None

# ══════════════════════════════════════════════════════════
#  Prompts
# ══════════════════════════════════════════════════════════
ENUMS = {
 "food_category": "fish | crustacean | mollusc | cephalopod | seaweed | beef | pork | poultry_meat | lamb_mutton | other_meat | offal | processed_meat | egg | milk | dairy_product | cereal_grain | rice | vegetable | root_tuber | legume | fruit | nut_seed | oil_fat | tea_coffee | other_beverage | drinking_water | infant_food | breast_milk | sugar_confectionery | mixed_dish | supplement_fish_oil | other",
 "tissue": "muscle | whole_body | liver | kidney | other_organ | whole_egg | egg_yolk | roe | skin | edible_portion | not_applicable | unknown",
 "wild_farmed": "wild | farmed | mixed | unknown | not_applicable",
 "habitat": "marine | freshwater | diadromous | brackish | unknown | not_applicable",
 "sample_source": "retail_market | total_diet_study | duplicate_diet | fishery_landing | local_catch | farm | background_site | contaminated_site | experimental | unknown",
 "processing": "raw | cooked | canned | dried | smoked | fried | other | unknown",
 "weight_basis": "wet_weight | dry_weight | lipid_weight | as_consumed | unknown",
 "statistic": "mean | median | geomean | min | max | p5 | p25 | p75 | p90 | p95 | sd | single_value | other",
}

SYSTEM = """You extract measured PFAS concentrations in FOOD from scientific papers for a global dietary-exposure database.
You are given numbered data blocks (main text, supplementary tables). Copy numbers exactly as printed. Never estimate, round, convert or invent.
If something is not stated, use null (or "unknown" for enumerations). Return a single JSON object only."""

RECORDS_PROMPT = """TASK
Extract every PFAS concentration measured IN THIS STUDY in food or edible items (incl. fish, seafood, meat, offal, eggs, milk, crops, beverages, drinking water, infant food).

DO NOT extract:
- values cited from other studies (comparison/literature tables, discussion of earlier work)
- QA/QC values: recoveries, spikes, blanks, LOD/LOQ tables (except: put LOD/LOQ in "limits"), calibration, method validation, certified reference materials
- non-food matrices: soil, sediment, surface water, wastewater, feed, plants not eaten, human serum/blood/urine
- derived quantities: daily intake, EDI, hazard quotients, BAF/BCF/TMF, percent contributions
- anything whose unit is not a concentration (mass per mass or per volume). Tables in % (recovery, detection rate,
  composition profile) are NOT concentrations — at most use them for detection_freq_pct of an existing group.

Each number belongs to exactly ONE sample group. A summary over several groups (e.g. "PFOS averaged 1.87 ng/g across
all fish") is its own group (food_name_original e.g. "all fish samples"); never copy it into the individual groups.
Do not output a value entry that has neither a number nor a non-detect text.

ONE "sample group" = one food item / species / tissue / location / year combination as reported (a table row or column).
Put every reported statistic of every compound for that group in "values". Report each compound separately (PFOS, PFOA, PFNA, PFHxS, PFDA, PFUnDA ...); report sums (e.g. ΣPFAS, Σ4PFAS) as compound exactly as labelled.
Range "a–b" → two values (min, max). Non-detects: value null and value_text exactly as printed (e.g. "<0.02", "ND", "n.d.", "<LOQ").

JSON FORMAT
{
 "paper": {"study_country": str|null, "study_regions": str|null, "sampling_year_start": int|null, "sampling_year_end": int|null,
           "study_type": "retail_market | total_diet_study | duplicate_diet | fishery_survey | contaminated_site | background_environment | experimental | method_development | other",
           "contains_food_concentration_data": true|false, "notes": str|null},
 "limits": [{"compound": str, "lod": str|null, "loq": str|null, "unit": str|null, "matrix": str|null, "block": str}],
 "samples": [
  {"block": "block id where the numbers are, e.g. B02",
   "source_label": "table/figure label as printed, e.g. Table 2 or Table S4",
   "evidence": "copy of the table row or sentence the numbers come from (max 200 characters)",
   "food_name_original": str, "food_category": ENUM_food_category,
   "species_common": str|null, "species_latin": str|null, "tissue": ENUM_tissue,
   "wild_farmed": ENUM_wild_farmed, "habitat": ENUM_habitat, "sample_source": ENUM_sample_source,
   "processing": ENUM_processing, "weight_basis": ENUM_weight_basis,
   "unit": "unit exactly as printed, e.g. ng/g ww, pg/g, µg/kg, ng/L",
   "country": str|null, "location": str|null, "sampling_year": str|null,
   "n_samples": int|null,
   "values": [{"compound": str, "statistic": ENUM_statistic, "value": number|null, "value_text": "as printed",
               "n_detected": int|null, "detection_freq_pct": number|null}]
  }
 ]
}

ENUMERATIONS
""" + "\n".join(f"{k}: {v}" for k, v in ENUMS.items()) + """

If the blocks contain no food concentration data measured in this study, return "samples": [].
"""

MAPPING_PROMPT = """TASK
Below are the first rows of ONE large table (CSV, 0-based row numbers shown as [r]). Do NOT extract values.
Describe the table structure so a program can read all rows.

1. Decide if it contains PFAS concentrations measured in FOOD in this study (not QA/QC, blanks, recoveries, spikes,
   LOD/LOQ, instrument settings, questionnaires, literature values, non-food matrices).
2. If yes, describe the layout.

JSON FORMAT
{
 "is_food_concentration_table": true|false,
 "reason": "short",
 "orientation": "samples_in_rows" | "compounds_in_rows" | "long_format",
 "header_row": int,            // row holding compound names (samples_in_rows) or sample labels (compounds_in_rows)
 "first_data_row": int,
 "compound_columns": [int],    // samples_in_rows: columns that hold one compound each
 "compound_name_column": int|null,   // compounds_in_rows: column with compound names
 "sample_columns": [int],      // compounds_in_rows: columns that hold one sample/group each
 "label_columns": {"food_name": int|null, "species": int|null, "tissue": int|null, "location": int|null,
                   "sampling_year": int|null, "sample_id": int|null, "n_samples": int|null, "statistic": int|null},
 "long_columns": {"compound": int|null, "value": int|null, "unit": int|null},
 "statistic": ENUM_statistic,
 "unit": "unit as printed or stated in caption",
 "constants": {"food_category": ENUM_food_category, "tissue": ENUM_tissue, "wild_farmed": ENUM_wild_farmed,
               "habitat": ENUM_habitat, "sample_source": ENUM_sample_source, "processing": ENUM_processing,
               "weight_basis": ENUM_weight_basis, "country": str|null, "location": str|null, "sampling_year": str|null}
}
Use column/row numbers exactly as in the CSV (0-based). Use null where not applicable.

ENUMERATIONS
""" + "\n".join(f"{k}: {v}" for k, v in ENUMS.items())

# ══════════════════════════════════════════════════════════
#  Data blocks
# ══════════════════════════════════════════════════════════
PFAS_TOKEN = re.compile(r"\bPF[A-Z][A-Za-z]{1,5}\b|diPAP|\bPAPs?\b|\d:\d\s?FT|perfluoro|Σ\s*\d*\s*PF|ΣPF|\bFOSA\b|GenX|HFPO|ADONA|\bFTS\b|PFAS", re.I)
QA_WORDS = re.compile(r"recover|blank|spike|\bLODs?\b|\bLOQs?\b|\bMDLs?\b|MRM|transition|precursor ion|calibration|"
                      r"questionnaire|instruction|table of contents|\bTOC\b|retention time|internal standard|repeatab|"
                      r"reproducib|matrix effect|mobile phase|gradient|reference material|validation|supplier|cone voltage", re.I)
QA_STRONG = re.compile(r"recover|repeatab|spike|retention time|retantion|\bMRM\b|calibrat|questionnaire|instruction|"
                       r"\bTOC\b|analy[sz]ed compounds|target compounds|\bRSD\b|instrument|validation|"
                       r"\bblanks\b|limits? of (detection|quantification)|detection limits|LOQ calculation|\bMDLs?\b|"
                       r"mobile phase|gradient program|internal standard", re.I)
FOOD_WORDS = re.compile(r"fish|seafood|shellfish|shrimp|crab|mussel|oyster|clam|squid|meat|beef|pork|chicken|poultry|liver|"
                        r"egg|milk|dairy|cheese|vegetable|fruit|rice|wheat|cereal|grain|tea|coffee|food|muscle|fillet|"
                        r"species|tissue|crop|lettuce|potato|tomato|honey|infant|formula|water|beverage", re.I)

def read_csv_rows(p: Path):
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f))

def rows_to_text(rows, numbered=False, limit=None):
    out = []
    for i, r in enumerate(rows[:limit] if limit else rows):
        line = ",".join(c.replace(",", ";") for c in r)
        out.append(f"[{i}] {line}" if numbered else line)
    return "\n".join(out)

def split_text(txt, maxc):
    if len(txt) <= maxc:
        return [txt]
    pages = re.split(r"(?=\[Page \d+\])", txt)
    parts, cur = [], ""
    for pg in pages:
        if len(cur) + len(pg) > maxc and cur:
            parts.append(cur); cur = ""
        cur += pg
    if cur: parts.append(cur)
    return parts

def build_blocks(pdir: Path):
    """Return (blocks, skipped). block = {id, label, kind: text|table, text, rows?}"""
    blocks, skipped = [], []
    lay = pdir / "main_layout.txt"
    main_txt = (lay if lay.exists() else pdir / "fulltext.txt").read_text(encoding="utf-8")
    for k, part in enumerate(split_text(main_txt, MAIN_MAX_CHARS), 1):
        blocks.append({"id": f"M{k}", "label": f"MAIN TEXT part {k}", "kind": "text", "text": part})
    n = 0
    for f in sorted((pdir / "si").glob("*")):
        if f.suffix == ".csv":
            rows = read_csv_rows(f)
            txt = rows_to_text(rows)
            caption = rows_to_text(rows[:3])[:400]           # table name / sheet name / title row
            head = txt[:1500]
            if not PFAS_TOKEN.search(txt):
                skipped.append((f.name, "no PFAS name")); continue
            if QA_STRONG.search(caption) or (QA_WORDS.search(head) and not FOOD_WORDS.search(head)):
                skipped.append((f.name, "looks like a QC/method table")); continue
            n += 1
            blocks.append({"id": f"B{n:02d}", "label": f"SUPPLEMENT {f.stem}", "kind": "table", "text": txt,
                           "rows": rows, "file": f.name})
        elif f.name.endswith("_layout.txt"):
            pages = re.split(r"(?=\[Page \d+\])", f.read_text(encoding="utf-8"))
            keep = [p for p in pages if PFAS_TOKEN.search(p) and len(re.findall(r"\d+\.\d+|<\s*\d", p)) >= 10]
            for part in split_text("".join(keep), CHUNK_CHARS):
                if part.strip():
                    n += 1
                    blocks.append({"id": f"B{n:02d}", "label": f"SUPPLEMENT PDF {f.stem} (pages with PFAS numbers)",
                                   "kind": "text", "text": part, "file": f.name})
    return blocks, skipped

def header_context(man, main_text):
    m = re.search(r"\n\s*(?:\d\.?\s*)?(Results|RESULTS|Results and discussion|RESULTS AND DISCUSSION)\s*\n", main_text)
    intro = main_text[:m.start()] if m and m.start() > 3000 else main_text[:15000]
    intro = intro[:15000]
    hints = f"Paper: {man.get('title') or ''} | DOI: {man.get('doi') or ''} | year: {man.get('year') or ''} | " \
            f"country hint: {man.get('country_hint') or ''}"
    return hints, intro

def pack_chunks(blocks):
    chunks, cur, size = [], [], 0
    for b in blocks:
        L = len(b["text"])
        if cur and size + L > CHUNK_CHARS:
            chunks.append(cur); cur, size = [], 0
        cur.append(b); size += L
    if cur: chunks.append(cur)
    return chunks

def render(blocks):
    return "\n\n".join(f"=== BLOCK {b['id']} | {b['label']} ===\n{b['text']}" for b in blocks)

# ══════════════════════════════════════════════════════════
#  Check: does each value appear in the source text of its data block
# ══════════════════════════════════════════════════════════
NUM_RE = re.compile(r"(?<![\w.])\d+(?:\.\d+)?(?:[eE][-+]?\d+)?|(?<![\d])\.\d+")
THOUS_RE = re.compile(r"(?<![\d.])\d{1,3}(?:,\d{3})+(?:\.\d+)?")

def _sig(x):
    try:
        return float(f"{float(x):.6g}")
    except Exception:
        return None

def numbers_in(text):
    t = text.replace("−", "-").replace("·", ".")
    s = {_sig(x) for x in NUM_RE.findall(t)}
    s |= {_sig(x.replace(",", "")) for x in THOUS_RE.findall(t)}
    s.discard(None)
    return s

def tokens(t):
    return set(re.findall(r"[a-z0-9µμ<.]{2,}", str(t).lower()))

def verify(samples, block_by_id):
    cache = {}
    for smp in samples:
        b = block_by_id.get(str(smp.get("block", "")).strip())
        if b is None:
            for v in smp.get("values", []):
                v["verified"] = False; v["check"] = "block id does not exist"
            smp["evidence_found"] = False
            continue
        bid = b["id"]
        if bid not in cache:
            cache[bid] = (numbers_in(b["text"]), tokens(b["text"]))
        nums, toks = cache[bid]
        ev = tokens(smp.get("evidence", ""))
        smp["evidence_found"] = bool(ev) and len(ev & toks) / len(ev) >= 0.7
        smp["maybe_literature"] = bool(re.search(r"et al\.?|\[\d+\]|\(\d{4}\)", str(smp.get("evidence", ""))))
        for v in smp.get("values", []):
            val = v.get("value")
            if val is None:
                txt = str(v.get("value_text") or "")
                inner = NUM_RE.findall(txt)
                ok = (not inner) or all(_sig(x) in nums for x in inner)
                v["verified"] = ok; v["check"] = "non-detect" if ok else "non-detect value not found"
            else:
                ok = _sig(val) in nums
                v["verified"] = ok; v["check"] = "ok" if ok else "value not found in the source text"
    return samples

# ══════════════════════════════════════════════════════════
#  Large tables: expansion by column mapping
# ══════════════════════════════════════════════════════════
def cell(rows, r, c):
    try:
        return rows[r][c].strip()
    except Exception:
        return ""

def parse_value(s):
    s = str(s).strip()
    if s == "" or s.lower() in ("-", "–", "na", "n/a", "nan"):
        return None, None
    t = s.replace("−", "-").replace(",", "")
    try:
        return float(t), s
    except Exception:
        return None, s                     # "<0.05" / ND / n.d.

def expand_mapping(mp, rows, block, source_file):
    out = []
    if not mp or not mp.get("is_food_concentration_table"):
        return out
    orient = mp.get("orientation")
    lab = mp.get("label_columns") or {}
    const = mp.get("constants") or {}
    hdr, first = mp.get("header_row") or 0, mp.get("first_data_row") or 1
    unit, stat = mp.get("unit"), mp.get("statistic") or "single_value"
    def base(food_name=None, extra=None):
        d = {"block": block, "source_label": source_file, "evidence": "(large-table column mapping; values read directly from the table)",
             "food_name_original": food_name, "unit": unit, **{k: const.get(k) for k in
             ["food_category", "tissue", "wild_farmed", "habitat", "sample_source", "processing", "weight_basis",
              "country", "location", "sampling_year"]}, "species_common": None, "species_latin": None,
             "n_samples": None, "from_mapping": True}
        d.update(extra or {}); return d
    if orient == "samples_in_rows":
        comps = [(c, cell(rows, hdr, c)) for c in (mp.get("compound_columns") or []) if cell(rows, hdr, c)]
        for r in range(first, len(rows)):
            if not any(cell(rows, r, c) for c, _ in comps): continue
            g = lambda k: cell(rows, r, lab[k]) if lab.get(k) is not None else None
            fn = " | ".join(x for x in [g("food_name"), g("sample_id")] if x) or None
            smp = base(fn, {"species_common": g("species"), "location": g("location") or const.get("location"),
                            "sampling_year": g("sampling_year") or const.get("sampling_year"),
                            "tissue": g("tissue") or const.get("tissue"), "row": r})
            vals = []
            for c, name in comps:
                v, txt = parse_value(cell(rows, r, c))
                if txt is None: continue
                vals.append({"compound": name, "statistic": g("statistic") or stat, "value": v, "value_text": txt,
                             "verified": True, "check": "table cell"})
            if vals:
                smp["values"] = vals; out.append(smp)
    elif orient == "compounds_in_rows":
        cc = mp.get("compound_name_column") or 0
        for c in mp.get("sample_columns") or []:
            label = cell(rows, hdr, c)
            vals = []
            for r in range(first, len(rows)):
                name = cell(rows, r, cc)
                v, txt = parse_value(cell(rows, r, c))
                if name and txt is not None:
                    vals.append({"compound": name, "statistic": stat, "value": v, "value_text": txt,
                                 "verified": True, "check": "table cell"})
            if vals:
                smp = base(label, {"column": c}); smp["values"] = vals; out.append(smp)
    elif orient == "long_format":
        lc = mp.get("long_columns") or {}
        for r in range(first, len(rows)):
            g = lambda k: cell(rows, r, lab[k]) if lab.get(k) is not None else None
            name = cell(rows, r, lc["compound"]) if lc.get("compound") is not None else ""
            v, txt = parse_value(cell(rows, r, lc["value"])) if lc.get("value") is not None else (None, None)
            if not name or txt is None: continue
            smp = base(" | ".join(x for x in [g("food_name"), g("sample_id")] if x) or None,
                       {"species_common": g("species"), "location": g("location") or const.get("location"),
                        "sampling_year": g("sampling_year") or const.get("sampling_year"), "row": r,
                        "unit": cell(rows, r, lc["unit"]) if lc.get("unit") is not None else unit})
            smp["values"] = [{"compound": name, "statistic": g("statistic") or stat, "value": v, "value_text": txt,
                              "verified": True, "check": "table cell"}]
            out.append(smp)
    return out

# ══════════════════════════════════════════════════════════
#  Each paper
# ══════════════════════════════════════════════════════════
def process_paper(pdir: Path, args, stats):
    man = json.loads((pdir / "manifest.json").read_text(encoding="utf-8"))
    out_path = pdir / "ai_records.json"
    if out_path.exists() and not args.force and not args.dry_run:
        return "cached"
    blocks, skipped = build_blocks(pdir)
    main_text = (pdir / "fulltext.txt").read_text(encoding="utf-8")
    hints, intro = header_context(man, main_text)
    by_id = {b["id"]: b for b in blocks}
    big = [b for b in blocks if b["kind"] == "table" and (len(b["text"]) > BIG_TABLE_CHARS or len(b["rows"]) > BIG_TABLE_ROWS)]
    small = [b for b in blocks if b not in big]
    cache_dir = pdir / "ai_cache"
    log = [f"model={MODEL}", f"blocks={len(blocks)} (big tables {len(big)})"] + [f"skip {n}: {why}" for n, why in skipped]

    calls = []
    for ch in pack_chunks(small):
        ctx = "" if any(b["id"].startswith("M") for b in ch) else \
              f"CONTEXT (title, abstract, methods; for sample descriptions only — do not extract numbers from here):\n{intro[:8000]}\n\n"
        user = f"{hints}\n\n{RECORDS_PROMPT}\n\n{ctx}DATA BLOCKS:\n{render(ch)}"
        calls.append(("records", ch, user))
    for b in big:
        preview = rows_to_text(b["rows"], numbered=True, limit=PREVIEW_ROWS)
        user = (f"{hints}\n\n{MAPPING_PROMPT}\n\nCONTEXT (methods excerpt):\n{intro[:5000]}\n\n"
                f"TABLE {b['id']} ({b['label']}, {len(b['rows'])} rows in total):\n{preview}")
        calls.append(("mapping", [b], user))

    if args.dry_run:
        pd_ = pdir / "ai_prompts"; pd_.mkdir(exist_ok=True)
        for k, (kind, ch, user) in enumerate(calls, 1):
            (pd_ / f"call{k:02d}_{kind}.txt").write_text(SYSTEM + "\n\n" + user, encoding="utf-8")
            stats["in_tok"] += (len(SYSTEM) + len(user)) / 3.5
            stats["out_tok"] += 4000 if kind == "records" else 800
        stats["calls"] += len(calls)
        return f"dry-run: {len(calls)} calls"

    samples, limits, paper_info = [], [], {}
    queue = list(calls)
    while queue:
        kind, ch, user = queue.pop(0)
        data, finish = call_json(SYSTEM, user, cache_dir, force=args.force)
        stats["calls"] += 1
        if kind == "records":
            if finish == "length" and len(ch) > 1:                 # output truncated: split in two and retry
                half = len(ch) // 2
                for part in (ch[:half], ch[half:]):
                    ctx = "" if any(b["id"].startswith("M") for b in part) else \
                          f"CONTEXT (title, abstract, methods):\n{intro[:8000]}\n\n"
                    queue.insert(0, ("records", part, f"{hints}\n\n{RECORDS_PROMPT}\n\n{ctx}DATA BLOCKS:\n{render(part)}"))
                log.append(f"{[b['id'] for b in ch]}: output too long, split and rerun"); continue
            if finish == "length" and len(ch) == 1 and "ONLY_EFSA4" not in user:   # a single block is still too long: rerun extracting EFSA-4 only
                queue.insert(0, ("records", ch, user + "\n\nONLY_EFSA4: output is too long — extract ONLY PFOS, PFOA, PFNA, "
                                 "PFHxS (incl. their linear/branched isomers and sums of these four)."))
                log.append(f"{[b['id'] for b in ch]}: output too long, rerun extracting EFSA-4 only"); continue
            if not isinstance(data, dict):
                log.append(f"{[b['id'] for b in ch]}: parsing failed ({finish})"); continue
            if finish == "length":
                log.append(f"{[b['id'] for b in ch]}: ⚠ output truncated, some data may be missing")
            if not paper_info and data.get("paper"):
                paper_info = data["paper"]
            ss = data.get("samples") or []
            samples += verify(ss, by_id)
            limits += data.get("limits") or []
            log.append(f"{[b['id'] for b in ch]}: {len(ss)} sample groups")
        else:
            b = ch[0]
            if not isinstance(data, dict):
                log.append(f"{b['id']} ({b['file']}): column mapping could not be parsed"); continue
            try:
                ss = expand_mapping(data, b["rows"], b["id"], b["file"])
            except Exception as e:
                ss = []; log.append(f"{b['id']}: expansion error {e}")
            samples += ss
            log.append(f"{b['id']} ({b['file']}): large table {'is' if data.get('is_food_concentration_table') else 'is not'} a food concentration table"
                       f" ({data.get('reason','')}), expanded {len(ss)} groups")
            (pdir / f"mapping_{b['id']}.json").write_text(json.dumps(data, ensure_ascii=False, indent=1), encoding="utf-8")

    samples = sanitize(samples, log)
    nv = sum(len(s.get("values", [])) for s in samples)
    nok = sum(v.get("verified", False) for s in samples for v in s.get("values", []))
    result = {"paper_id": man["paper_id"], "doi": man.get("doi"), "title": man.get("title"), "year": man.get("year"),
              "screen_category": man.get("screen_category"), "model": MODEL, "paper": paper_info,
              "limits": limits, "samples": samples,
              "blocks": [{"id": b["id"], "label": b["label"], "file": b.get("file", "")} for b in blocks]}
    out_path.write_text(json.dumps(result, ensure_ascii=False, indent=1, default=str), encoding="utf-8")
    (pdir / "ai_log.txt").write_text("\n".join(log), encoding="utf-8")
    stats["values"] += nv; stats["verified"] += nok
    return f"{len(samples)} sample groups, {nv} values, {nok} verified"

CONC_UNIT = re.compile(r"(p|n|µ|μ|u|m)g\s*/?\s*(k?g|m?l)|(p|n|µ|μ|u|m)g\s*(k?g|m?l)\s*[-−–]\s*1|pp[mbt]", re.I)

def sanitize(samples, log):
    """Remove sample groups with non-concentration units (%, etc.), empty values and exact duplicates."""
    out, seen, n_unit, n_dup, n_empty = [], set(), 0, 0, 0
    for smp in samples:
        unit = str(smp.get("unit") or "")
        if unit and ("%" in unit or not CONC_UNIT.search(unit)):
            n_unit += 1; continue
        vals = []
        for v in smp.get("values", []):
            if v.get("value") is None and not str(v.get("value_text") or "").strip() and v.get("detection_freq_pct") is None:
                n_empty += 1; continue
            vals.append(v)
        if not vals:
            continue
        smp["values"] = vals
        key = json.dumps([smp.get(k) for k in ("food_name_original", "species_latin", "tissue", "location",
                          "sampling_year", "n_samples")] +
                         sorted((str(v.get("compound")), str(v.get("statistic")), str(v.get("value")),
                                 str(v.get("value_text"))) for v in vals), ensure_ascii=False, default=str)
        if key in seen:
            n_dup += 1; continue
        seen.add(key); out.append(smp)
    if n_unit or n_dup or n_empty:
        log.append(f"cleaning: removed {n_unit} sample groups with non-concentration units, {n_dup} duplicate groups, {n_empty} empty values")
    return out

def order_by_priority(dirs):
    try:
        import pandas as pd
        df = pd.read_excel(SCREEN_XLSX, sheet_name="需要下载附录")   # sheet "supplements to download" of the local screening list
        rank = {f: i for i, f in enumerate(df["文件名"])}   # column "file name"
        def key(d):
            m = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
            return rank.get(Path(m["main_pdf"]).stem, 10**6)
        return sorted(dirs, key=key)
    except Exception:
        return dirs

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true", help="only build prompts and estimate cost, without API calls")
    ap.add_argument("--force", action="store_true", help="ignore the cache and re-extract")
    ap.add_argument("--limit", type=int, default=0, help="process only the first N papers")
    ap.add_argument("--only", nargs="*", help="process only the given paper_id(s)")
    ap.add_argument("--priority", action="store_true", help="order by the supplement priority of the screening list")
    args = ap.parse_args()

    dirs = sorted(d for d in PAPERS_DIR.iterdir() if (d / "manifest.json").exists()) if PAPERS_DIR.exists() else []
    if not dirs:
        print("[error] output of step1 not found; run step1_prepare.py first"); sys.exit(1)
    if args.only:
        dirs = [d for d in dirs if d.name in set(args.only)]
    if args.priority:
        dirs = order_by_priority(dirs)
    if args.limit:
        dirs = dirs[:args.limit]

    print("=" * 65); print(f"  Step 2 - AI extraction (model {MODEL}{', dry-run' if args.dry_run else ''})"); print("=" * 65)
    stats = {"calls": 0, "in_tok": 0, "out_tok": 0, "values": 0, "verified": 0}
    for i, d in enumerate(dirs, 1):
        print(f"[{i:03d}/{len(dirs)}] {d.name} ...", end=" ", flush=True)
        try:
            print(process_paper(d, args, stats))
        except KeyboardInterrupt:
            raise
        except Exception as e:
            print(f"✗ error: {e}")
    if args.dry_run:
        cost = stats["in_tok"] / 1e6 * PRICE_PER_M_IN + stats["out_tok"] / 1e6 * PRICE_PER_M_OUT
        print(f"\n  {stats['calls']} calls, about {stats['in_tok']/1e6:.2f}M input tokens, "
              f"estimated cost about ${cost:.1f} (at ${PRICE_PER_M_IN}/{PRICE_PER_M_OUT} per million tokens)")
        print("  prompts are saved in ai_prompts/ of each paper for inspection")
    else:
        print(f"\n  newly extracted {stats['values']} values, {stats['verified']} verified in the source text")
        print("  next: python 02_Analysis_Code/lit_extraction/step3_clean.py")

if __name__ == "__main__":
    main()
