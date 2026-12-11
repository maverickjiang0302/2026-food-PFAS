# -*- coding: utf-8 -*-
"""
step8: dietary PFAS intake with international trade (EFSA-4, ng/kg bw/day, 65 kg adult)

Approach (following the "consumption = domestic production + imports" approach of Chen et al. 2025 Nat Food and Qiu et al. 2025 Science):
  Part of a food group eaten in a country is produced domestically and part is imported. The PFAS concentration of the imported part depends on where it comes from.
  Effective concentration  C_eff[c, i, k] = (1 − α[c, i]) × C[c, i, k] + α[c, i] × Σ_p s[c, p, i] × C[p, i, k]
    α[c, i]   import share of supply = imports / (production + imports), from the FAOSTAT food balance sheets (FBS, primary equivalent, mean of 2020–2022);
              exports are assumed to be drawn proportionally from domestic production and imports (the "proportionality assumption", a first-order approximation of Kastner et al. 2011), so exports are not subtracted.
    s[c, p, i] share of source country p in the imports of this food group by country c, from bilateral trade matrices (2020–2022 total):
              - non-fish: FAOSTAT Detailed Trade Matrix (Trade_DetailedTradeMatrix, July 2024 release), products mapped to FBS food items;
              - fish and aquatic products: FAO FishStat aquatic trade by partner (FI_Trade_Partners_2026.1.0), mapped to FBS fish items by ISSCAAP species group.
              Quantities reported by the importer are used; where the importer reports nothing for a food group, quantities reported by exporters (mirror data) are used.
              "Imports from itself" (re-imports) are removed.
    C[p, i, k] source-country concentrations from the global concentration dataset of step7 (187 countries); for source countries outside these 187 (small islands, etc.),
              the subregional median is used, otherwise the global median.
  Where an import share exists but the bilateral matrices contain no source country, the imported part uses the global export-weighted mean concentration.

  Conversion of traded products to FBS primary equivalents: shares are used only as "source-country proportions", so only a few processed products with very different weights are converted back to primary equivalents
  (milk powder ×7.6, cheese ×8, condensed milk ×2.3, evaporated milk ×2.1, egg powder ×4, flour ×1.28, pasta ×1.3, juice concentrate ×1, not converted); other products are used by product weight.
  Aquatic trade is in product weight (fillets, canned products, etc.) and is not converted to live weight; fish meal, fish oil, feed and other non-food products are excluded.
  Both points are discussed in the sensitivity analysis.

Two scenarios:
  Main result (approach in the literature): all countries × food items are converted with the formula above, i.e. a country's concentration is assumed to represent "domestically produced food".
  Sensitivity S1 (avoiding double counting): cells with retail or total diet study measurements in the country (whose samples already include imported food) keep the measured value,
     and only modeled cells and measured cells sampled at origin (fishery landings, farms, local catch) are converted for trade.

Outputs (01_Data/02_Processed/):
  FoodPFAS_trade_conc_country_item.csv     country × food item × compound: domestic concentration, import share, concentration of the imported part, effective concentration
  FoodPFAS_trade_intake_country.csv        country: EDI without vs with trade (LB/MB/UB) and percentage change
  FoodPFAS_trade_virtual_flows.csv         "embodied PFAS flows" from source to importing country (ng/day, MB), for trade-flow figures
  FoodPFAS_trade_weighting.xlsx            the three tables above + methods
"""
from pathlib import Path
import re
import sys
import zipfile
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import step6_intake_notrade as s6   # noqa: E402

ROOT = HERE.parents[1]
P = ROOT / "01_Data" / "02_Processed"
TRADE = P / "FAOSTAT_trade_matrix_2020_2022_qty.csv.gz"
FISH = ROOT / "01_Data" / "01_Raw" / "FI_Trade_Partners_2026.1.0"
GLOBAL = P / "FoodPFAS_global_concentration_long.csv"
YEARS = [2020, 2021, 2022]
BW = s6.BW
TWI_DAY = 4.4 / 7

# ---------- Non-fish: traded product → FBS food item (matched in order, first match wins; products not listed are not counted) ----------
MAP = [
    ("Butter, Ghee", r"^butter of|^ghee"),
    ("Milk - Excluding Butter", r"^raw milk of cattle|^skim milk|^whole milk|^cheese|processed cheese|^yoghurt|^cream, fresh|^buttermilk"),
    ("Offals, Edible", r"^edible offal"),
    ("Bovine Meat", r"meat of cattle|meat of buffalo|^bovine meat|beef and veal|sausages.*beef"),
    ("Mutton & Goat Meat", r"meat of sheep|meat of goat"),
    ("Pigmeat", r"meat of pig|^pig meat|sausages.*of pig"),
    ("Poultry Meat", r"meat of chickens|meat of ducks|meat of geese|meat of turkeys|poultry meat preparations"),
    ("Meat, Other", r"horse meat|meat of camels|meat of rabbits|meat of pigeons|^game meat|^other meat n\.e\.c"),
    ("Eggs", r"^hen eggs|^eggs from other birds|^eggs, dried|^eggs, liquid"),
    ("Wheat and products", r"^wheat$|^wheat and meslin flour|^bulgur|^uncooked pasta"),
    ("Rice and products", r"^rice, paddy \(rice milled equivalent\)$"),     # FAOSTAT total for rice (includes milled, broken and husked rice), avoids double counting
    ("Maize and products", r"^maize \(corn\)$|^flour of maize|^green corn|^sweet corn"),
    ("Oats", r"^oats"),
    ("Pulses", r"^beans, dry|^broad beans.*dry|^chick peas|^cow peas|^lentils|^peas, dry|^pigeon peas|^bambara|^lupins|^other pulses|^flour of pulses"),
    ("Starchy Roots", r"^potatoes$|^potatoes, frozen|flakes, granules and pellets of potatoes|^cassava|^sweet potatoes|^yams|^taro|^yautia|^edible roots and tubers|^flour of cassava"),
    ("Vegetables", r"^artichokes|^asparagus|^cabbages|^carrots|^cauliflowers|^chillies.*green|^cucumbers|^eggplants|^green garlic|^leeks|^lettuce|"
                   r"^mushrooms|^canned mushrooms|^dried mushrooms|^okra|^onions|^other beans, green|^peas, green|^broad beans.*green|^pumpkins|"
                   r"^spinach|^string beans|^tomatoes|^paste of tomatoes|^other vegetables|^vegetables frozen|^vegetables preserved|"
                   r"^vegetables, dehydrated|^homogenized vegetable|^cantaloupes|^watermelons"),
    ("Fruits - Excluding Wine", r"^apples|^apple juice|^apricots|^avocados|^bananas|^plantains|^blueberries|^cherries|^sour cherries|^cranberries|"
                                r"^currants|^dates|^figs|^gooseberries|^grapes$|^grape juice|^grapefruit juice|^kiwi|^lemons|^juice of|^lemon juice|"
                                r"^mangoes|^mango pulp|^oranges|^orange juice|^papayas|^peaches|^pears|^persimmons|^pineapple|^plums|^pomelos|^quinces|"
                                r"^raisins|^raspberries|^strawberries|^tangerines|^other citrus|^other fruit|^other tropical|^other stone|^other berries|"
                                r"^fruit prepared|^homogenized cooked fruit|^citrus juice|^cashewapple"),
]
FACTOR = [(r"milk powder|whey powder", 7.6), (r"^cheese|processed cheese", 8.0), (r"condensed", 2.3), (r"evaporated", 2.1),
          (r"^eggs, dried", 4.0), (r"meslin flour", 1.28), (r"uncooked pasta", 1.3)]

# ---------- Fish: ISSCAAP species group → FBS fish item (FAO FBS grouping; anadromous/catadromous fish count as freshwater fish) ----------
def isscaap_to_item(code):
    c = int(code)
    if 11 <= c <= 25:
        return "Freshwater Fish"
    if 31 <= c <= 34:
        return "Demersal Fish"
    if 35 <= c <= 37:
        return "Pelagic Fish"
    if 38 <= c <= 39:
        return "Marine Fish, Other"
    if 41 <= c <= 47:
        return "Crustaceans"
    if c == 57:
        return "Cephalopods"
    if 51 <= c <= 58:
        return "Molluscs, Other"
    return None
FISH_NONFOOD = r"meal|oil|solubles|feed|inedible|non-food|ornamental|skins|shells|waste|fertili|live"   # fish meal, fish oil, ornamental fish, etc.


def m49_to_iso3():
    att = s6.load_att()
    n3 = att.reset_index().dropna(subset=["iso_n3"]).query("iso_n3 != '-99'").set_index("iso_n3").iso3.to_dict()

    def f(m49, name):
        m = str(m49).strip("'").lstrip("0")
        if name == "China, mainland":
            return "CHN"
        if name in ("China, Taiwan Province of", "Taiwan Province of China"):
            return "TWN"
        if name == "China":
            return None          # China total, avoids double counting
        return s6.M49_FIX[m] if m in s6.M49_FIX else n3.get(m.zfill(3))
    return f


def load_trade_nonfish():
    d = pd.read_csv(TRADE, dtype=str)
    d = d[d.Unit.eq("t")].copy()
    d["Value"] = pd.to_numeric(d.Value, errors="coerce").fillna(0)
    low = d.Item.str.lower()
    d["item"] = None
    for item, pat in MAP:
        d.loc[d.item.isna() & low.str.contains(pat, regex=True), "item"] = item
    d["factor"] = 1.0
    for pat, k in FACTOR:
        d.loc[low.str.contains(pat, regex=True), "factor"] = k
    d = d[d.item.notna()]
    f = m49_to_iso3()
    rep = {(m, n): f(m, n) for m, n in d[["Reporter Country Code (M49)", "Reporter Countries"]].drop_duplicates().itertuples(index=False)}
    par = {(m, n): f(m, n) for m, n in d[["Partner Country Code (M49)", "Partner Countries"]].drop_duplicates().itertuples(index=False)}
    d["rep"] = [rep[k] for k in zip(d["Reporter Country Code (M49)"], d["Reporter Countries"])]
    d["par"] = [par[k] for k in zip(d["Partner Country Code (M49)"], d["Partner Countries"])]
    d["t"] = d.Value * d.factor / len(YEARS)
    imp = d[d.Element.eq("Import Quantity")].rename(columns={"rep": "importer", "par": "exporter"})
    exp = d[d.Element.eq("Export Quantity")].rename(columns={"rep": "exporter", "par": "importer"})
    return imp[["importer", "exporter", "item", "t"]], exp[["importer", "exporter", "item", "t"]]


def load_trade_fish():
    q = pd.read_csv(FISH / "TRADE_PARTNERS_QUANTITY.csv", dtype=str)
    q = q[q.PERIOD.astype(int).isin(YEARS) & q["TRADE_FLOW.ALPHA_CODE"].isin(["I", "E"])].copy()
    c = pd.read_csv(FISH / "CL_FI_COMMODITY_ISSCFC.csv", dtype=str)
    c = c[~c.Name_En.str.lower().str.contains(FISH_NONFOOD, regex=True)].dropna(subset=["ISSCAAP"])
    c["item"] = c.ISSCAAP.map(isscaap_to_item)
    q = q.merge(c[["Code", "item"]].dropna(), left_on="COMMODITY.FAO_CODE", right_on="Code")
    g = pd.read_csv(FISH / "CL_FI_COUNTRY_GROUPS.csv", dtype=str)
    iso = g.set_index("UN_Code").ISO3_Code.to_dict()
    q["rep"] = q["COUNTRY_REPORTER.UN_CODE"].map(iso)
    q["par"] = q["COUNTRY_PARTNER.UN_CODE"].map(iso)
    q["t"] = pd.to_numeric(q.VALUE, errors="coerce").fillna(0) / len(YEARS)
    imp = q[q["TRADE_FLOW.ALPHA_CODE"].eq("I")].rename(columns={"rep": "importer", "par": "exporter"})
    exp = q[q["TRADE_FLOW.ALPHA_CODE"].eq("E")].rename(columns={"rep": "exporter", "par": "importer"})
    return imp[["importer", "exporter", "item", "t"]], exp[["importer", "exporter", "item", "t"]]


def partner_shares(imp, exp):
    """Importer reports are used; where an importer reports nothing for a food group, exporter-reported exports (mirror data) are used."""
    imp = imp.dropna(subset=["importer", "exporter"]).groupby(["importer", "exporter", "item"]).t.sum().reset_index()
    exp = exp.dropna(subset=["importer", "exporter"]).groupby(["importer", "exporter", "item"]).t.sum().reset_index()
    reported = set(map(tuple, imp[imp.t > 0][["importer", "item"]].drop_duplicates().values))
    mirror = exp[[(a, b) not in reported for a, b in zip(exp.importer, exp["item"])]]
    m = pd.concat([imp.assign(src="importer"), mirror.assign(src="mirror")])
    m = m[(m.importer != m.exporter) & (m.t > 0)]
    m["share"] = m.t / m.groupby(["importer", "item"]).t.transform("sum")
    return m


def load_fbs_balance():
    with zipfile.ZipFile(s6.FBS_ZIP) as z:
        name = [n for n in z.namelist() if n.endswith("All_Data_(Normalized).csv")][0]
        cols = ["Area Code", "Area Code (M49)", "Area", "Item", "Element", "Year", "Value"]
        chunks = []
        for c in pd.read_csv(z.open(name), encoding="latin1", usecols=cols, chunksize=1_000_000, dtype={"Area Code (M49)": str}):
            chunks.append(c[c.Element.isin(["Production", "Import quantity", "Export quantity"]) & c.Year.isin(YEARS) & (c["Area Code"] < 5000)])
    f = pd.concat(chunks)
    conv = m49_to_iso3()
    f["iso3"] = [conv(m, n) for m, n in zip(f["Area Code (M49)"], f.Area)]
    f = f[f.iso3.notna()]
    f = f.groupby(["iso3", "Item", "Element"]).Value.sum().div(len(YEARS)).unstack(fill_value=0).reset_index()
    f = f.rename(columns={"Item": "item", "Production": "prod", "Import quantity": "imp", "Export quantity": "exp"})
    for col in ["prod", "imp", "exp"]:
        if col not in f:
            f[col] = 0.0
    tot = f["prod"] + f["imp"]
    f["alpha"] = np.where(tot > 0, f["imp"] / tot, 0.0).clip(0, 1)
    return f[["iso3", "item", "prod", "imp", "exp", "alpha"]]


def retail_measured_cells(g):
    """(country, food item) among measured cells where more than half of the sample weight comes from retail markets or total diet studies."""
    x = s6.load_conc()
    x = x[~(x.data_type.eq("official") & x.sampling_strategy.astype(str).str.contains("Selective", case=False))]
    retail = x.sample_source.isin(["retail_market", "total_diet_study"]) | x.sampling_strategy.astype(str).str.contains("total diet|retail|market", case=False)
    x = x.assign(wr=x.w * retail)
    r = x.groupby(["iso3", "item"])[["wr", "w"]].sum()
    r = set(r[r.wr / r.w >= 0.5].index)
    meas = set(map(tuple, g[g.status.eq("Measured")][["iso3", "item"]].drop_duplicates().values))
    # national composite samples (tier 1, food group level) also already contain imported food: all items of that group
    comp = x[(x.tier == 1) & x["item"].isna()][["iso3", "module"]].drop_duplicates()
    comp_items = {(i, it) for i, mo in comp.values for it in s6.ITEMS.get(mo, [])}
    return (r & meas) | comp_items


def main():
    g = pd.read_csv(GLOBAL)
    items = sorted(g["item"].unique())
    conc = g[["iso3", "item", "compound", "LB_ng_g", "MB_ng_g", "UB_ng_g", "CE_ng_g"]].rename(columns=lambda c: c.replace("_ng_g", ""))
    att = s6.load_att()

    print("reading trade data ...")
    i1, e1 = load_trade_nonfish()
    i2, e2 = load_trade_fish()
    sh = partner_shares(pd.concat([i1, i2]), pd.concat([e1, e2]))
    sh = sh[sh["item"].isin(items)]
    print(f"  bilateral trade: {sh.importer.nunique()} importers, {sh.exporter.nunique()} source countries, {len(sh):,} country pairs × food items; "
          f"mirror data {sh.src.eq('mirror').mean() * 100:.1f}%")

    # source-country concentrations: dataset for the 187 countries; otherwise subregional median → global median
    exporters = sorted(set(sh.exporter))
    known = set(conc.iso3)
    extra = [e for e in exporters if e not in known]
    sub_med = conc.join(att.subregion, on="iso3").groupby(["subregion", "item", "compound"])[["LB", "MB", "UB", "CE"]].median()
    glob_med = conc.groupby(["item", "compound"])[["LB", "MB", "UB", "CE"]].median()
    rows = []
    for e in extra:
        s = att.subregion.get(e)
        src = sub_med.loc[s] if s in sub_med.index.get_level_values(0) else glob_med
        rows.append(src.reset_index().assign(iso3=e))
    conc_all = pd.concat([conc] + rows, ignore_index=True)
    print(f"  source countries outside the 187, replaced by the subregional median: {len(extra)} ({', '.join(extra[:15])}{' …' if len(extra) > 15 else ''})")

    # concentration of the imported part
    x = sh.merge(conc_all, left_on=["exporter", "item"], right_on=["iso3", "item"]).drop(columns="iso3")
    for b in ["LB", "MB", "UB", "CE"]:
        x[b] = x[b] * x.share
    imp_conc = x.groupby(["importer", "item", "compound"])[["LB", "MB", "UB", "CE"]].sum().add_prefix("imp_").reset_index()

    # global export-weighted mean concentration (used when an importer has no source country in the bilateral matrices)
    ex_tot = sh.groupby(["exporter", "item"]).t.sum().reset_index()
    w = ex_tot.merge(conc_all, left_on=["exporter", "item"], right_on=["iso3", "item"])
    world = w.groupby(["item", "compound"]).apply(lambda d: pd.Series({f"world_{b}": np.average(d[b], weights=d.t) for b in ["LB", "MB", "UB", "CE"]}),
                                                  include_groups=False).reset_index()

    bal = load_fbs_balance()
    fbs = s6.load_fbs()
    fbs = fbs[fbs["item"].isin(items)]
    d = conc.merge(bal, on=["iso3", "item"], how="left").merge(imp_conc.rename(columns={"importer": "iso3"}), on=["iso3", "item", "compound"], how="left")
    d = d.merge(world, on=["item", "compound"], how="left").merge(fbs[["iso3", "item", "g_day"]], on=["iso3", "item"], how="left")
    d["alpha"] = d.alpha.fillna(0)
    d["g_day"] = d.g_day.fillna(0)
    d["imp_source"] = np.where(d.imp_MB.notna(), "Bilateral trade", np.where(d.alpha > 0, "Global export-weighted mean", "No imports"))
    rm = retail_measured_cells(g)
    d["retail_measured"] = [(a, b) in rm for a, b in zip(d.iso3, d["item"])]
    print(f"  country × food item with retail/total diet measurements: {len(rm)} (not converted for trade in scenario S1)")
    for b in ["LB", "MB", "UB", "CE"]:
        ic = d[f"imp_{b}"].fillna(d[f"world_{b}"])
        d[f"imp_{b}"] = ic
        d[f"eff_{b}"] = (1 - d.alpha) * d[b] + d.alpha * ic.fillna(d[b])
        d[f"effS1_{b}"] = np.where(d.retail_measured, d[b], d[f"eff_{b}"])
    d = d.drop(columns=[c for c in d.columns if c.startswith("world_")])

    # intake (EDI, ng/kg bw/day)
    out = []
    for b in ["LB", "MB", "UB", "CE"]:
        d[f"EDI_notrade_{b}"] = d[b] * d.g_day / BW
        d[f"EDI_trade_{b}"] = d[f"eff_{b}"] * d.g_day / BW
        d[f"EDI_tradeS1_{b}"] = d[f"effS1_{b}"] * d.g_day / BW
    ci = d.groupby("iso3")[[c for c in d.columns if c.startswith("EDI_")]].sum().reset_index()
    for b in ["LB", "MB", "UB", "CE"]:
        ci[f"change_{b}_pct"] = (ci[f"EDI_trade_{b}"] / ci[f"EDI_notrade_{b}"] - 1) * 100
        ci[f"changeS1_{b}_pct"] = (ci[f"EDI_tradeS1_{b}"] / ci[f"EDI_notrade_{b}"] - 1) * 100
    gi = d.drop_duplicates(["iso3", "item"]).assign(imp_g=lambda t: t.alpha * t.g_day).groupby("iso3").agg(g=("g_day", "sum"), gi=("imp_g", "sum"))
    ci["import_share_diet_pct"] = ci.iso3.map(gi.gi / gi.g * 100)
    gl = pd.read_excel(P / "FoodPFAS_global_concentration_dataset.xlsx", sheet_name="Intake by country")[["iso3", "grade", "continent"]]
    ci = gl.merge(ci, on="iso3", how="right")

    # embodied PFAS flows: source country → importing country, ng/day (whole country, MB, sum of EFSA-4)
    pop = None
    try:
        with zipfile.ZipFile(s6.FBS_ZIP) as z:
            name = [n for n in z.namelist() if n.endswith("All_Data_(Normalized).csv")][0]
            pp = []
            for c in pd.read_csv(z.open(name), encoding="latin1", usecols=["Area Code", "Area Code (M49)", "Area", "Item", "Year", "Value"],
                                 chunksize=1_000_000, dtype={"Area Code (M49)": str}):
                pp.append(c[c.Item.eq("Population") & c.Year.isin(YEARS) & (c["Area Code"] < 5000)])   # element Total Population - Both sexes, in thousands
            pp = pd.concat(pp)
            conv = m49_to_iso3()
            pp["iso3"] = [conv(m, n) for m, n in zip(pp["Area Code (M49)"], pp.Area)]
            pop = pp.dropna(subset=["iso3"]).groupby("iso3").Value.mean() * 1000   # thousands → persons
    except Exception as e:   # noqa: BLE001
        print("  failed to read population:", e)
    # national annual intake (kg/yr) = EDI (ng/kg bw/day) × body weight × population × 365 / 10^12; population is the FBS mean of 2020–2022
    if pop is not None:
        ci["population"] = ci.iso3.map(pop)
        for scen in ["notrade", "trade", "tradeS1"]:
            for b in ["LB", "MB", "UB", "CE"]:
                ci[f"total_{scen}_{b}_kg_yr"] = ci[f"EDI_{scen}_{b}"] * BW * ci.population * 365 / 1e12
        ci.to_csv(P / "FoodPFAS_trade_intake_country.csv", index=False, encoding="utf-8-sig")
        print(f"  national annual intake (LB, without trade): global total {ci.total_notrade_LB_kg_yr.sum():.0f} kg/yr; "
              f"largest {ci.nlargest(3, 'total_notrade_LB_kg_yr')[['iso3', 'total_notrade_LB_kg_yr']].round(0).values.tolist()}")
    sm = conc_all.groupby(["iso3", "item"]).MB.sum()            # sum of EFSA-4
    fl = sh.merge(d.drop_duplicates(["iso3", "item"])[["iso3", "item", "alpha", "g_day"]], left_on=["importer", "item"], right_on=["iso3", "item"])
    fl["conc_MB_sum"] = [sm.get((e, i), np.nan) for e, i in zip(fl.exporter, fl["item"])]
    sc = conc_all.groupby(["iso3", "item"]).CE.sum()            # sum of EFSA-4, central estimate (used for Fig. 2, C and D)
    fl["conc_CE_sum"] = [sc.get((e, i), np.nan) for e, i in zip(fl.exporter, fl["item"])]
    fl["g_day_imported_per_cap"] = fl.g_day * fl.alpha * fl.share
    if pop is not None:
        fl["pop"] = fl.importer.map(pop)
        fl["PFAS_ng_day_total"] = fl.g_day_imported_per_cap * fl.conc_MB_sum * fl["pop"]
    fl = fl[["importer", "exporter", "item", "src", "share", "alpha", "g_day_imported_per_cap", "conc_MB_sum", "conc_CE_sum"] +
            (["pop", "PFAS_ng_day_total"] if pop is not None else [])]

    keep = ["iso3", "item", "compound", "LB", "MB", "UB", "prod", "imp", "exp", "alpha", "imp_source", "imp_LB", "imp_MB", "imp_UB", "imp_CE",
            "CE", "eff_LB", "eff_MB", "eff_UB", "eff_CE", "retail_measured", "effS1_LB", "effS1_MB", "effS1_UB", "effS1_CE", "g_day"]
    d[keep].to_csv(P / "FoodPFAS_trade_conc_country_item.csv", index=False, encoding="utf-8-sig")
    ci.to_csv(P / "FoodPFAS_trade_intake_country.csv", index=False, encoding="utf-8-sig")
    fl.to_csv(P / "FoodPFAS_trade_virtual_flows.csv", index=False, encoding="utf-8-sig")
    with pd.ExcelWriter(P / "FoodPFAS_trade_weighting.xlsx") as w:
        pd.DataFrame({"Methods": [l for l in __doc__.strip().splitlines()]}).to_excel(w, sheet_name="Methods", index=False)
        ci.round(4).to_excel(w, sheet_name="Intake_trade_vs_notrade", index=False)
        d[keep].round(5).to_excel(w, sheet_name="Country_food_conc", index=False)
        fl.sort_values("PFAS_ng_day_total" if pop is not None else "share", ascending=False).head(50000).to_excel(w, sheet_name="Embodied_PFAS_flows_top50k", index=False)

    # summary
    print(f"\n  {ci.iso3.nunique()} countries; median import share of the diet {ci.import_share_diet_pct.median():.1f}%")
    print(f"  median EDI (LB, ng/kg bw/day): without trade {ci.EDI_notrade_LB.median():.3f}, with trade {ci.EDI_trade_LB.median():.3f}; "
          f"countries above TWI/7 (0.63): without trade {(ci.EDI_notrade_LB > TWI_DAY).sum()}, with trade {(ci.EDI_trade_LB > TWI_DAY).sum()}")
    print("  distribution of percentage change (LB):", ci.change_LB_pct.describe(percentiles=[.1, .5, .9]).round(1).to_dict())
    print(f"  scenario S1: median EDI {ci.EDI_tradeS1_LB.median():.3f}, countries above 0.63 {(ci.EDI_tradeS1_LB > TWI_DAY).sum()}; "
          f"median change {ci.changeS1_LB_pct.median():.1f}%")
    print(d.drop_duplicates(["iso3", "item"]).groupby("imp_source").size().to_dict())


if __name__ == "__main__":
    main()
