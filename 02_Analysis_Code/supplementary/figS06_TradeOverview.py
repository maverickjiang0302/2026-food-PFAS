# Supplementary Figure: food and PFAS in international food trade, 2020-2022.
#   a, food-group composition of traded food (by mass) and of traded PFAS
#   b, PFAS exported and imported by the 15 countries with the largest PFAS trade (exports + imports)
#   c, import share of each country's diet against the change in its EDI caused by trade
# Inputs: 01_Data/02_Processed/FoodPFAS_global_concentration_long.csv, FoodPFAS_trade_conc_country_item.csv,
#         FoodPFAS_trade_intake_country.csv, FoodPFAS_trade_virtual_flows.csv
# Output: 04_Figures/FigS06_TradeOverview.png/.pdf and FigS06_TradeOverview_source_data.xlsx

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "axes.labelsize": 9, "legend.fontsize": 8, "pdf.fonttype": 42})
INK, MUTED, GRID = "#0b0b0b", "#6f6d68", "#e4e2dc"
EXP, IMP = "#3a6ea5", "#4f9a6b"

GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
ORDER = ["Fish & seafood", "Meat & offal", "Vegetables", "Fruits", "Eggs", "Cereals", "Milk", "Roots & pulses"]
COLOR = dict(zip(ORDER, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]))
CONT = ["Europe", "Asia", "Oceania", "North America", "Africa", "South America"]
CCOL = dict(zip(CONT, ["#2f5d8a", "#c0504d", "#7a9a3a", "#8064a2", "#d18f2b", "#3f9a9a"]))
NAME = {"CHN": "China", "DEU": "Germany", "USA": "USA", "NLD": "Netherlands", "JPN": "Japan", "ESP": "Spain",
        "FRA": "France", "ITA": "Italy", "GBR": "UK", "BEL": "Belgium", "POL": "Poland", "KOR": "South Korea",
        "NOR": "Norway", "RUS": "Russia", "IND": "India", "DNK": "Denmark", "VNM": "Viet Nam", "THA": "Thailand",
        "CAN": "Canada", "PRT": "Portugal", "BRA": "Brazil", "IDN": "Indonesia", "TUR": "Türkiye", "SWE": "Sweden",
        "AUS": "Australia", "NZL": "New Zealand", "PER": "Peru", "CHL": "Chile", "ISL": "Iceland", "AUT": "Austria",
        "IRL": "Ireland", "EGY": "Egypt", "MAR": "Morocco", "SVN": "Slovenia", "LUX": "Luxembourg", "QAT": "Qatar",
        "MEX": "Mexico", "SAU": "Saudi Arabia", "PHL": "Philippines", "MYS": "Malaysia", "HKG": "Hong Kong, China", "SYC": "Seychelles", "BHS": "Bahamas"}

g7 = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
fl = pd.read_csv(P / "FoodPFAS_trade_virtual_flows.csv")
mod = g7.drop_duplicates("item").set_index("item").module
cont = g7.drop_duplicates("iso3").set_index("iso3").continent

# PFAS in each flow, at the exporter's domestic concentration (sum of the four compounds)
ce = g7.groupby(["iso3", "item"]).CE_ng_g.sum()
fl["C"] = [ce.get((e, i), np.nan) for e, i in zip(fl.exporter, fl["item"])]
fl["C"] = fl.C.fillna(fl.conc_CE_sum)
fl["Mt"] = fl.g_day_imported_per_cap * fl["pop"] * 365 / 1e12
fl["kg"] = fl.Mt * fl.C                                    # Mt x ng/g = kg
fl["group"] = fl["item"].map(mod).map(GROUP)

mass_g = fl.groupby("group").Mt.sum().reindex(ORDER)
pfas_g = fl.groupby("group").kg.sum().reindex(ORDER)
comp = pd.DataFrame({"Food mass": mass_g / mass_g.sum() * 100, "PFAS": pfas_g / pfas_g.sum() * 100})

exp_kg = fl.groupby("exporter").kg.sum()
imp_kg = fl.groupby("importer").kg.sum()
tr = pd.DataFrame({"exports": exp_kg, "imports": imp_kg}).fillna(0)
tr["total"] = tr.exports + tr.imports
top = tr.nlargest(15, "total")

it = tc.drop_duplicates(["iso3", "item"])
imp_share = (it.alpha.fillna(0) * it.g_day).groupby(it.iso3).sum() / it.g_day.groupby(it.iso3).sum() * 100
chg = (cty.EDI_trade_CE / cty.EDI_notrade_CE - 1) * 100
sc = pd.DataFrame({"import_share_pct": imp_share, "EDI_change_pct": chg, "population": cty.population,
                   "continent": cont.reindex(cty.index)}).dropna()

fig = plt.figure(figsize=(180 / 25.4, 160 / 25.4))
axA = fig.add_axes([0.09, 0.56, 0.19, 0.38])
axB = fig.add_axes([0.575, 0.56, 0.40, 0.38])
axC = fig.add_axes([0.09, 0.07, 0.87, 0.37])

# ---- a: two stacked columns ----
bottom = np.zeros(2)
for gname in ORDER:
    v = comp.loc[gname].values
    axA.bar([0, 1], v, bottom=bottom, width=0.62, color=COLOR[gname], edgecolor="white", linewidth=0.5, zorder=2)
    for x, b, vi in zip([0, 1], bottom, v):
        if vi >= 6:
            axA.text(x, b + vi / 2, f"{vi:.0f}", ha="center", va="center", fontsize=7.5, color="white")
    bottom += v
axA.set_xticks([0, 1], [f"Food\n{mass_g.sum():.0f} Mt", f"PFAS\n{pfas_g.sum():.0f} kg"])
axA.set_ylim(0, 100); axA.set_yticks([0, 25, 50, 75, 100])
axA.set_ylabel("Share of traded total (%)")
axA.set_xlim(-0.5, 1.5)
for s in ["top", "right"]:
    axA.spines[s].set_visible(False)
axA.tick_params(axis="x", length=0)
axA.legend(handles=[Patch(fc=COLOR[g], label=g) for g in ORDER[::-1]], loc="center left", bbox_to_anchor=(1.0, 0.5),
           frameon=False, fontsize=7.5, handlelength=1, handletextpad=0.4, labelspacing=0.5)

# ---- b: butterfly ----
y = np.arange(len(top))[::-1]
axB.barh(y, -top.exports.values, height=0.68, color=EXP, zorder=2)
axB.barh(y, top.imports.values, height=0.68, color=IMP, zorder=2)
for yi, (iso, r) in zip(y, top.iterrows()):
    axB.text(-r.exports - 0.15, yi, f"{r.exports:.1f}", ha="right", va="center", fontsize=7.5, color=MUTED)
    axB.text(r.imports + 0.15, yi, f"{r.imports:.1f}", ha="left", va="center", fontsize=7.5, color=MUTED)
axB.set_xlim(-12, 12); axB.set_xticks([-12, -6, 0, 6, 12], ["12", "6", "0", "6", "12"])
axB.set_yticks(y, [NAME.get(i, i) for i in top.index]); axB.set_ylim(-0.6, len(top) - 0.4)
axB.tick_params(axis="y", length=0, pad=2)
axB.set_xlabel("PFAS in traded food (kg yr$^{-1}$)")
axB.axvline(0, color=GRID, lw=0.6, zorder=1)
for s in ["top", "right", "left"]:
    axB.spines[s].set_visible(False)
axB.text(-6, len(top) - 0.1, "Exports", ha="center", va="bottom", fontsize=8.5, color=EXP, fontweight="bold")
axB.text(6, len(top) - 0.1, "Imports", ha="center", va="bottom", fontsize=8.5, color=IMP, fontweight="bold")

# ---- c: import share vs EDI change ----
axC.axhspan(-25, 25, color="#f2f1ec", zorder=0)
axC.axhline(0, color=MUTED, lw=0.6, zorder=1)
for k in CONT:
    d = sc[sc.continent == k]
    axC.scatter(d.import_share_pct, d.EDI_change_pct, s=8 + 80 * np.sqrt(d.population / sc.population.max()),
                color=CCOL[k], alpha=0.8, edgecolor="white", linewidth=0.4, zorder=3, label=k)
lab = list(sc.EDI_change_pct.nlargest(4).index) + list(sc.EDI_change_pct.nsmallest(3).index) + ["CHN", "USA", "DEU", "NZL"]
for iso in dict.fromkeys(lab):
    r = sc.loc[iso]
    off = {"BHS": (-6, -11), "LUX": (4, -9)}.get(iso, (4, 3))
    axC.annotate(NAME.get(iso, iso), (r.import_share_pct, r.EDI_change_pct), xytext=off, textcoords="offset points",
                 ha="right" if iso == "BHS" else "left",
                 fontsize=7.5, color=INK)
axC.set_xlim(0, 100); axC.set_xticks([0, 20, 40, 60, 80, 100])
axC.set_ylim(-100, 400); axC.set_yticks([-100, 0, 100, 200, 300, 400])
axC.set_xlabel("Imports as a share of food supply (%)")
axC.set_ylabel("Change in EDI due to trade (%)")
axC.text(99, 27, "±25%", ha="right", va="bottom", fontsize=7.5, color=MUTED)
for s in ["top", "right"]:
    axC.spines[s].set_visible(False)
axC.legend(loc="upper left", frameon=False, ncol=3, fontsize=8, markerscale=1.0, columnspacing=1.0, handletextpad=0.3)

fig.text(0.008, 0.975, "A", fontsize=10, fontweight="bold", va="top")
fig.text(0.455, 0.975, "B", fontsize=10, fontweight="bold", va="top")
fig.text(0.008, 0.475, "C", fontsize=10, fontweight="bold", va="top")

fig.savefig(OUT / "FigS06_TradeOverview.png", dpi=400)
fig.savefig(OUT / "FigS06_TradeOverview.pdf")

with pd.ExcelWriter(OUT / "FigS06_TradeOverview_source_data.xlsx") as wr:
    comp.assign(food_Mt=mass_g, PFAS_kg=pfas_g).to_excel(wr, sheet_name="a_composition")
    top.to_excel(wr, sheet_name="b_top15")
    sc.to_excel(wr, sheet_name="c_country")
