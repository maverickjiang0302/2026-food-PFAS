# Supplementary Figure: where dietary ΣPFAS intake is highest, and which food dominates it (with trade).
#   a, national annual intake as a share of the global total (top 15 countries) and their EDI
#   b, per-capita EDI of the 20 countries with the highest EDI, split by food group
#   c, food group that contributes most to each country's EDI
# Inputs: 01_Data/02_Processed/FoodPFAS_global_concentration_long.csv, FoodPFAS_trade_conc_country_item.csv,
#         FoodPFAS_trade_intake_country.csv; 01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
# Output: 04_Figures/FigS01_TopCountries.png/.pdf and FigS01_TopCountries_source_data.xlsx

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})
INK, MUTED, LAND, BORDER = "#0b0b0b", "#898781", "#e6e5e0", "#ffffff"
TWI = 4.4 / 7
BW = 65.0

GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
ORDER = ["Fish & seafood", "Meat & offal", "Vegetables", "Fruits", "Eggs", "Cereals", "Milk", "Roots & pulses"]
COLOR = dict(zip(ORDER, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]))

g7 = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
geo = json.load(open(ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_110m_admin0_countries_simplified.geojson"))

name = {}
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    name[iso] = f["properties"].get("name", iso)
name.update({"USA": "USA", "GBR": "UK", "KOR": "South Korea", "RUS": "Russia", "IRN": "Iran", "BIH": "Bosnia and Herz.", "HKG": "Hong Kong, China", "MAC": "Macao, China", "COD": "DR Congo",
             "MKD": "North Macedonia", "CZE": "Czechia", "MNE": "Montenegro", "HRV": "Croatia", "ALB": "Albania",
             "TUR": "Türkiye", "BGD": "Bangladesh", "VNM": "Viet Nam", "MLT": "Malta", "CYP": "Cyprus", "SVN": "Slovenia",
             "LUX": "Luxembourg", "ISL": "Iceland", "PRT": "Portugal", "CHN": "China", "IND": "India", "DEU": "Germany"})

c = tc.merge(g7[["iso3", "item", "compound", "module"]].drop_duplicates(), on=["iso3", "item", "compound"])
c["group"] = c.module.map(GROUP)
c["EDI"] = c.eff_CE * c.g_day / BW
edi_g = c.groupby(["iso3", "group"]).EDI.sum().unstack().reindex(columns=ORDER).fillna(0)
total = cty.total_trade_CE_kg_yr
share = (total / total.sum() * 100).sort_values(ascending=False)
top_edi = cty.EDI_trade_CE.sort_values(ascending=False).head(20).index
dominant = edi_g.idxmax(axis=1)

fig = plt.figure(figsize=(180 / 25.4, 185 / 25.4))
axA = fig.add_axes([0.155, 0.60, 0.29, 0.37])
axB = fig.add_axes([0.665, 0.60, 0.31, 0.37])
axC = fig.add_axes([0.02, 0.075, 0.96, 0.405])

# ---- a: share of global intake, top 15 ----
t15 = share.head(15)[::-1]
y = np.arange(len(t15))
axA.barh(y, t15.values, height=0.68, color="#5a7fa8", zorder=2)
for yi, iso in zip(y, t15.index):
    v = t15[iso]
    axA.text(v + 0.8, yi, f"{v:.1f}%", va="center", fontsize=7, color=INK)
axA.set_yticks(y, [name.get(i, i) for i in t15.index], fontsize=8.5)
axA.set_xlim(0, 60); axA.set_xticks([0, 20, 40, 60])
axA.set_xlabel("Share of global dietary intake (%)")
axA.text(0.97, 0.03, f"World total: {total.sum():.0f} kg yr$^{{-1}}$", transform=axA.transAxes, ha="right", fontsize=7.5, color=MUTED)
for s in ["top", "right"]:
    axA.spines[s].set_visible(False)
axA.tick_params(axis="y", length=0)

# ---- b: EDI of top 30 countries by food group ----
d = edi_g.loc[top_edi][::-1]
y = np.arange(len(d))
left = np.zeros(len(d))
for gname in ORDER:
    axB.barh(y, d[gname].values, left=left, height=0.72, color=COLOR[gname], edgecolor="white", linewidth=0.3, zorder=2)
    left += d[gname].values
axB.axvline(TWI, color=INK, lw=0.7, ls=(0, (3, 2)), zorder=3)
axB.set_yticks(y, [name.get(i, i) for i in d.index], fontsize=8.5)
axB.set_xlim(0, 12); axB.set_xticks([0, 3, 6, 9, 12])
axB.set_xlabel("EDI (ng kg$^{-1}$ bw day$^{-1}$)")
axB.set_ylim(-0.6, len(d) - 0.2)
for s in ["top", "right"]:
    axB.spines[s].set_visible(False)
axB.tick_params(axis="y", length=0)
axB.text(TWI, len(d) - 0.1, "Tolerable level", fontsize=7, color=INK, ha="center", va="bottom")

# ---- c: dominant food group map ----
axC.set_xlim(-180, 180); axC.set_ylim(-58, 87); axC.set_aspect("equal"); axC.axis("off")
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    if iso == "ATA":
        continue
    polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
    fc = COLOR[dominant[iso]] if iso in dominant.index else LAND
    for poly in polys:
        axC.add_patch(Polygon(np.array(poly[0]), closed=True, fc=fc, ec=BORDER, lw=0.3))
counts = dominant.value_counts()
handles = [Patch(fc=COLOR[g], ec="none", label=f"{g} ({counts.get(g, 0)})") for g in ORDER if counts.get(g, 0) > 0]
handles.append(Patch(fc=LAND, ec="none", label="Not assessed"))
axC.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.005), frameon=False, fontsize=7.5, ncol=4,
           title="Food group contributing most to the EDI (number of countries)", title_fontsize=7.5, handlelength=1.2, columnspacing=1.2)

# shared food-group legend for b
fig.legend(handles=[Patch(fc=COLOR[g], ec="none", label=g) for g in ORDER], loc="upper center",
           bbox_to_anchor=(0.775, 0.548), ncol=3, frameon=False, fontsize=8, handlelength=1, handletextpad=0.4, columnspacing=0.6)

for ax, lab, dx in [(axA, "a", -0.50), (axB, "b", -0.52)]:
    ax.text(dx, 1.03, str(lab).upper(), transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.text(0.01, 0.49, "C", fontsize=10, fontweight="bold", va="bottom")

fig.savefig(OUT / "FigS01_TopCountries.png", dpi=400)
fig.savefig(OUT / "FigS01_TopCountries.pdf")

with pd.ExcelWriter(OUT / "FigS01_TopCountries_source_data.xlsx") as w:
    pd.DataFrame({"total_kg_yr": total, "share_pct": total / total.sum() * 100}).sort_values("share_pct", ascending=False).to_excel(w, sheet_name="a_share")
    edi_g.loc[top_edi].assign(EDI_total=cty.EDI_trade_CE[top_edi]).to_excel(w, sheet_name="b_top20_EDI")
    pd.DataFrame({"dominant_group": dominant}).join(edi_g).to_excel(w, sheet_name="c_dominant")
