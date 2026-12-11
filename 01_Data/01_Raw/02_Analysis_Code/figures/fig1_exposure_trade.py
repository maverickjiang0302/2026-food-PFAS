# Figure 1. National and per-capita dietary intake of ΣPFAS and intake by food group, with trade (actual exposure):
#   each food at its trade-weighted concentration, C_eff = (1 - alpha) C_own + alpha sum(s C_partner) (step8 eff_*).
# Inputs (written by 02_Analysis_Code/intake/step7_global_concentration.py and step8_trade_weighting.py):
#   01_Data/02_Processed/FoodPFAS_global_concentration_long.csv
#   01_Data/02_Processed/FoodPFAS_trade_conc_country_item.csv
#   01_Data/02_Processed/FoodPFAS_trade_intake_country.csv
#   01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
# Output: 04_Figures/Fig1_exposure_trade.pdf / .png, and the plotted numbers in Fig1_source_data_trade.csv

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, BoundaryNorm

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"
OUT.mkdir(exist_ok=True)

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42,
                     "hatch.color": "#a8a7a2", "hatch.linewidth": 0.4})
INK, MUTED, NODATA = "#0b0b0b", "#898781", "#e6e5e0"
TWI = 4.4 / 7            # EFSA TWI 4.4 ng/kg bw/week, as a daily value
BW = 65.0                # adult body weight, as in Qiu et al. 2025

# ---------------- data ----------------
# All numbers come from the calibrated global concentration dataset (step7) and its no-trade intake (step8, EDI_trade),
# so Fig. 1 and Fig. 2 use exactly the same concentrations.
g7 = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv")
geo = json.load(open(ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_110m_admin0_countries_simplified.geojson"))

# eight food groups (roots and pulses folded together so the colour order stays at eight)
GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
ORDER = ["Fish & seafood", "Meat & offal", "Vegetables", "Fruits", "Eggs", "Cereals", "Milk", "Roots & pulses"]
COLOR = dict(zip(ORDER, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]))
NAME = {"AUS": "Australia", "AUT": "Austria", "BEL": "Belgium", "CHN": "China", "CYP": "Cyprus", "CZE": "Czechia",
        "DEU": "Germany", "DNK": "Denmark", "FRA": "France", "GBR": "United Kingdom", "GRC": "Greece", "IRL": "Ireland",
        "ITA": "Italy", "MYS": "Malaysia", "NOR": "Norway", "NZL": "New Zealand", "SVN": "Slovenia", "SWE": "Sweden",
        "USA": "United States", "JPN": "Japan", "KOR": "Korea", "CAN": "Canada"}

conc = tc.merge(g7[["iso3", "item", "compound", "module", "status"]], on=["iso3", "item", "compound"], how="left")
conc["group"] = conc.module.map(GROUP)
conc["EDI_CE"] = conc.eff_CE * conc.g_day / BW        # with trade: trade-weighted concentration (step8 eff_CE)
conc["EDI_UB"] = conc.eff_UB * conc.g_day / BW
# per country: diet concentration = sum(conc x supply) / sum(supply), ΣPFAS sum
per_item = conc.groupby(["iso3", "item"]).agg(LB=("LB", "sum"), UB=("UB", "sum"), g=("g_day", "first")).reset_index()
diet = per_item.groupby("iso3").apply(lambda d: pd.Series({"diet_conc_LB_ng_g": (d.LB * d.g).sum() / d.g.sum(),
                                                           "diet_conc_UB_ng_g": (d.UB * d.g).sum() / d.g.sum()}),
                                      include_groups=False)
cty = cty.join(diet, on="iso3")
main = cty[cty.grade.eq("A")].sort_values("EDI_trade_CE").reset_index(drop=True)
iso_main = main.iso3.tolist()
partial = set(cty.iso3[cty.grade.eq("B")])

# a food group counts as "measured" when the country has its own ΣPFAS measurements for that group
# (either for the FBS item itself, or for the group as a whole, e.g. a survey reporting "fish" without species)
OWN = {"Measured", "Modeled (same food group measured in country)"}
it = conc.groupby(["iso3", "group", "item"]).agg(c=("LB", "sum"), g=("g_day", "first"),
                                                  own=("status", lambda s: s.isin(OWN).any())).reset_index()
grp = it.groupby(["iso3", "group"]).apply(lambda d: pd.Series({"conc_LB": np.average(d.c, weights=d.g) if d.g.sum() > 0 else d.c.mean(),
                                                              "own": d.own.any()}), include_groups=False).reset_index()
contrib = conc.groupby(["iso3", "group"]).EDI_CE.sum().unstack().reindex(columns=ORDER).fillna(0)

# ---------------- figure layout ----------------
fig = plt.figure(figsize=(180 / 25.4, 150 / 25.4))
axA = fig.add_axes([0.06, 0.52, 0.92, 0.455])   # the equal-aspect map fills this box exactly (360° × 145°)
axB = fig.add_axes([0.14, 0.07, 0.61, 0.385])


# ---------------- a: national annual intake (fill) and per-capita daily intake (dots), with trade ----------------
# fill = total ΣPFAS eaten by the whole population in a year (kg yr-1, central estimate) = EDI x 65 kg x population x 365;
# dots = per-capita EDI (ng kg-1 bw day-1, central estimate), drawn at the centroid of each country's largest polygon.
# Lower- and upper-bound versions are in the Supplementary Information (Fig. S1).
# Countries without FAOSTAT food balance sheets are left blank. Layout of the map and legends follows Qiu et al. 2025 Fig. 1A.
binsA = [0, 0.1, 0.5, 1, 5, 10, 1e9]
blues = ["#d4e6fa", "#b0d0f5", "#7fb2ee", "#4a8fe0", "#1f66bf", "#0d3a75"]
cmapA, normA = ListedColormap(blues), BoundaryNorm(binsA, len(blues))
total = dict(zip(cty.iso3, cty.total_trade_CE_kg_yr))
edi = dict(zip(cty.iso3, cty.EDI_trade_CE))
binsD = [0, 0.63, 1, 1.5, 2, 3, 1e9]                 # tolerable level 0.63 as the first class limit
dcol = ["#fff1e0", "#fdc58c", "#fd9644", "#e8590c", "#b33a04", "#6b1f02"]   # dots: one orange hue, light → dark, grows with size
dsize = [6, 11, 17, 25, 36, 52]
LAND, BORDER = "white", "#9a9a9a"


def centroid(ring):
    x, y = ring[:, 0], ring[:, 1]
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    A = cr.sum() / 2
    if A == 0:
        return x.mean(), y.mean(), 0.0
    return ((x + np.roll(x, -1)) * cr).sum() / (6 * A), ((y + np.roll(y, -1)) * cr).sum() / (6 * A), abs(A)


cent = {}
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    if iso == "ATA":
        continue
    polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
    fc = cmapA(normA(total[iso])) if iso in total else LAND
    best = None
    for poly in polys:
        ring = np.array(poly[0])
        axA.add_patch(Polygon(ring, closed=True, fc=fc, ec=BORDER, lw=0.3))
        cx, cy, ar = centroid(ring)
        if best is None or ar > best[2]:
            best = (cx, cy, ar)
    cent[iso] = best[:2]
cent.update({"MLT": (14.5, 35.9), "SGP": (103.8, 1.35), "SYC": (55.5, -4.6), "BHS": (-77.3, 25.0), "MUS": (57.5, -20.2),
             "USA": (-98.5, 39.5), "CAN": (-100, 56), "NOR": (9.5, 61.5), "FRA": (2.4, 46.6)})
for iso, v in sorted(edi.items(), key=lambda kv: kv[1]):
    if iso in cent:
        k = int(np.digitize(v, binsD[1:-1]))
        axA.scatter(*cent[iso], s=dsize[k], color=dcol[k], ec="#5a5a5a", lw=0.35, zorder=3)
axA.set_xlim(-180, 180)
axA.set_ylim(-60, 85)
axA.set_aspect("equal")
axA.set_xticks([])
axA.set_yticks([])
for sp in axA.spines.values():
    sp.set_visible(False)                  # maps without frame or graticule labels
# fill legend, lower left
lgA = axA.legend(handles=[Patch(fc=c, ec="none", label=l) for c, l in
                          zip(blues, ["< 0.1", "0.1–0.5", "0.5–1", "1–5", "5–10", "> 10"])],
                 title="PFAS intake\n(kg yr$^{-1}$)", loc="lower left", bbox_to_anchor=(0.005, 0.01), frameon=False,
                 fontsize=9, title_fontsize=9, handlelength=1.2, handleheight=0.9, labelspacing=0.2, alignment="left")
axA.add_artist(lgA)
# dot legend, lower right (one row, as in Qiu et al. 2025)
hD = [Line2D([], [], ls="none", marker="o", ms=np.sqrt(sz), mfc=col, mec="#5a5a5a", mew=0.35, label=l)
      for sz, col, l in zip(dsize, dcol, ["< 0.63", "0.63–1", "1–1.5", "1.5–2", "2–3", "> 3"])]
axA.legend(handles=hD, title="EDI (ng kg$^{-1}$ bw day$^{-1}$)", loc="lower center", bbox_to_anchor=(0.60, 0.01), ncol=6,
           frameon=False, fontsize=9, title_fontsize=9, handletextpad=0.2, columnspacing=0.8)

# ---------------- b: population-weighted EDI by continent and food group (as Qiu et al. 2025 Fig. 2B) ----------------
# per-capita EDI of each food group, averaged over the countries of a continent with population as weight; all 188 countries
CONT = ["Africa", "Asia", "Europe", "North America", "Oceania", "South America"]
pw = contrib.join(cty.set_index("iso3")[["continent", "population", "EDI_trade_UB"]])
rows = {}
for k in CONT + ["World"]:
    q = pw if k == "World" else pw[pw.continent == k]
    w = q.population / q.population.sum()
    rows[k] = pd.concat([q[ORDER].mul(w, axis=0).sum(), pd.Series({"UB": (q.EDI_trade_UB * w).sum(),
                                                                   "n": len(q), "pop_million": q.population.sum() / 1e6})])
cont = pd.DataFrame(rows).T
order = cont.drop("World")[ORDER].sum(axis=1).sort_values().index.tolist() + ["World"]
cont = cont.loc[order[::-1]]
yb = np.arange(len(cont))
left = np.zeros(len(cont))
for g in ORDER:
    axB.barh(yb, cont[g].values, left=left, height=0.62, color=COLOR[g], ec="white", lw=0.4, label=g)
    left += cont[g].values
mc = pd.read_csv(P / "FoodPFAS_MC_intake_continent.csv").set_index("region").reindex(cont.index)
axB.errorbar(left, yb, xerr=[left - mc["EDI_trade_p2.5"].values, mc["EDI_trade_p97.5"].values - left], fmt="none",
             ecolor=INK, elinewidth=0.7, capsize=2, capthick=0.7, zorder=4)     # 95% uncertainty interval (Monte Carlo, step9)
vmax = max(left.max(), mc["EDI_trade_p97.5"].max())
step = next(s_ for s_ in [0.5, 1, 2, 5] if vmax / s_ <= 6)
xmax = step * np.ceil(vmax / step) + step                # one extra step of room for the donuts
axB.axvline(TWI, color=INK, lw=0.8, ls=(0, (3, 2)))   # EFSA TWI / 7 (explained in the caption)
axB.set_xlim(0, xmax)
axB.set_xticks(np.arange(0, xmax + step / 2, step))
axB.set_ylim(-0.6, len(cont) - 0.4)
axB.set_yticks(yb)
axB.set_yticklabels(cont.index)
axB.tick_params(axis="y", length=0)
axB.set_xlabel("EDI (ng kg$^{-1}$ bw day$^{-1}$)")
for sp in axB.spines.values():          # full frame, no grid lines
    sp.set_visible(True)
    sp.set_linewidth(0.6)
# donuts: share of the EDI by food group in the ten largest economies (centre: ISO3 and EDI, central estimate)
# the ten largest economies by nominal GDP (IMF World Economic Outlook, 2025; ranking as compiled by StatisticsTimes,
# 19 Dec 2025), in rank order
top10 = ["USA", "CHN", "DEU", "JPN", "IND", "GBR", "FRA", "ITA", "RUS", "CAN"]
FW, FH = fig.get_size_inches()
D = 10.5 / 25.4                                     # donut diameter, inches (kept inside the plot frame)
bx, by, bw, bh = axB.get_position().bounds
x0b, x1b = axB.get_xlim()
y0b, y1b = axB.get_ylim()
# donut centres in data units of panel b: right of every error bar, in the empty space above the Asia/Europe/World bars
nb = len(cont)
row_y = [nb - 1.35, nb - 3.12]                     # between the top two rows, and around the 3rd row
col_x = np.linspace(xmax * 0.555, xmax * 0.94, 5)
for k, iso in enumerate(top10):
    r, cidx = divmod(k, 5)
    cx = bx + bw * (col_x[cidx] - x0b) / (x1b - x0b)
    cy = by + bh * (row_y[r] - y0b) / (y1b - y0b)
    ax_d = fig.add_axes([cx - D / FW / 2, cy - D / FH / 2, D / FW, D / FH])
    v = contrib.loc[iso, ORDER].clip(lower=0).values
    ax_d.pie(v, colors=[COLOR[g] for g in ORDER], startangle=90, counterclock=False,
             wedgeprops=dict(width=0.17, ec="white", lw=0.4))
    ax_d.text(0, 0.25, iso, ha="center", va="center", fontsize=9)
    ax_d.text(0, -0.25, f"{edi[iso]:.1f}", ha="center", va="center", fontsize=9)
    ax_d.set_aspect("equal")
    ax_d.set_xlim(-1.02, 1.02)
    ax_d.set_ylim(-1.02, 1.02)
axB.legend(handles=[Patch(fc=COLOR[g], ec="none", label=g) for g in ORDER], loc="center left", bbox_to_anchor=(1.015, 0.5),
           frameon=False, fontsize=9, handlelength=1.0, handleheight=0.9, labelspacing=0.3)

# panel letters on one vertical line (figure coordinates)
fig.text(0.008, 0.985, "A", fontsize=10, fontweight="bold", va="top", ha="left")
fig.text(0.008, 0.49, "B", fontsize=10, fontweight="bold", va="top", ha="left")

fig.savefig(OUT / "Fig1_exposure_trade.pdf")
fig.savefig(OUT / "Fig1_exposure_trade.png", dpi=600)

# ---------------- source data ----------------
cont.round(4).to_csv(OUT / "Fig1_source_data_trade.csv", encoding="utf-8-sig")
dn = contrib.loc[top10, ORDER].copy()
dn.insert(0, "EDI_trade_CE", [edi[i] for i in top10])
dn.insert(1, "total_trade_CE_kg_yr", [total[i] for i in top10])
dn.round(4).to_csv(OUT / "Fig1b_donut_source_data_trade.csv", encoding="utf-8-sig")
cty[["iso3", "grade", "continent", "population", "EDI_trade_CE", "EDI_trade_LB", "EDI_trade_UB", "total_trade_CE_kg_yr",
     "total_trade_LB_kg_yr", "total_trade_UB_kg_yr"]].round(4).to_csv(OUT / "Fig1a_source_data_all_countries_trade.csv", index=False,
                                                                     encoding="utf-8-sig")
print(f"saved {OUT / 'Fig1_exposure_trade.pdf'}")
print(cont.round(3).to_string())
