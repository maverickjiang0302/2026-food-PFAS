# Supplementary Figure: contribution of food groups to dietary ΣPFAS intake (with trade).
#   a, each food group's share of global food supply (by mass) against its share of global PFAS intake;
#      bubble area, mean ΣPFAS concentration of the food eaten
#   b, share of the population-weighted EDI from each food group, by continent and for the world (bubble area)
#   c, per-capita EDI of every country by continent (dots), with the population-weighted continental EDI (bar)
# Inputs: 01_Data/02_Processed/FoodPFAS_global_concentration_long.csv, FoodPFAS_trade_conc_country_item.csv,
#         FoodPFAS_trade_intake_country.csv
# Output: 04_Figures/FigS04_FoodGroups.png/.pdf and FigS04_FoodGroups_source_data.xlsx

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "xtick.labelsize": 9, "ytick.labelsize": 9,
                     "axes.labelsize": 9, "legend.fontsize": 8, "pdf.fonttype": 42})
INK, MUTED, GRID = "#0b0b0b", "#6f6d68", "#e4e2dc"
TWI = 4.4 / 7
BW = 65.0

GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
ORDER = ["Fish & seafood", "Meat & offal", "Vegetables", "Fruits", "Eggs", "Cereals", "Milk", "Roots & pulses"]
COLOR = dict(zip(ORDER, ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]))
CONT = ["Europe", "Asia", "Oceania", "North America", "Africa", "South America"]
CCOL = dict(zip(CONT, ["#2f5d8a", "#c0504d", "#7a9a3a", "#8064a2", "#d18f2b", "#3f9a9a"]))

g7 = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
pop = cty.population
cont = g7.drop_duplicates("iso3").set_index("iso3").continent

c = tc.merge(g7[["iso3", "item", "compound", "module"]].drop_duplicates(), on=["iso3", "item", "compound"])
c["group"] = c.module.map(GROUP)
c["pop"] = c.iso3.map(pop)
c["kg"] = c.eff_CE * c.g_day * c["pop"] * 365 / 1e12
items = c.drop_duplicates(["iso3", "item"])
food_t = (items.g_day * items["pop"]).groupby(items.group).sum()
pfas_kg = c.groupby("group").kg.sum()
share_food = food_t / food_t.sum() * 100
share_pfas = pfas_kg / pfas_kg.sum() * 100
conc_mean = pfas_kg * 1e12 / 365 / food_t

num = c.assign(k=c.iso3.map(cont)).groupby(["k", "group"]).kg.sum().unstack().reindex(columns=ORDER).fillna(0)
comp = num.div(num.sum(axis=1), axis=0) * 100
comp.loc["World"] = (pfas_kg / pfas_kg.sum() * 100).reindex(ORDER).values
comp = comp.loc[CONT + ["World"]]
edi_cont = num.sum(axis=1) * 1e12 / 365 / BW / pop.groupby(cont.reindex(pop.index)).sum()
edi_cont["World"] = pfas_kg.sum() * 1e12 / 365 / BW / pop.sum()

fig = plt.figure(figsize=(180 / 25.4, 175 / 25.4))
axA = fig.add_axes([0.085, 0.585, 0.36, 0.375])
axB = fig.add_axes([0.655, 0.585, 0.30, 0.375])
axC = fig.add_axes([0.085, 0.075, 0.87, 0.385])

# ---- a: share of food vs share of PFAS ----
axA.plot([0, 30], [0, 30], color=MUTED, lw=0.7, ls=(0, (3, 2)), zorder=1)
axA.text(27.5, 29.3, "1:1", fontsize=8, color=MUTED, ha="right")
for gname in ORDER:
    axA.scatter(share_food[gname], share_pfas[gname], s=conc_mean[gname] * 500, color=COLOR[gname], alpha=0.85,
                edgecolor="white", linewidth=0.8, zorder=3)
OFF = {"Fish & seafood": (2.0, 0.0, "left"), "Vegetables": (-1.0, 1.4, "right"), "Cereals": (0.0, 1.6, "center"),
       "Roots & pulses": (1.1, 0.0, "left"), "Fruits": (1.1, 0.4, "left"), "Milk": (0.6, -1.3, "left"),
       "Meat & offal": (-1.3, 0.6, "right"), "Eggs": (1.4, -0.3, "left")}
for gname in ORDER:
    dx, dy, ha = OFF[gname]
    axA.text(share_food[gname] + dx, share_pfas[gname] + dy, gname, fontsize=8, color=INK, ha=ha, va="center")
axA.set_xlim(0, 30); axA.set_ylim(0, 30)
axA.set_xticks([0, 10, 20, 30]); axA.set_yticks([0, 10, 20, 30])
axA.set_xlabel("Share of food supply by mass (%)")
axA.set_ylabel("Share of PFAS intake (%)")
for s in ["top", "right"]:
    axA.spines[s].set_visible(False)
for k, lab in [(0.05, "0.05"), (0.2, "0.2"), (0.8, "0.8")]:
    axA.scatter([], [], s=k * 500, color="#bdbbb4", label=lab)
axA.legend(title="Mean conc. (ng g$^{-1}$)", loc="upper left", bbox_to_anchor=(0.02, 0.77), frameon=False, labelspacing=0.9, borderpad=0.2,
           title_fontsize=8, handletextpad=1.2, scatterpoints=1)

# ---- b: bubble matrix ----
for i, k in enumerate(comp.index):
    for j, gname in enumerate(ORDER):
        v = comp.loc[k, gname]
        axB.scatter(j, i, s=v * 14, color=COLOR[gname], edgecolor="white", linewidth=0.5, zorder=3)
        if v >= 20:
            axB.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=7, color="white", zorder=4)
    axB.text(len(ORDER) - 0.2, i, f"{edi_cont[k]:.2f}", va="center", fontsize=8.5,
             fontweight="bold" if k == "World" else "normal")
axB.text(len(ORDER) - 0.2, -0.75, "EDI", fontsize=8, color=MUTED, va="center")
axB.axhline(len(comp) - 1.5, color=GRID, lw=0.8, zorder=1)
axB.set_xticks(range(len(ORDER)), ORDER, rotation=45, ha="right", rotation_mode="anchor")
axB.set_yticks(range(len(comp)), comp.index)
axB.get_yticklabels()[-1].set_fontweight("bold")
axB.set_xlim(-0.6, len(ORDER) - 0.4); axB.set_ylim(len(comp) - 0.5, -0.5)
axB.tick_params(length=0)
for s in axB.spines.values():
    s.set_visible(False)
for x in range(len(ORDER)):
    axB.axvline(x, color=GRID, lw=0.4, zorder=1)
for v, lab in [(10, "10%"), (25, "25%"), (40, "40%")]:
    axB.scatter([], [], s=v * 14, color="#bdbbb4", label=lab)
axB.legend(title="Share of EDI", loc="upper center", bbox_to_anchor=(0.5, -0.36), ncol=3, frameon=False,
           title_fontsize=8, columnspacing=1.5, handletextpad=0.6)

# ---- c: country EDI by continent ----
rng = np.random.default_rng(7)
for i, k in enumerate(CONT):
    d = cty[cont.reindex(cty.index) == k]
    x = i + rng.uniform(-0.28, 0.28, len(d))
    sz = 6 + 90 * np.sqrt(d.population / pop.max())
    axC.scatter(x, d.EDI_trade_CE, s=sz, color=CCOL[k], alpha=0.75, edgecolor="white", linewidth=0.4, zorder=3)
    m = edi_cont[k]
    axC.plot([i - 0.36, i + 0.36], [m, m], color=INK, lw=1.6, zorder=4)
    axC.text(i + 0.40, m, f"{m:.2f}", va="center", fontsize=8, color=INK)
    for iso, v in d.EDI_trade_CE.nlargest(2).items():
        xi = x[list(d.index).index(iso)]
        axC.annotate(iso, (xi, v), xytext=(4, 2), textcoords="offset points", fontsize=7.5, color=MUTED)
axC.axhline(TWI, color=INK, lw=0.7, ls=(0, (3, 2)), zorder=2)
axC.text(-0.55, TWI + 0.2, "Tolerable level", ha="left", va="bottom", fontsize=8)
axC.set_xticks(range(len(CONT)), [f"{k}\n(n = {(cont.reindex(cty.index) == k).sum()})" for k in CONT])
axC.set_xlim(-0.6, len(CONT) - 0.4)
axC.set_ylim(0, 12); axC.set_yticks([0, 3, 6, 9, 12])
axC.set_ylabel("EDI (ng kg$^{-1}$ bw day$^{-1}$)")
axC.yaxis.grid(True, color=GRID, lw=0.5, zorder=0)
for s in ["top", "right"]:
    axC.spines[s].set_visible(False)
axC.tick_params(axis="x", length=0)
h = [Line2D([], [], marker="o", ls="", color="#9b9993", markersize=m, label=l)
     for m, l in [(3, "10 million"), (6, "100 million"), (11, "1 billion")]]
h.append(Line2D([], [], color=INK, lw=1.6, label="Population-weighted EDI"))
axC.legend(handles=h, loc="upper right", frameon=False, ncol=4, title="Population", title_fontsize=8, columnspacing=1.2)

fig.text(0.008, 0.975, "A", fontsize=10, fontweight="bold", va="top")
fig.text(0.50, 0.975, "B", fontsize=10, fontweight="bold", va="top")
fig.text(0.008, 0.475, "C", fontsize=10, fontweight="bold", va="top")

fig.savefig(OUT / "FigS04_FoodGroups.png", dpi=400)
fig.savefig(OUT / "FigS04_FoodGroups.pdf")

with pd.ExcelWriter(OUT / "FigS04_FoodGroups_source_data.xlsx") as wr:
    pd.DataFrame({"share_food_supply_pct": share_food, "share_PFAS_intake_pct": share_pfas, "PFAS_kg_yr": pfas_kg,
                  "mean_conc_ng_g": conc_mean}).reindex(ORDER).to_excel(wr, sheet_name="a_global")
    comp.assign(EDI=edi_cont.reindex(comp.index)).to_excel(wr, sheet_name="b_continent_share_pct")
    cty[["population", "EDI_trade_CE"]].assign(continent=cont.reindex(cty.index)).to_excel(wr, sheet_name="c_country_EDI")
