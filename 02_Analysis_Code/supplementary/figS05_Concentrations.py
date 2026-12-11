# Supplementary Figure: ΣPFAS concentrations in the food that people eat, by continent and food group,
# and the compounds that make up intake (with trade).
#   a, consumption-weighted mean ΣPFAS concentration (ng g-1 wet weight) by continent and food group;
#      each food at its trade-weighted concentration, weighted by national food supply x population
#   b, share of PFOS, PFOA, PFNA and PFHxS in global intake from each food group
# Inputs: 01_Data/02_Processed/FoodPFAS_global_concentration_long.csv, FoodPFAS_trade_conc_country_item.csv,
#         FoodPFAS_trade_intake_country.csv
# Output: 04_Figures/FigS05_Concentrations.png/.pdf and FigS05_Concentrations_source_data.xlsx

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.labelsize": 9, "ytick.labelsize": 9, "pdf.fonttype": 42})
INK, MUTED = "#0b0b0b", "#898781"

GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
ORDER = ["Fish & seafood", "Eggs", "Roots & pulses", "Vegetables", "Meat & offal", "Fruits", "Milk", "Cereals"]
CONT = ["Europe", "Asia", "North America", "Oceania", "Africa", "South America"]
CMP = ["PFOS", "PFOA", "PFNA", "PFHxS"]
CCOL = dict(zip(CMP, ["#1f4e79", "#4f8fc0", "#9cc3df", "#c9b38a"]))

g7 = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
cont = g7.drop_duplicates("iso3").set_index("iso3").continent

c = tc.merge(g7[["iso3", "item", "compound", "module"]].drop_duplicates(), on=["iso3", "item", "compound"])
c["group"] = c.module.map(GROUP)
c["cont"] = c.iso3.map(cont)
c["w"] = c.g_day * c.iso3.map(cty.population)            # food eaten, g/day summed over people
c["ng"] = c.eff_CE * c.w                                  # PFAS eaten, ng/day

items = c.drop_duplicates(["iso3", "item"])
def mean_conc(key):
    num = c.groupby([key, "group"]).ng.sum()
    den = items.groupby([key, "group"]).w.sum()
    return (num / den).unstack().reindex(columns=ORDER)
H = mean_conc("cont").reindex(CONT)
H.loc["World"] = (c.groupby("group").ng.sum() / items.groupby("group").w.sum()).reindex(ORDER)
allf = pd.Series({k: c[c.cont == k].ng.sum() / items[items.cont == k].w.sum() for k in CONT})
allf["World"] = c.ng.sum() / items.w.sum()

comp = c.groupby(["group", "compound"]).ng.sum().unstack().reindex(index=ORDER, columns=CMP)
comp.loc["All foods"] = comp.sum()
comp = comp.div(comp.sum(axis=1), axis=0) * 100

fig = plt.figure(figsize=(180 / 25.4, 115 / 25.4))
axA = fig.add_axes([0.13, 0.27, 0.47, 0.53])
axCb = fig.add_axes([0.13, 0.12, 0.40, 0.028])

# ---- a: heatmap ----
bins = [0, 0.015, 0.03, 0.06, 0.12, 0.25, 0.5]
cmap = ListedColormap(["#f4f1e8", "#dce9e4", "#b5d6d0", "#7fb6b6", "#4c8f9e", "#235f7c", "#0f3a55"])
norm = BoundaryNorm(bins + [1.2], cmap.N)
M = np.column_stack([H.values, allf.reindex(H.index).values])
cols = ORDER + ["All foods"]
im = axA.imshow(M, cmap=cmap, norm=norm, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M[i, j]
        axA.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.5,
                 color="white" if v >= 0.25 else INK, fontweight="bold" if j == len(cols) - 1 else "normal")
axA.set_xticks(range(len(cols)), cols, rotation=40, ha="right", fontsize=9)
axA.xaxis.tick_top(); axA.tick_params(axis="x", labeltop=True, labelbottom=False, length=0)
plt.setp(axA.get_xticklabels(), rotation=45, ha="left", rotation_mode="anchor")
axA.set_yticks(range(len(H.index)), H.index, fontsize=9)
axA.tick_params(axis="y", length=0)
axA.set_xticks(np.arange(-0.5, len(cols)), minor=True)
axA.set_yticks(np.arange(-0.5, len(H.index)), minor=True)
axA.grid(which="minor", color="white", lw=1.2)
axA.tick_params(which="minor", length=0)
axA.axvline(len(cols) - 1.5, color=INK, lw=0.8)
axA.axhline(len(H.index) - 1.5, color=INK, lw=0.8)
for s in axA.spines.values():
    s.set_visible(False)
cb = fig.colorbar(im, cax=axCb, orientation="horizontal", ticks=bins + [1.2])
cb.ax.set_xticklabels(["0", "0.015", "0.03", "0.06", "0.12", "0.25", "0.5", "1.2"], fontsize=7.5)
cb.set_label("Mean ΣPFAS concentration in food eaten (ng g$^{-1}$ wet weight)", fontsize=9)
cb.outline.set_linewidth(0.4); cb.ax.tick_params(length=2)

# ---- b: compound composition, one donut per food group ----
labels = list(comp.index)
ncol = 3
for n, gname in enumerate(labels):
    r, q = divmod(n, ncol)
    ax = fig.add_axes([0.665 + q * 0.112, 0.60 - r * 0.215, 0.10, 0.17])
    v = comp.loc[gname, CMP].values
    ax.pie(v, colors=[CCOL[k] for k in CMP], startangle=90, counterclock=False,
           wedgeprops=dict(width=0.38, edgecolor="white", linewidth=0.6))
    ax.text(0, 0, f"{v[0]:.0f}%", ha="center", va="center", fontsize=7.5, color=CCOL["PFOS"], fontweight="bold")
    ax.set_title(gname, fontsize=8, pad=1, fontweight="bold" if gname == "All foods" else "normal")
    ax.set_aspect("equal")
fig.legend(handles=[Patch(fc=CCOL[k], label=k) for k in CMP], loc="lower center", bbox_to_anchor=(0.83, 0.02),
           ncol=4, frameon=False, fontsize=8, handlelength=1, columnspacing=0.8, handletextpad=0.4)
fig.text(0.83, 0.115, "Center: share of PFOS", ha="center", fontsize=7.5, color=MUTED)

fig.text(0.01, 0.95, "A", fontsize=10, fontweight="bold", va="top")
fig.text(0.635, 0.95, "B", fontsize=10, fontweight="bold", va="top")

fig.savefig(OUT / "FigS05_Concentrations.png", dpi=400)
fig.savefig(OUT / "FigS05_Concentrations.pdf")

with pd.ExcelWriter(OUT / "FigS05_Concentrations_source_data.xlsx") as wr:
    H.assign(**{"All foods": allf}).to_excel(wr, sheet_name="a_mean_conc_ng_g")
    comp.to_excel(wr, sheet_name="b_compound_share_pct")
