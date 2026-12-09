# Supplementary Figure: traded food, traded PFAS and PFAS concentration of the four key countries (China, the USA,
# Germany and Brazil), 2020-2022.
#   a, food mass imported and exported (Mt yr-1)
#   b, PFAS mass imported and exported (kg yr-1)
#   c, mean sum-of-four PFAS concentration of domestically produced food eaten, imported food and exported food (ng g-1)
# Inputs: 01_Data/02_Processed/FoodPFAS_global_concentration_long.csv, FoodPFAS_trade_conc_country_item.csv,
#         FoodPFAS_trade_intake_country.csv, FoodPFAS_trade_virtual_flows.csv
# Output: 04_Figures/FigS07_KeyCountryTrade.png/.pdf and FigS07_KeyCountryTrade_source_data.xlsx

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
EXP, IMP, DOM = "#3a6ea5", "#4f9a6b", "#b8b5ad"
KEY = ["CHN", "USA", "DEU", "BRA"]
NAME = {"CHN": "China", "USA": "USA", "DEU": "Germany", "BRA": "Brazil"}

g7 = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
fl = pd.read_csv(P / "FoodPFAS_trade_virtual_flows.csv")

ce = g7.groupby(["iso3", "item"]).CE_ng_g.sum()
fl["C"] = [ce.get((e, i), np.nan) for e, i in zip(fl.exporter, fl["item"])]
fl["C"] = fl.C.fillna(fl.conc_CE_sum)
fl["Mt"] = fl.g_day_imported_per_cap * fl["pop"] * 365 / 1e12
fl["kg"] = fl.Mt * fl.C                                   # Mt x ng/g = kg

it = tc.drop_duplicates(["iso3", "item"]).copy()
it["pop"] = it.iso3.map(cty.population)
it["dom_Mt"] = (1 - it.alpha.fillna(0)) * it.g_day * it["pop"] * 365 / 1e12
own = tc.groupby(["iso3", "item"]).CE.sum()
it["dom_kg"] = it.dom_Mt * [own[(a, b)] for a, b in zip(it.iso3, it["item"])]

rows = []
for k in KEY:
    im, ex, d = fl[fl.importer == k], fl[fl.exporter == k], it[it.iso3 == k]
    rows.append({"iso3": k, "import_Mt": im.Mt.sum(), "export_Mt": ex.Mt.sum(), "import_kg": im.kg.sum(),
                 "export_kg": ex.kg.sum(), "domestic_Mt": d.dom_Mt.sum(), "domestic_kg": d.dom_kg.sum()})
T = pd.DataFrame(rows).set_index("iso3")
T["import_conc"] = T.import_kg / T.import_Mt
T["export_conc"] = T.export_kg / T.export_Mt
T["domestic_conc"] = T.domestic_kg / T.domestic_Mt

fig = plt.figure(figsize=(180 / 25.4, 70 / 25.4))
axs = [fig.add_axes([0.14 + i * 0.29, 0.20, 0.225, 0.62]) for i in range(3)]
y = np.arange(len(KEY))[::-1]
h = 0.36

for ax, a, b, xmax, ticks, lab in [(axs[0], "import_Mt", "export_Mt", 90, [0, 30, 60, 90], "Food (Mt yr$^{-1}$)"),
                                   (axs[1], "import_kg", "export_kg", 9, [0, 3, 6, 9], "PFAS (kg yr$^{-1}$)")]:
    ax.barh(y + h / 2, T[a].values, height=h, color=IMP, zorder=2)
    ax.barh(y - h / 2, T[b].values, height=h, color=EXP, zorder=2)
    for yi, va, vb in zip(y, T[a].values, T[b].values):
        fmt = "{:.0f}" if xmax > 10 else "{:.1f}"
        ax.text(va + xmax * 0.015, yi + h / 2, fmt.format(va), va="center", fontsize=7.5, color=MUTED)
        ax.text(vb + xmax * 0.015, yi - h / 2, fmt.format(vb), va="center", fontsize=7.5, color=MUTED)
    ax.set_xlim(0, xmax); ax.set_xticks(ticks)
    ax.set_xlabel(lab)
    ax.set_yticks(y, [NAME[k] for k in KEY] if ax is axs[0] else [""] * len(KEY))
    ax.tick_params(axis="y", length=0)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)

ax = axs[2]
for yi, k in zip(y, KEY):
    vals = T.loc[k, ["domestic_conc", "import_conc", "export_conc"]].values
    ax.plot([vals.min(), vals.max()], [yi, yi], color=GRID, lw=2.2, zorder=1)
    for v, col, mk in zip(vals, [DOM, IMP, EXP], ["s", "o", "o"]):
        ax.scatter(v, yi, s=42, color=col, marker=mk, edgecolor="white", linewidth=0.5, zorder=3)
ax.set_xlim(0, 0.3); ax.set_xticks([0, 0.1, 0.2, 0.3])
ax.set_xlabel("Mean ΣPFAS concentration (ng g$^{-1}$)")
ax.set_yticks(y, [""] * len(KEY)); ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(KEY) - 0.4)
for a_ in axs:
    a_.set_ylim(-0.6, len(KEY) - 0.4)
for s in ["top", "right"]:
    ax.spines[s].set_visible(False)

fig.legend(handles=[Line2D([], [], marker="s", ls="", color=DOM, markersize=6, label="Domestic food eaten"),
                    Line2D([], [], marker="o", ls="", color=IMP, markersize=6, label="Imports"),
                    Line2D([], [], marker="o", ls="", color=EXP, markersize=6, label="Exports")],
           loc="upper center", bbox_to_anchor=(0.55, 1.0), ncol=3, frameon=False, fontsize=8.5)
for i, lab in enumerate("abc"):
    fig.text(0.14 + i * 0.29 - (0.125 if i == 0 else 0.03), 0.86, str(lab).upper(), fontsize=10, fontweight="bold", va="bottom")

fig.savefig(OUT / "FigS07_KeyCountryTrade.png", dpi=400)
fig.savefig(OUT / "FigS07_KeyCountryTrade.pdf")
T.to_excel(OUT / "FigS07_KeyCountryTrade_source_data.xlsx")
print(T.round(3))
