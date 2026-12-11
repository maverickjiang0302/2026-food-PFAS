"""figS03_ContinentBounds.py -- fig. S3: population-weighted estimated daily intake (EDI) of ΣPFAS
by continent under the three treatments of non-detects, no trade adjustment (a) and with trade (b): lower bound (non-detects = 0),
central estimate (interval-censored regression; error bar = 95% uncertainty interval from 1,000 Monte Carlo draws) and upper
bound (non-detects = limit of detection). Dashed line: tolerable level, the EFSA tolerable weekly intake expressed per day (0.63).
Input : 01_Data/02_Processed/FoodPFAS_MC_intake_continent.csv (02_Analysis_Code/intake/step9_montecarlo.py)
Output: 04_Figures/FigS03_ContinentBounds.png, .pdf
        04_Figures/FigS03_ContinentBounds_source_data.xlsx
"""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def project_root(path):
    """Project folder P3_Food_PFAS: the first folder above this script that contains 01_Data."""
    p = os.path.dirname(os.path.abspath(path))
    while not os.path.isdir(os.path.join(p, "01_Data")):
        if os.path.dirname(p) == p:
            raise FileNotFoundError("project folder with 01_Data not found above " + path)
        p = os.path.dirname(p)
    return p


PROJ = project_root(__file__)
PROC = os.path.join(PROJ, "01_Data", "02_Processed")
FIGS = os.path.join(PROJ, "04_Figures")
STEM = os.path.join(FIGS, "FigS03_ContinentBounds")
SOURCE_XLSX = os.path.join(FIGS, "FigS03_ContinentBounds_source_data.xlsx")
TWI = 4.4 / 7
INK = "#0b0b0b"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})

r = pd.read_csv(os.path.join(PROC, "FoodPFAS_MC_intake_continent.csv")).set_index("region")
order = r.drop("World").EDI_notrade_CE.sort_values().index.tolist()[::-1] + ["World"]
r = r.loc[order[::-1]]
y = np.arange(len(r))

fig, axes = plt.subplots(1, 2, figsize=(180 / 25.4, 80 / 25.4), sharey=True)
fig.subplots_adjust(left=0.13, right=0.985, bottom=0.30, top=0.92, wspace=0.08)
vmax = max(r[[f"EDI_{s}_UB" for s in ["notrade", "trade"]]].max().max(), r[[f"EDI_{s}_p97.5" for s in ["notrade", "trade"]]].max().max())
step = next(s for s in [1, 2, 5] if vmax / s <= 6)
lim = step * np.ceil(vmax / step)
for ax, sc, letter in zip(axes, ["notrade", "trade"], ["a", "b"]):
    ax.hlines(y, r[f"EDI_{sc}_LB"], r[f"EDI_{sc}_UB"], color="#d4e6fa", lw=3.0, zorder=1)
    ax.scatter(r[f"EDI_{sc}_LB"], y, marker="|", s=60, color="#4a8fe0", lw=1.2, zorder=3)
    ax.scatter(r[f"EDI_{sc}_UB"], y, marker="|", s=60, color="#4a8fe0", lw=1.2, zorder=3)
    ce = r[f"EDI_{sc}_CE"].values
    ax.errorbar(ce, y, xerr=[ce - r[f"EDI_{sc}_p2.5"].values, r[f"EDI_{sc}_p97.5"].values - ce], fmt="o", ms=4.5,
                mfc="#0d3a75", mec="white", mew=0.5, ecolor=INK, elinewidth=0.7, capsize=2, capthick=0.7, zorder=4)
    ax.axvline(TWI, color=INK, lw=0.7, ls=(0, (3, 2)), zorder=0)
    ax.set_xlim(0, lim)
    ax.set_xticks(np.arange(0, lim + step / 2, step))
    ax.set_ylim(-0.6, len(r) - 0.4)
    ax.set_yticks(y)
    ax.set_yticklabels(r.index)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("EDI (ng kg$^{-1}$ bw day$^{-1}$)")
    ax.text(-0.02 if letter == "b" else -0.27, 1.03, str(letter).upper(), transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.legend(handles=[Line2D([], [], marker="|", ls="none", color="#4a8fe0", ms=8, mew=1.2, label="Lower and upper bound"),
                    Line2D([], [], marker="o", ls="-", color=INK, lw=0.7, mfc="#0d3a75", mec="white", ms=5,
                           label="Central estimate (95% uncertainty interval)")],
           loc="lower center", bbox_to_anchor=(0.55, 0.0), ncol=2, frameon=False, fontsize=9)

fig.savefig(STEM + ".pdf")
fig.savefig(STEM + ".png", dpi=300)
with pd.ExcelWriter(SOURCE_XLSX) as w:
    r.round(4).to_excel(w, sheet_name="FigS03")
print("saved", STEM + ".pdf")
