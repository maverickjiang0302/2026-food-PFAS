"""figS12_ModelValidation.py -- fig. S12: ten-fold cross-validation of the interval-censored regression
used to fill missing concentrations (step7). Observed versus predicted concentrations of the four PFAS compounds (log10 ng g-1 wet weight)
for country x food item x compound cells with almost all samples above the limit of detection, when the cell is left out
(a; the country still has data on other foods) and when the whole country is left out (b; as for countries without any
measurement). Solid line: 1:1; dashed lines: factor of two; n and the share within a factor of two are given in each panel.
Input : 01_Data/02_Processed/FoodPFAS_global_concentration_cv_predictions.csv (02_Analysis_Code/intake/step7_global_concentration.py)
Output: 04_Figures/FigS12_ModelValidation.png, .pdf
        04_Figures/FigS12_ModelValidation_source_data.xlsx
"""
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt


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
STEM = os.path.join(FIGS, "FigS12_ModelValidation")
SOURCE_XLSX = os.path.join(FIGS, "FigS12_ModelValidation_source_data.xlsx")
INK = "#0b0b0b"
COL = {"PFOS": "#0d3a75", "PFOA": "#1f66bf", "PFNA": "#4a8fe0", "PFHxS": "#9ec5f4"}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})

d = pd.read_csv(os.path.join(PROC, "FoodPFAS_global_concentration_cv_predictions.csv"))
d = d[d.exact.astype(bool)].copy()
lo, hi = np.floor(min(d.y.min(), d[["cv_pred_food", "cv_pred_country"]].min().min())), \
    np.ceil(max(d.y.max(), d[["cv_pred_food", "cv_pred_country"]].max().max()))

fig, axes = plt.subplots(1, 2, figsize=(180 / 25.4, 92 / 25.4))
fig.subplots_adjust(left=0.08, right=0.985, bottom=0.25, top=0.93, wspace=0.25)
for ax, col, letter in zip(axes, ["cv_pred_food", "cv_pred_country"], ["a", "b"]):
    for k, cc in COL.items():
        q = d[d.compound == k]
        ax.scatter(q[col], q.y, s=9, color=cc, ec="white", lw=0.2, label=k, zorder=3)
    ax.plot([lo, hi], [lo, hi], color=INK, lw=0.7, zorder=2)
    for s in [-np.log10(2), np.log10(2)]:
        ax.plot([lo, hi], [lo + s, hi + s], color=INK, lw=0.6, ls=(0, (3, 2)), zorder=2)
    e = (d[col] - d.y).abs()
    ax.text(0.04, 0.96, f"n = {len(d)}\nwithin 2×: {100 * (e <= np.log10(2)).mean():.0f}%", transform=ax.transAxes,
            va="top", ha="left")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xticks(np.arange(lo, hi + 0.5, 1))
    ax.set_yticks(np.arange(lo, hi + 0.5, 1))
    ax.set_aspect("equal")
    ax.set_xlabel("Predicted, log$_{10}$ (ng g$^{-1}$)")
    ax.set_ylabel("Observed, log$_{10}$ (ng g$^{-1}$)")
    ax.text(-0.2, 1.03, str(letter).upper(), transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.53, 0.0), ncol=4, frameon=False, fontsize=9, markerscale=1.6,
           handletextpad=0.2)

fig.savefig(STEM + ".pdf")
fig.savefig(STEM + ".png", dpi=300)
with pd.ExcelWriter(SOURCE_XLSX) as w:
    d[["iso3", "item", "compound", "n", "y", "cv_pred_food", "cv_pred_country"]].rename(
        columns={"y": "observed_log10_ng_g", "cv_pred_food": "predicted_leave_cell_out", "cv_pred_country": "predicted_leave_country_out"}
    ).round(4).to_excel(w, sheet_name="FigS12", index=False)
print("saved", STEM + ".pdf")
