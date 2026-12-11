"""figS02_EDIBoundsMaps.py -- fig. S2: per-capita estimated daily intake (EDI) of ΣPFAS by country (with trade),
lower bound (a; non-detects set to zero) and upper bound (b; non-detects set to the limit of detection), no trade adjustment,
65 kg adult. The central estimate is shown in Fig. 1a. Countries without FAOSTAT food balance sheets are left blank.
Input : 01_Data/02_Processed/FoodPFAS_trade_intake_country.csv (02_Analysis_Code/intake/step8_trade_weighting.py)
        01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
Output: 04_Figures/FigS02_EDIBoundsMaps.png, .pdf
        04_Figures/FigS02_EDIBoundsMaps_source_data.xlsx
"""
import json
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch, Polygon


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
GEO = os.path.join(PROJ, "01_Data", "01_Raw", "NaturalEarth", "ne_110m_admin0_countries_simplified.geojson")
STEM = os.path.join(FIGS, "FigS02_EDIBoundsMaps")
SOURCE_XLSX = os.path.join(FIGS, "FigS02_EDIBoundsMaps_source_data.xlsx")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})
BLUES = ["#ffffcc", "#c7e9b4", "#7fcdbb", "#41b6c4", "#2c7fb8", "#253494"]   # same palette as Fig. 2C
BINS = [0, 0.5, 1, 2, 5, 10, 1e9]
LABELS = ["< 0.5", "0.5–1", "1–2", "2–5", "5–10", "> 10"]
BORDER = "#9a9a9a"

c = pd.read_csv(os.path.join(PROC, "FoodPFAS_trade_intake_country.csv"))
geo = json.load(open(GEO))
cmap, norm = ListedColormap(BLUES), BoundaryNorm(BINS, len(BLUES))

fig = plt.figure(figsize=(180 / 25.4, 175 / 25.4))
axes = [fig.add_axes([0.06, 0.525, 0.92, 0.445]), fig.add_axes([0.06, 0.035, 0.92, 0.445])]
for ax, col, letter in zip(axes, ["EDI_trade_LB", "EDI_trade_UB"], ["a", "b"]):
    v = dict(zip(c.iso3, c[col]))
    for f in geo["features"]:
        iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
        if iso == "ATA":
            continue
        polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
        fc = cmap(norm(v[iso])) if iso in v else "white"
        for poly in polys:
            ax.add_patch(Polygon(np.array(poly[0]), closed=True, fc=fc, ec=BORDER, lw=0.3))
    ax.set_xlim(-180, 180)
    ax.set_ylim(-60, 85)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)                  # maps without frame or graticule labels
    ax.legend(handles=[Patch(fc=cc, ec="none", label=l) for cc, l in zip(BLUES, LABELS)],
              title="EDI (ng kg$^{-1}$ bw day$^{-1}$)", loc="lower left", bbox_to_anchor=(0.005, 0.01), frameon=False,
              fontsize=9, title_fontsize=9, handlelength=1.2, handleheight=0.9, labelspacing=0.2, alignment="left")
    fig.text(0.008, ax.get_position().y1 + 0.012, str(letter).upper(), fontsize=10, fontweight="bold", va="top", ha="left")

fig.savefig(STEM + ".pdf")
fig.savefig(STEM + ".png", dpi=300)
with pd.ExcelWriter(SOURCE_XLSX) as w:
    c[["iso3", "grade", "continent", "population", "EDI_trade_LB", "EDI_trade_CE", "EDI_trade_UB"]].round(4).to_excel(
        w, sheet_name="FigS02", index=False)
print("saved", STEM + ".pdf")
