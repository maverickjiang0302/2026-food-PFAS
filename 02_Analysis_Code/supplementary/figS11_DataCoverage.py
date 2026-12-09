"""figS11_DataCoverage.py -- fig. S11: measurement coverage of the concentration database. Fill: data grade
of each country (A, own measurements for >= 50% of consumption and >= 5 food groups; B, some own measurements; C, no own
measurement, all concentrations modelled). Dots: number of ΣPFAS concentration records used for the country (after cleaning).
Countries without FAOSTAT food balance sheets are left blank.
Input : 01_Data/02_Processed/FoodPFAS_trade_intake_country.csv (02_Analysis_Code/intake/step8_trade_weighting.py)
        01_Data/02_Processed/FoodPFAS_intake_data_coverage.csv (02_Analysis_Code/intake/step6_intake_notrade.py)
        01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
Output: 04_Figures/FigS11_DataCoverage.png, .pdf
        04_Figures/FigS11_DataCoverage_source_data.xlsx
"""
import json
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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
STEM = os.path.join(FIGS, "FigS11_DataCoverage")
SOURCE_XLSX = os.path.join(FIGS, "FigS11_DataCoverage_source_data.xlsx")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})
GRADE = {"A": "#1f66bf", "B": "#7fb2ee", "C": "#d4e6fa"}
BORDER = "#9a9a9a"
DB = [0, 10, 100, 1000, 1e9]
DS = [8, 20, 40, 70]
DL = ["< 10", "10–100", "100–1,000", "> 1,000"]

c = pd.read_csv(os.path.join(PROC, "FoodPFAS_trade_intake_country.csv"))
cov = pd.read_csv(os.path.join(PROC, "FoodPFAS_intake_data_coverage.csv"))
c = c.merge(cov[["iso3", "n_values", "n_datasets"]], on="iso3", how="left")
geo = json.load(open(GEO))
grade = dict(zip(c.iso3, c.grade))
nrec = dict(zip(c.iso3, c.n_values.fillna(0)))


def centroid(ring):
    x, y = ring[:, 0], ring[:, 1]
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    a = cr.sum() / 2
    if a == 0:
        return x.mean(), y.mean(), 0.0
    return ((x + np.roll(x, -1)) * cr).sum() / (6 * a), ((y + np.roll(y, -1)) * cr).sum() / (6 * a), abs(a)


fig = plt.figure(figsize=(180 / 25.4, 88 / 25.4))
ax = fig.add_axes([0.06, 0.06, 0.92, 0.91])
cent = {}
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    if iso == "ATA":
        continue
    polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
    fc = GRADE.get(grade.get(iso), "white")
    best = None
    for poly in polys:
        ring = np.array(poly[0])
        ax.add_patch(Polygon(ring, closed=True, fc=fc, ec=BORDER, lw=0.3))
        cx, cy, ar = centroid(ring)
        if best is None or ar > best[2]:
            best = (cx, cy, ar)
    cent[iso] = best[:2]
cent.update({"MLT": (14.5, 35.9), "SGP": (103.8, 1.35), "USA": (-98.5, 39.5), "CAN": (-100, 56), "NOR": (9.5, 61.5),
             "FRA": (2.4, 46.6)})
for iso, n in nrec.items():
    if n > 0 and iso in cent:
        k = int(np.digitize(n, DB[1:-1]))
        ax.scatter(*cent[iso], s=DS[k], color="#f0995c", ec="#5a5a5a", lw=0.35, zorder=3)
ax.set_xlim(-180, 180)
ax.set_ylim(-60, 85)
ax.set_aspect("equal")
ax.set_xticks([])
ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)                  # maps without frame or graticule labels
n_g = c.grade.value_counts()
lg = ax.legend(handles=[Patch(fc=GRADE[g], ec="none", label=f"{g} ({n_g.get(g, 0)})") for g in "ABC"], title="Data grade",
               loc="lower left", bbox_to_anchor=(0.005, 0.01), frameon=False, fontsize=9, title_fontsize=9, handlelength=1.2,
               handleheight=0.9, labelspacing=0.2, alignment="left")
ax.add_artist(lg)
ax.legend(handles=[Line2D([], [], ls="none", marker="o", ms=np.sqrt(s), mfc="#f0995c", mec="#5a5a5a", mew=0.35, label=l)
                   for s, l in zip(DS, DL)], title="Concentration records", loc="lower center", bbox_to_anchor=(0.60, 0.01),
          ncol=4, frameon=False, fontsize=9, title_fontsize=9, handletextpad=0.2, columnspacing=0.8)

fig.savefig(STEM + ".pdf")
fig.savefig(STEM + ".png", dpi=300)
with pd.ExcelWriter(SOURCE_XLSX) as w:
    c[["iso3", "continent", "grade", "n_values", "n_datasets"]].rename(columns={"n_values": "n_concentration_records"}).to_excel(
        w, sheet_name="FigS11", index=False)
print("saved", STEM + ".pdf")
