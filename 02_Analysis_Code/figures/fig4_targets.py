# Figure 4. Regulating domestic food, imported food or one food group: intensity needed for each country to bring dietary
# PFAS intake to the tolerable level (central estimates, 2020-2022, with trade).
# The EDI with trade of a country is the sum over food groups of a domestic part and an imported part. A policy cuts the PFAS
# concentration of part of the diet by an intensity v (0-100%, steps of 1%); the rest of the diet is unchanged:
#   a, domestic regulation: the domestic part of every food group;
#   b, trade regulation: the imported part of every food group;
#   c-d, one food group (fish and seafood; meat and offal): its domestic and its imported part.
# Each map shows the lowest v at which the EDI is at or below the tolerable level (TWI/7); red, not reached even at 100%.
# The other six food groups and the share of the world population at or below the level against v are in
# Supplementary Fig. 8.
# Inputs: 01_Data/02_Processed/FoodPFAS_trade_conc_country_item.csv, FoodPFAS_trade_intake_country.csv,
#         FoodPFAS_global_concentration_long.csv; 01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
# Output: 04_Figures/Fig4_targets.pdf / .png and Fig4_targets_source_data.xlsx
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch, Rectangle
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "xtick.major.size": 2, "ytick.major.size": 2})
BW = 65.0
TOL = 4.4 / 7
INK, MUTED, BORDER = "#0b0b0b", "#5a5a5a", "#ffffff"
GRID = np.round(np.arange(0, 1.0001, 0.01), 2)

# ---------------- data ----------------
g = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
mod = g.drop_duplicates("item").set_index("item").module
t = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
d = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
d = d[d.iso3.isin(t.index)]
s = d.groupby(["iso3", "item"]).agg(CE=("CE", "sum"), imp=("imp_CE", "sum"), alpha=("alpha", "first"),
                                    g=("g_day", "first")).reset_index()
s["alpha"] = s.alpha.fillna(0)
G8 = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables", "Fruits": "Fruits",
      "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
ORDER = ["Fish & seafood", "Meat & offal", "Vegetables", "Fruits", "Eggs", "Cereals", "Milk", "Roots & pulses"]
GCOL = {"Fish & seafood": "#2a78d6", "Meat & offal": "#eb6834", "Vegetables": "#1baf7a", "Fruits": "#eda100", "Eggs": "#e87ba4",
        "Cereals": "#008300", "Milk": "#6250d6", "Roots & pulses": "#e34948"}          # food-group colours of Fig. 1
GRP = s["item"].map(mod).map(G8).values
assert pd.notna(GRP).all()
ISO = t.index
w = t.population
DOM = (((1 - s.alpha) * s.CE * s.g) / BW).groupby([s.iso3.values, GRP]).sum().unstack().reindex(index=ISO, columns=ORDER).fillna(0)
IMP = ((s.alpha * s.imp * s.g) / BW).groupby([s.iso3.values, GRP]).sum().unstack().reindex(index=ISO, columns=ORDER).fillna(0)
E0 = (DOM + IMP).sum(axis=1)
assert np.allclose(E0, t.EDI_trade_CE, rtol=1e-3)

# part of the EDI that each policy cuts
PART = {"Domestic": DOM.sum(axis=1), "Imported": IMP.sum(axis=1), **{f_: DOM[f_] + IMP[f_] for f_ in ORDER}}
KEYS = ["Domestic", "Imported", "Fish & seafood", "Meat & offal"]     # panels a-d
RUNS = {k: np.vstack([(E0 - v * PART[k]).values for v in GRID]) for k in KEYS}      # EDI by intensity (rows) and country


def needed(E):
    """first intensity on the grid at which E <= TOL; nan if never."""
    ok = E <= TOL + 1e-12
    return np.where(ok.any(axis=0), GRID[np.argmax(ok, axis=0)], np.nan)


NEED_C = pd.DataFrame({k: needed(v) for k, v in RUNS.items()}, index=ISO)
SHARE = {k: np.array([w.values[v[i] <= TOL + 1e-12].sum() / w.sum() * 100 for i in range(len(GRID))]) for k, v in RUNS.items()}
for k in KEYS:
    nr = NEED_C[k].isna()
    print(f"{k:15s} not reached {nr.sum():3d} countries {w[nr].sum() / w.sum() * 100:5.1f}% pop | pop at or below at 25/50/75/100%:",
          [round(SHARE[k][i], 1) for i in (25, 50, 75, 100)])
print("current share at or below:", round(SHARE["Domestic"][0], 1))

# ---------------- layout (mm) ----------------
FW = 180
mapw = 85.0
maph = mapw * 145 / 360
XS = [3.0, 92.0]
TOP, PITCH = 5.0, maph + 5.0
FH = TOP + 2 * PITCH + 5
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))
# sequential ramp of Fig. 5 (ColorBrewer YlGnBu); classes of 20%
RAMP = LinearSegmentedColormap.from_list("cut", ["#f3f8c0", "#c7e9b4", "#7fcdbb", "#41b6c4", "#1d91c0", "#225ea8", "#253494",
                                                  "#081d58"])
BINS = [0, 0.2, 0.4, 0.6, 0.8, 1.0]
SEQ = [RAMP((2 * k + 1) / 9) for k in range(5)]
MET, NOTR, LAND = "#c9c9c9", "#d7191c", "#f2f2f2"
BLAB = ["Below", "≤20", "20–40", "40–60", "60–80", "80–100", "Not reached"]
BCOL = [MET] + SEQ + [NOTR]


def colour(v):
    if np.isnan(v):
        return NOTR
    if v == 0:
        return MET
    return SEQ[min(int(np.digitize(v, BINS[1:-1], right=True)), 4)]


geo = json.load(open(ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_110m_admin0_countries_simplified.geojson"))
SHAPES = []
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    if iso == "ATA":
        continue
    polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
    SHAPES.append((iso, [np.array(p[0]) for p in polys]))
LET = "abcd"
for n, k in enumerate(KEYS):
    r, c = divmod(n, 2)
    y = TOP + r * PITCH
    ax = fig.add_axes([XS[c] / FW, 1 - (y + maph) / FH, mapw / FW, maph / FH])
    for iso, polys in SHAPES:
        fc = colour(NEED_C[k][iso]) if iso in NEED_C.index else LAND
        for p in polys:
            ax.add_patch(Polygon(p, closed=True, fc=fc, ec=BORDER, lw=0.2))
    ax.set_xlim(-180, 180)
    ax.set_ylim(-60, 85)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.text((XS[c] - 2.5) / FW, 1 - (y - 4.6) / FH, str(LET[n]).upper(), fontsize=10, fontweight="bold", va="top")
fig.legend(handles=[Patch(fc=c, ec="none", label=l) for c, l in zip(BCOL, BLAB)], loc="upper center", ncol=7,
           bbox_to_anchor=(0.5, 1 - (TOP + 2 * PITCH - 3) / FH), frameon=False, fontsize=8, handlelength=1.1,
           columnspacing=1.0, handletextpad=0.4)
fig.savefig(OUT / "Fig4_targets.pdf")
fig.savefig(OUT / "Fig4_targets.png", dpi=300)

with pd.ExcelWriter(OUT / "Fig4_targets_source_data.xlsx") as wr:
    pd.DataFrame({"iso3": ISO, "population": w.values, "EDI_trade": E0.values, "EDI_domestic_part": PART["Domestic"].values,
                  "EDI_imported_part": PART["Imported"].values,
                  **{"cut_needed_" + k: NEED_C[k].values for k in KEYS}}).to_excel(wr, sheet_name="country_cut_needed", index=False)
    pd.DataFrame({"intensity_pct": GRID * 100, **{k: SHARE[k] for k in KEYS}}).to_excel(wr, sheet_name="pop_share_at_or_below",
                                                                                          index=False)
