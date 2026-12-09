# Supplementary Figure. World population at or below the tolerable level under every combination of domestic and trade
# regulation of all food (central estimates, 2020-2022, with trade). Domestic regulation cuts the PFAS concentration of
# domestically produced food by d, trade regulation cuts that of imported food by t (0-100%, steps of 1%):
#   EDI(d, t) = domestic part x (1 - d) + imported part x (1 - t).
# Colour, share of the world population with an EDI at or below the tolerable level (TWI/7); lines, 25, 50, 75 and 90%;
# dashed diagonal, equal intensities (Fig. 5a).
# Inputs: 01_Data/02_Processed/FoodPFAS_trade_conc_country_item.csv, FoodPFAS_trade_intake_country.csv,
#         FoodPFAS_global_concentration_long.csv
# Output: 04_Figures/FigS09_CombinedIntensity.pdf / .png and _source_data.xlsx
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch, Rectangle, Circle
from matplotlib.lines import Line2D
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
SINGLE = {"CHN": "China", "JPN": "Japan", "KOR": "South Korea", "IND": "India", "IDN": "Indonesia", "USA": "USA", "CAN": "Canada",
          "MEX": "Mexico", "BRA": "Brazil", "RUS": "Russia", "TUR": "Türkiye", "ZAF": "South Africa", "UKR": "Ukraine"}
SUBN = {"Eastern Asia": "Other Eastern Asia", "Southern Asia": "Other Southern Asia", "South-Eastern Asia": "Southeast Asia",
        "Central Asia": "Central Asia", "Western Asia": "Western Asia", "Northern Europe": "Northern Europe",
        "Western Europe": "Western Europe", "Southern Europe": "Southern Europe", "Eastern Europe": "Eastern Europe",
        "Northern Africa": "Northern Africa", "Western Africa": "Western Africa", "Middle Africa": "Middle Africa",
        "Eastern Africa": "Eastern Africa", "Southern Africa": "Other Southern Africa", "Central America": "Central America",
        "Caribbean": "Caribbean", "South America": "Other South America", "Northern America": "Northern America",
        "Australia and New Zealand": "Oceania", "Melanesia": "Oceania", "Micronesia": "Oceania", "Polynesia": "Oceania"}

# ---------------- data ----------------
g = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
sub = g.drop_duplicates("iso3").set_index("iso3").subregion
con = g.drop_duplicates("iso3").set_index("iso3").continent
mod = g.drop_duplicates("item").set_index("item").module
t = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
d = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
d = d[d.iso3.isin(t.index)]
s = d.groupby(["iso3", "item"]).agg(CE=("CE", "sum"), imp=("imp_CE", "sum"), alpha=("alpha", "first"),
                                    g=("g_day", "first")).reset_index()
s["alpha"] = s.alpha.fillna(0)
G8 = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables", "Fruits": "Fruits",
      "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
GCOL = {"Fish & seafood": "#2a78d6", "Meat & offal": "#eb6834", "Vegetables": "#1baf7a", "Fruits": "#eda100", "Eggs": "#e87ba4",
        "Cereals": "#008300", "Milk": "#6250d6", "Roots & pulses": "#e34948"}          # food-group colours of Fig. 1
GRP = s["item"].map(mod).map(G8).values
assert pd.notna(GRP).all()

ORDER = ["Fish & seafood", "Meat & offal", "Vegetables", "Fruits", "Eggs", "Cereals", "Milk", "Roots & pulses"]
CAP = 0.90
w = t.population
ISO = t.index
dom = (((1 - s.alpha) * s.CE * s.g) / BW).groupby([s.iso3.values, GRP]).sum().unstack()
imp = ((s.alpha * s.imp * s.g) / BW).groupby([s.iso3.values, GRP]).sum().unstack()
EG = (dom.reindex(index=ISO, columns=ORDER).fillna(0) + imp.reindex(index=ISO, columns=ORDER).fillna(0))
E0 = EG.sum(axis=1)
assert np.allclose(E0, t.EDI_trade_CE, rtol=1e-3)


def frontier(eg):
    """food groups from the largest contributor down, and the intensity needed when the first k are regulated (NaN > 100%)."""
    o = eg.sort_values(ascending=False)
    need = eg.sum() - TOL
    if need <= 1e-12:
        return list(o.index), np.zeros(8)
    v = need / o.cumsum().values
    return list(o.index), np.where(v <= 1 + 1e-12, v, np.nan)


def fewest(v, e):
    if e <= TOL + 1e-12:
        return 0
    ok = np.where(v <= CAP + 1e-12)[0]
    return int(ok[0]) + 1 if len(ok) else None


def group(k):
    return "Very hard" if k is None else "Easy" if k <= 1 else "Medium" if k <= 3 else "Hard"


GROUPS = ["Easy", "Medium", "Hard", "Very hard"]
GC = {"Easy": "#4f9a58", "Medium": "#3f7fb8", "Hard": "#d08a1e", "Very hard": "#c0392b"}
CUT_C = ((E0 - TOL) / E0).clip(lower=0)
K_C = pd.Series({i: fewest(frontier(EG.loc[i])[1], E0[i]) for i in ISO}, dtype=object)
GRP_C = K_C.map(group)

reg = pd.Series({i: SINGLE.get(i, SUBN[sub[i]]) for i in ISO})
EG_R = EG.mul(w, axis=0).groupby(reg).sum().div(w.groupby(reg).sum(), axis=0)
E_R = EG_R.sum(axis=1)
FR = {r: frontier(EG_R.loc[r]) for r in EG_R.index}
K_R = pd.Series({r: fewest(FR[r][1], E_R[r]) for r in EG_R.index}, dtype=object)
GRP_R = K_R.map(group)
CUT_R = ((E_R - TOL) / E_R).clip(lower=0)
DOM_R = dom.reindex(index=ISO, columns=ORDER).fillna(0).mul(w, axis=0).groupby(reg).sum().div(w.groupby(reg).sum(), axis=0)
IMP_R = imp.reindex(index=ISO, columns=ORDER).fillna(0).mul(w, axis=0).groupby(reg).sum().div(w.groupby(reg).sum(), axis=0)
STEPS = np.round(np.arange(0.1, 1.0001, 0.1), 1)


def edi_after(d, i, cd, ci):
    return (d * (1 - cd)).sum() + (i * (1 - ci)).sum()


def broad(d, i):
    """at each step, domestic parts in rank order, then imported parts; returns cuts and the last step (None: not reached)."""
    o = (d + i).sort_values(ascending=False).index
    cd, ci = pd.Series(0.0, index=ORDER), pd.Series(0.0, index=ORDER)
    if edi_after(d, i, cd, ci) <= TOL + 1e-12:
        return cd, ci, 0.0
    for L in STEPS:
        for part in (cd, ci):
            for f in o:
                part[f] = L
                if edi_after(d, i, cd, ci) <= TOL + 1e-12:
                    return cd, ci, L
    return cd, ci, None


def targeted(d, i):
    """one food group at a time in rank order, domestic then imported, each up to CAP; returns cuts and groups used."""
    o = (d + i).sort_values(ascending=False).index
    cd, ci = pd.Series(0.0, index=ORDER), pd.Series(0.0, index=ORDER)
    if edi_after(d, i, cd, ci) <= TOL + 1e-12:
        return cd, ci, 0
    for n, f in enumerate(o, 1):
        for part in (cd, ci):
            for L in STEPS[STEPS <= CAP + 1e-9]:
                part[f] = L
                if edi_after(d, i, cd, ci) <= TOL + 1e-12:
                    return cd, ci, n
    return cd, ci, None


PB = {r: broad(DOM_R.loc[r], IMP_R.loc[r]) for r in DOM_R.index}
PC = {r: targeted(DOM_R.loc[r], IMP_R.loc[r]) for r in DOM_R.index}
RAMP = LinearSegmentedColormap.from_list("cut", ["#f3f8c0", "#c7e9b4", "#7fcdbb", "#41b6c4", "#1d91c0", "#225ea8", "#253494",
                                                  "#081d58"])

DOM_C = dom.reindex(index=ISO, columns=ORDER).fillna(0).sum(axis=1).values
IMP_C = imp.reindex(index=ISO, columns=ORDER).fillna(0).sum(axis=1).values
G = np.round(np.arange(0, 1.0001, 0.01), 2)
SH = np.zeros((len(G), len(G)))                   # rows: trade intensity; columns: domestic intensity
for a_, t_ in enumerate(G):
    for b_, d_ in enumerate(G):
        SH[a_, b_] = w.values[DOM_C * (1 - d_) + IMP_C * (1 - t_) <= TOL + 1e-12].sum() / w.sum() * 100
for d_, t_ in [(0.5, 0), (0.5, 0.5), (0.75, 0), (0.75, 0.75), (1, 0), (0, 1), (0.9, 0.9), (1, 0.5)]:
    print(f"domestic {d_:.0%}, trade {t_:.0%}: {SH[int(round(t_ * 100)), int(round(d_ * 100))]:.1f}% of people")

fig = plt.figure(figsize=(89 / 25.4, 78 / 25.4))
ax = fig.add_axes([0.17, 0.15, 0.62, 0.62 * 89 / 78])
im = ax.pcolormesh(G * 100, G * 100, SH, cmap=RAMP, vmin=0, vmax=100, shading="nearest", rasterized=True)
cs = ax.contour(G * 100, G * 100, SH, levels=[25, 50, 75, 90], colors="white", linewidths=0.8)
ax.clabel(cs, fmt="%d%%", fontsize=7, inline_spacing=2)
ax.plot([0, 100], [0, 100], color="#0b0b0b", lw=0.7, ls=(0, (3, 2)))
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xlabel("Domestic regulation (%)")
ax.set_ylabel("Trade regulation (%)")
cax = fig.add_axes([0.83, 0.15, 0.03, 0.62 * 89 / 78])
cb = fig.colorbar(im, cax=cax, ticks=[0, 25, 50, 75, 100])
cb.set_label("Population share (%)", fontsize=9)
cb.outline.set_visible(False)
fig.savefig(OUT / "FigS09_CombinedIntensity.pdf", dpi=400)
fig.savefig(OUT / "FigS09_CombinedIntensity.png", dpi=300)
pd.DataFrame(SH, index=pd.Index((G * 100).astype(int), name="trade_pct"), columns=(G * 100).astype(int)).to_excel(
    OUT / "FigS09_CombinedIntensity_source_data.xlsx", sheet_name="pop_share_by_domestic_pct")
