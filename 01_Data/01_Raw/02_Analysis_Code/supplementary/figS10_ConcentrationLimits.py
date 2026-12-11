# Supplementary Figure. PFAS concentrations of food implied by the two strategies of Fig. 5 (central estimates, 2020-2022).
# For each of 31 regions and each food group, the supply-weighted mean concentration (ng per g) of domestically produced
# food (square) and of imported food (circle):
#   a, current; b, after the broad strategy (Fig. 5b); c, after the targeted strategy (Fig. 5c).
# Concentration after a strategy = current concentration x (1 - cut). Regions are ordered as in Fig. 5.
# Inputs: 01_Data/02_Processed/FoodPFAS_trade_conc_country_item.csv, FoodPFAS_trade_intake_country.csv,
#         FoodPFAS_global_concentration_long.csv
# Output: 04_Figures/FigS10_ConcentrationLimits.pdf / .png and _source_data.xlsx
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

# supply-weighted mean concentration (ng per g) by region, food group and source: PFAS mass / food mass
POPI = s.iso3.map(w).values
REGI = s.iso3.map(reg).values
qd = pd.Series((1 - s.alpha.values) * s.g.values * POPI).groupby([REGI, GRP]).sum().unstack()
qi = pd.Series(s.alpha.values * s.g.values * POPI).groupby([REGI, GRP]).sum().unstack()
md = pd.Series((1 - s.alpha.values) * s.CE.values * s.g.values * POPI).groupby([REGI, GRP]).sum().unstack()
mi = pd.Series(s.alpha.values * s.imp.values * s.g.values * POPI).groupby([REGI, GRP]).sum().unstack()
CD0 = (md / qd).reindex(columns=ORDER)            # domestic
CI0 = (mi / qi).reindex(columns=ORDER)            # imported
rows = list(CUT_R.sort_values().index)
CONC = {"a": (CD0, CI0),
        "b": (CD0 * (1 - pd.DataFrame({r: PB[r][0] for r in rows}).T), CI0 * (1 - pd.DataFrame({r: PB[r][1] for r in rows}).T)),
        "c": (CD0 * (1 - pd.DataFrame({r: PC[r][0] for r in rows}).T), CI0 * (1 - pd.DataFrame({r: PC[r][1] for r in rows}).T))}
for k, (cd_, ci_) in CONC.items():
    print(k, "median domestic", cd_.loc[rows].median().round(3).to_dict())

CB = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]     # class limits, ng per g
CLAB = ["<0.005", "0.005–0.01", "0.01–0.02", "0.02–0.05", "0.05–0.1", "0.1–0.2", "0.2–0.5", ">0.5"]
CCOL = ["#fff7dc", "#fee8a8", "#fdd06f", "#fdae49", "#f5852f", "#e0581d", "#b93414", "#7f1d0e"]


def ccol(v):
    return "#f0f0f0" if not np.isfinite(v) else CCOL[int(np.digitize(v, CB))]


FW, FH = 180, 142
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, FW)
ax.set_ylim(FH, 0)
ax.axis("off")
RH, X0, HW, SD, Y0 = 3.3, 34.0, 2.55, 2.3, 6.0
CW = 2 * HW + 0.4
PW = 8 * CW
for n, (k, title) in enumerate([("a", "Current"), ("b", "Broad"), ("c", "Targeted")]):
    x0 = X0 + n * (PW + 4)
    cd_, ci_ = CONC[k]
    ax.text(x0 - 3.5, 0.6, str(k).upper(), fontsize=10, fontweight="bold", va="top")
    ax.text(x0 + 1, 1.1, title, fontsize=9, va="top")
    for i, r in enumerate(rows):
        y = Y0 + RH * i
        if n == 0:
            ax.text(X0 - 1.2, y + RH / 2, r, ha="right", va="center", fontsize=8)
        for j, f_ in enumerate(ORDER):
            xx = x0 + CW * j + 0.2
            ax.add_patch(Rectangle((xx + HW / 2 - SD / 2, y + RH / 2 - SD / 2), SD, SD, fc=ccol(cd_.loc[r, f_]), ec="none"))
            ax.add_patch(Circle((xx + 1.5 * HW, y + RH / 2), SD / 2, fc=ccol(ci_.loc[r, f_]), ec="none"))
    yb = Y0 + RH * len(rows)
    for j, f_ in enumerate(ORDER):
        ax.add_patch(Rectangle((x0 + CW * j + 0.2, yb + 0.8), 2 * HW, 1.6, fc=GCOL[f_], ec="none"))
        ax.text(x0 + CW * j + 0.2 + HW * 1.5, yb + 3.4, f_, rotation=55, ha="right", va="top", fontsize=7,
                rotation_mode="anchor")
ly = Y0 + RH * len(rows) + 21
fig.legend(handles=[Patch(fc=c, ec="none", label=l) for c, l in zip(CCOL, CLAB)], loc="upper left", ncol=8,
           bbox_to_anchor=(X0 / FW, 1 - ly / FH), frameon=False, fontsize=7.5, handlelength=1.0, columnspacing=0.8,
           handletextpad=0.3, title="ΣPFAS concentration (ng g$^{-1}$)", title_fontsize=8, alignment="left")
fig.legend(handles=[Line2D([], [], ls="none", marker="s", ms=6, mfc="#6b6b6b", mec="none", label="Domestic"),
                    Line2D([], [], ls="none", marker="o", ms=6, mfc="#6b6b6b", mec="none", label="Imported")],
           loc="upper left", bbox_to_anchor=(2 / FW, 1 - (ly + 3.5) / FH), ncol=1, frameon=False, fontsize=8,
           handletextpad=0.1, labelspacing=0.3)
fig.savefig(OUT / "FigS10_ConcentrationLimits.pdf")
fig.savefig(OUT / "FigS10_ConcentrationLimits.png", dpi=300)
with pd.ExcelWriter(OUT / "FigS10_ConcentrationLimits_source_data.xlsx") as wr:
    for k, nm in [("a", "current"), ("b", "broad"), ("c", "targeted")]:
        out = pd.concat({"domestic": CONC[k][0].loc[rows], "imported": CONC[k][1].loc[rows]}, axis=1)
        out.to_excel(wr, sheet_name=f"{k}_{nm}_ng_per_g")
