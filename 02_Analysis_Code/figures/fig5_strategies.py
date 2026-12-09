# Figure 5. Combined domestic and trade regulation, and two ways to reach the tolerable level (central estimates,
# 2020-2022, with trade). Regulation cuts the PFAS concentration of a food group's domestically produced food, or of its
# imported food, by a given intensity.
# a, intensity needed for each country when the domestic and the imported part of all food are cut by the same intensity.
# b, c, for each of 31 regions (population-weighted mean EDI by food group and source), the cut of each food group's
#    domestic (square) and imported (circle) food. Food groups are ranked by their contribution to the
#    regional EDI, cuts rise in steps of 10%, and the steps stop as soon as the EDI is at or below the tolerable level (TWI/7).
#    b, broad: at each step all food groups are cut, domestic parts in rank order first, then imported parts.
#    c, targeted: one food group at a time in rank order, its domestic part up to CAP, then its imported part up to CAP,
#       then the next food group.
# Inputs: 01_Data/02_Processed/FoodPFAS_trade_conc_country_item.csv, FoodPFAS_trade_intake_country.csv,
#         FoodPFAS_global_concentration_long.csv; 01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
# Output: 04_Figures/Fig5_strategies.pdf / .png and Fig5_strategies_source_data.xlsx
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
for r in ["Brazil", "India", "Japan", "USA", "Western Europe", "China"]:
    print(r, "| broad step", PB[r][2], "| targeted groups", PC[r][2])


def share(mask):
    return w[mask].sum() / w.sum() * 100


for g_ in GROUPS:
    m = GRP_C == g_
    print(f"{g_:10s}{int(m.sum()):4d} countries {share(m):5.1f}% pop | regions: {list(GRP_R.index[GRP_R == g_])}")
print("all-food cut, pop-weighted quantiles:", np.round(np.interp([0.25, 0.5, 0.75], np.cumsum(w[CUT_C.sort_values().index]) / w.sum(), CUT_C.sort_values()) * 100, 0))

# ---------------- layout (mm) ----------------
FW, FH = 180, 194
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4))


def axes(x, y, wd, ht):
    return fig.add_axes([x / FW, 1 - (y + ht) / FH, wd / FW, ht / FH])


BINS = [0, 0.2, 0.4, 0.6, 0.8, 1.0]
# sequential ramp (ColorBrewer YlGnBu), ten steps of 10%; the map uses every second step
RAMP = LinearSegmentedColormap.from_list("cut", ["#f3f8c0", "#c7e9b4", "#7fcdbb", "#41b6c4", "#1d91c0", "#225ea8", "#253494",
                                                  "#081d58"])
BLUES = [RAMP((2 * k + 1) / 9) for k in range(5)]
MET, LAND = "#c9c9c9", "#f2f2f2"
BLAB = ["Already below", "≤20%", "20–40%", "40–60%", "60–80%", "80–100%"]
BCOL = [MET] + BLUES


def colour(v):
    if v <= 0:
        return MET
    return BLUES[min(int(np.digitize(v, BINS[1:-1], right=True)), 4)]


geo = json.load(open(ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_110m_admin0_countries_simplified.geojson"))


def draw_map(ax, fc_of):
    for f in geo["features"]:
        iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
        if iso == "ATA":
            continue
        polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
        fc = fc_of(iso) if iso in ISO else LAND
        for poly in polys:
            ax.add_patch(Polygon(np.array(poly[0]), closed=True, fc=fc, ec=BORDER, lw=0.2))
    ax.set_xlim(-180, 180)
    ax.set_ylim(-60, 85)
    ax.set_aspect("equal")
    ax.axis("off")


mapw = 150.0
maph = mapw * 145 / 360
MX = (FW - mapw) / 2 + 3
axA = axes(MX, 4, mapw, maph)
draw_map(axA, lambda i: colour(CUT_C[i]))
axA.axis("on")
axA.set_xticks([])
axA.set_yticks([])
for sp in axA.spines.values():
    sp.set_visible(False)                  # maps without frame or graticule labels
axA.legend(handles=[Patch(fc=c, ec="none", label=l) for c, l in zip(BCOL, ["Below", "≤20", "20–40", "40–60", "60–80", "80–100"])],
           title="Cut needed (%)", loc="lower left", bbox_to_anchor=(0.005, 0.01), frameon=False, fontsize=9, title_fontsize=9,
           handlelength=1.2, handleheight=0.9, labelspacing=0.2, alignment="left")

# b, c: cuts by food group and source in each region
rows = list(CUT_R.sort_values().index)
TY = 4 + maph + 1.0
RH, X0, HW = 3.3, 34.0, 3.8                       # row height, first table's left edge, half-cell width
CW = 2 * HW + 0.6
SD = 2.8                                          # side of a square, diameter of a circle
XB, XC = X0, X0 + 8 * CW + 6
HD = 5.0                                          # header height
BT = 3.0                                          # room under the tables for the food-group colour bars
YB = HD + RH * len(rows)
axT = axes(0, TY, FW, YB + BT)
axT.set_xlim(0, FW)
axT.set_ylim(YB + BT, 0)
axT.axis("off")


def ccol(v):
    return "#f3f3f3" if v <= 0 else RAMP((round(v * 10) - 1) / 9)


for x0, title in [(XB, "Broad"), (XC, "Targeted")]:
    for j, f_ in enumerate(ORDER):
        axT.add_patch(Rectangle((x0 + CW * j + 0.3, YB + 0.8), 2 * HW, 1.6, fc=GCOL[f_], ec="none"))
y = HD
SUMM = {}
for r in rows:
    axT.text(X0 - 1.2, y + RH / 2, r, ha="right", va="center", fontsize=8)
    for nm, x0, (cd, ci, out) in [("b", XB, PB[r]), ("c", XC, PC[r])]:
        below = E_R[r] <= TOL                          # already at or below the tolerable level: nothing is cut
        for j, f_ in enumerate(ORDER):
            xx = x0 + CW * j + 0.3
            axT.add_patch(Rectangle((xx + HW / 2 - SD / 2, y + RH / 2 - SD / 2), SD, SD, fc=ccol(0 if below else cd[f_]), ec="none"))
            axT.add_patch(Circle((xx + 1.5 * HW, y + RH / 2), SD / 2, fc=ccol(0 if below else ci[f_]), ec="none"))
        if below:
            continue
        n = int((cd > 0).sum() + (ci > 0).sum())
        mx = max(cd.max(), ci.max()) * 100
        SUMM[(nm, r)] = (n, mx, out is not None)
    y += RH
for nm in "bc":
    v = [SUMM[(nm, r)] for r in rows if (nm, r) in SUMM]
    print(nm, "median levers", np.median([a_ for a_, _, _ in v]), "median max cut", np.median([b_ for _, b_, _ in v]),
          "not reached:", [r for r in rows if (nm, r) in SUMM and not SUMM[(nm, r)][2]])
lf = TY + YB + BT + 2.5                             # food-group legend under the tables
fig.legend(handles=[Patch(fc=GCOL[f_], ec="none", label=f_) for f_ in ORDER], loc="upper right",
           bbox_to_anchor=((XC + 8 * CW) / FW, 1 - lf / FH), borderpad=0, borderaxespad=0, ncol=8, frameon=False, fontsize=8, handlelength=1.1, handleheight=0.8,
           columnspacing=1.0, handletextpad=0.4)
ly = lf + 6.5
KW = 61.6
KX = XB + 12
axK = axes(KX, ly, KW, 2.0)
axK.add_patch(Rectangle((0, 0), 1, 1, fc=ccol(0), ec="white", lw=0.4))   # 0 = not cut (light grey)
for k in range(10):
    axK.add_patch(Rectangle((k + 1, 0), 1, 1, fc=RAMP(k / 9), ec="white", lw=0.4))
axK.set_xlim(0, 11)
axK.set_ylim(0, 1)
axK.set_yticks([])
axK.set_xticks(np.arange(11) + 0.5)
axK.set_xticklabels([str(k) for k in range(0, 101, 10)], fontsize=7)
axK.tick_params(axis="x", length=0, pad=1.5)
for sp in axK.spines.values():
    sp.set_visible(False)
fig.text((KX - 1.5) / FW, 1 - (ly + 1.0) / FH, "Cut (%)", fontsize=8, ha="right", va="center")
fig.legend(handles=[Line2D([], [], ls="none", marker="s", ms=6, mfc="#6b6b6b", mec="none", label="Domestic"),
                    Line2D([], [], ls="none", marker="o", ms=6, mfc="#6b6b6b", mec="none", label="Imported")],
           loc="center left", bbox_to_anchor=((XC + 16) / FW, 1 - (ly + 1.2) / FH), ncol=2, frameon=False, fontsize=8,
           handletextpad=0.1, columnspacing=1.0)
for x, y_, l in [(0, 1, "a"), (0, TY + 0.2, "b"), (XC - 4.5, TY + 0.2, "c")]:
    fig.text(x / FW, 1 - y_ / FH, str(l).upper(), fontsize=10, fontweight="bold", va="top")
fig.savefig(OUT / "Fig5_strategies.pdf")
fig.savefig(OUT / "Fig5_strategies.png", dpi=300)

with pd.ExcelWriter(OUT / "Fig5_strategies_source_data.xlsx") as wr:
    pd.DataFrame({"iso3": ISO, "population": w.values, "EDI": E0.values, "a_all_food_intensity_needed": CUT_C.values,
                  "b_fewest_food_groups_at_cap": K_C.values, "b_group": GRP_C.values}).to_excel(wr, sheet_name="a_country", index=False)
    for nm, P, key in [("b_broad", PB, "last_step"), ("c_targeted", PC, "food_groups_used")]:
        out = pd.DataFrame({"region": rows, "EDI": E_R[rows].values, "all_food_cut_needed_pct": CUT_R[rows].values * 100,
                            key: [P[r][2] for r in rows]})
        for f_ in ORDER:
            out[f"{f_} domestic cut %"] = [P[r][0][f_] * 100 for r in rows]
            out[f"{f_} imported cut %"] = [P[r][1][f_] * 100 for r in rows]
        out.to_excel(wr, sheet_name=nm, index=False)
