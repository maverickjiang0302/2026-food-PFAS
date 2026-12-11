# Figure 2. International food trade and dietary intake of ΣPFAS (central estimates), after Huang et al. 2020 Nat. Food.
#   a, chord diagram of PFAS embedded in food trade (kg yr-1) between countries (>= 2.5 kg yr-1 named) and continents;
#   b, share (%) of each consuming continent's EDI with trade that comes from each source continent (after Huang et al. 2020,
#      Fig. 3); pies split each contribution by food group (food-group legend above the matrix); EDI with trade and PFAS
#      exported by continent (Monte Carlo 95% intervals) are given in Fig2_source_data.xlsx, sheet a_b_totals;
#   c, EDI without trade (counterfactual): every country eats only its own production (concentration of its own food);
#   d, contribution of trade to the EDI, EDI_GT = (EDI_T - EDI_NT) / EDI_T x 100 (%); positive = trade raises the intake,
#      negative = imported food is cleaner than domestic food.
#   Panel order follows the text: trade flows (a, b) first, then their effect on intake (c, d).
# Inputs (02_Analysis_Code/intake/step7, step8):
#   01_Data/02_Processed/FoodPFAS_global_concentration_long.csv
#   01_Data/02_Processed/FoodPFAS_trade_conc_country_item.csv
#   01_Data/02_Processed/FoodPFAS_trade_intake_country.csv
#   01_Data/02_Processed/FoodPFAS_trade_virtual_flows.csv
#   01_Data/02_Processed/FoodPFAS_MC_intake_continent.csv, FoodPFAS_MC_continent_exports.csv (step9)
#   01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
# Output: 04_Figures/Fig2_trade.pdf / .png, and the plotted numbers in Fig2_source_data.xlsx

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch, PathPatch, Wedge, Circle
from matplotlib.path import Path as MPath
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.colorbar import ColorbarBase

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"
OUT.mkdir(exist_ok=True)

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42})
INK, BORDER = "#0b0b0b", "#9a9a9a"
BW = 65.0
TWI = 4.4 / 7
BLUES = ["#d4e6fa", "#b0d0f5", "#7fb2ee", "#4a8fe0", "#1f66bf", "#0d3a75"]
CONT = ["Europe", "Asia", "North America", "South America", "Africa", "Oceania"]
CCOL = dict(zip(CONT, ["#1f66bf", "#e5742f", "#1baf7a", "#eda100", "#8b5cc8", "#e87ba4"]))

# ---------------- data ----------------
g = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
d = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv")
fl = pd.read_csv(P / "FoodPFAS_trade_virtual_flows.csv")
geo = json.load(open(ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_110m_admin0_countries_simplified.geojson"))
cont_of = g.drop_duplicates("iso3").set_index("iso3").continent.to_dict()
pop = cty.set_index("iso3").population

# ΣPFAS central-estimate concentration of each exporter x item; exporters outside the 188 countries: step8 value (subregion median)
ce = g.groupby(["iso3", "item"]).CE_ng_g.sum()
fl["C"] = [ce.get((e, i), np.nan) for e, i in zip(fl.exporter, fl["item"])]
fl["C"] = fl.C.fillna(fl.conc_CE_sum)
fl["edi"] = fl.g_day_imported_per_cap * fl.C / BW                    # ng kg-1 bw day-1 in the importing country
fl["kg"] = fl.edi * BW * fl["pop"] * 365 / 1e12                        # kg yr-1, whole importing population

# EDI with trade by source: domestic part + imports by exporter; imports without bilateral data stay with the importer
d["dom"] = (1 - d.alpha) * d.CE * d.g_day / BW
d["tot"] = d.eff_CE * d.g_day / BW
by = d.groupby("iso3")[["dom", "tot"]].sum()
imp_bil = fl.groupby("importer").edi.sum()
by["imp_bil"] = imp_bil.reindex(by.index).fillna(0)
by["imp_other"] = (by.tot - by.dom - by.imp_bil).clip(lower=0)      # mostly no bilateral partner -> treated as own production
cty = cty.join(by, on="iso3")
cty["imported_share_pct"] = (cty.tot - cty.dom) / cty.tot * 100

fl_all = fl.copy()
cty["EDI_GT_pct"] = (cty.EDI_trade_CE - cty.EDI_notrade_CE) / cty.EDI_trade_CE * 100
cross = set(cty.loc[(cty.EDI_notrade_CE <= TWI) & (cty.EDI_trade_CE > TWI), "iso3"])

# ---------------- layout ----------------
FH = 160                                                        # figure height (mm)
fig = plt.figure(figsize=(180 / 25.4, FH / 25.4))
MW = 0.465                                                      # map width (figure fraction)
MH = MW * 180 / FH * 145 / 360                                  # keeps the -180..180, -60..85 extent at equal aspect
YM = 0.355                                                      # top of the two maps (lower row)
YF = 0.327                                                      # upward shift of the flow panels (upper row)
axA = fig.add_axes([0.03, YM - MH, MW, MH])
axG = fig.add_axes([0.52, YM - MH, MW, MH])
caA = fig.add_axes([0.03 + MW * 0.15, YM - MH - 0.042, MW * 0.7, 0.013])
caG = fig.add_axes([0.52 + MW * 0.15, YM - MH - 0.042, MW * 0.7, 0.013])
axB = fig.add_axes([-0.01, 0.058 + YF, 0.53, 0.53 * 180 / FH])
CELL = 10.0                                                     # matrix cell size (mm)
axD = fig.add_axes([0.585, 0.183 + YF, 6 * CELL / 180, 6 * CELL / FH])
ABBR = {"Europe": "EU", "Asia": "AS", "North America": "NA", "South America": "SA", "Africa": "AF", "Oceania": "OC"}
SHORT = {"North America": "N. America", "South America": "S. America"}

# ---------------- a and b: maps ----------------
binsA = [0, 0.63, 1, 1.5, 2, 3, 100]                             # same EDI classes as Fig. 1a (0.63 = tolerable level)
BLUE5 = ["#ffffcc", "#c7e9b4", "#7fcdbb", "#41b6c4", "#2c7fb8", "#253494"]   # yellow-green-blue: distinct steps
cmapA, normA = ListedColormap(BLUE5), BoundaryNorm(binsA, len(BLUE5))
binsG = [-101, -50, -25, -10, -5, 5, 10, 25, 50, 101]
GCOL = ["#7f3b08", "#c75e0e", "#f0974a", "#fdd3a5", "#ececec", "#c3dbf3", "#79ade3", "#2f6fbf", "#0b3470"]
cmapG, normG = ListedColormap(GCOL), BoundaryNorm(binsG, len(GCOL))
vA = dict(zip(cty.iso3, cty.EDI_notrade_CE))
vG = dict(zip(cty.iso3, cty.EDI_GT_pct))


def centroid(ring):
    x, y = ring[:, 0], ring[:, 1]
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    a = cr.sum() / 2
    if a == 0:
        return x.mean(), y.mean(), 0.0
    return ((x + np.roll(x, -1)) * cr).sum() / (6 * a), ((y + np.roll(y, -1)) * cr).sum() / (6 * a), abs(a)


cent = {}
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    if iso == "ATA":
        continue
    polys = f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon" else [f["geometry"]["coordinates"]]
    best = None
    for poly in polys:
        ring = np.array(poly[0])
        axA.add_patch(Polygon(ring, closed=True, fc=cmapA(normA(vA[iso])) if iso in vA else "white", ec=BORDER, lw=0.25))
        axG.add_patch(Polygon(ring, closed=True, fc=cmapG(normG(vG[iso])) if iso in vG else "white", ec=BORDER, lw=0.25))
        cx, cy, ar = centroid(ring)
        if best is None or ar > best[2]:
            best = (cx, cy, ar)
    cent[iso] = best[:2]
cent.update({"DJI": (42.6, 11.8), "SVN": (14.8, 46.1)})
for ax in (axA, axG):
    ax.set_xlim(-180, 180)
    ax.set_ylim(-60, 85)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)                            # maps without an outer frame
cb = ColorbarBase(caA, cmap=cmapA, norm=normA, orientation="horizontal", boundaries=binsA[:-1] + [4], extend="max",
                  ticks=binsA[:-1], spacing="uniform", extendfrac=0.08)
cb.set_ticklabels(["0", "0.63", "1", "1.5", "2", "3"])
cb.set_label("EDI without trade (ng kg$^{-1}$ bw day$^{-1}$)", labelpad=2)
cmapGb = ListedColormap(GCOL[1:-1]).with_extremes(under=GCOL[0], over=GCOL[-1])   # < -50 and > 50 as end triangles
GB = [-50, -25, -10, -5, 5, 10, 25, 50]
cb = ColorbarBase(caG, cmap=cmapGb, norm=BoundaryNorm(GB, len(GB) - 1), orientation="horizontal", boundaries=[-60] + GB + [60],
                  extend="both", ticks=GB, spacing="uniform", extendfrac=0.08)
cb.set_label("Contribution of trade to EDI (%)", labelpad=2)
for c_ in (caA, caG):
    c_.tick_params(length=2, width=0.5, pad=1.5)
    c_.xaxis.set_label_position("bottom")
    for sp in c_.spines.values():
        sp.set_linewidth(0.5)

# ---------------- c: chord diagram of PFAS embedded in food trade between countries (kg yr-1) ----------------
GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
FOODS = ["Fish & seafood", "Vegetables", "Fruits", "Meat & offal", "Cereals", "Milk", "Roots & pulses", "Eggs"]
FCOL = dict(zip(FOODS, ["#2a78d6", "#1baf7a", "#eda100", "#eb6834", "#008300", "#6250d6", "#e34948", "#e87ba4"]))
fl["ce_"] = fl.exporter.map(cont_of)
fl["ci_"] = fl.importer.map(cont_of)
fl = fl[fl.ce_.isin(CONT) & fl.ci_.isin(CONT)]                 # exporters outside the 188 countries (0.4%) left out
tot_c = fl.groupby("exporter").kg.sum().add(fl.groupby("importer").kg.sum(), fill_value=0).sort_values(ascending=False)
keep = set(tot_c[tot_c >= 2.5].index)                           # countries trading >= 2.5 kg yr-1 (in + out) shown by name
node = lambda iso: iso if iso in keep else "Other " + cont_of[iso]
fl["ne"], fl["ni"] = fl.exporter.map(node), fl.importer.map(node)
FLOW = fl.groupby(["ne", "ni"]).kg.sum()
FLOW = FLOW[FLOW > 0]
out_n, in_n = FLOW.groupby(level=0).sum(), FLOW.groupby(level=1).sum()
ORDER_C = ["Europe", "Africa", "Asia", "Oceania", "North America", "South America"]   # small continents between large ones
order = []
for c in ORDER_C:                                               # countries of each continent, largest first, "Other" last
    m = [k for k in keep if cont_of[k] == c]
    order += sorted(m, key=lambda k: -(out_n.get(k, 0) + in_n.get(k, 0))) + ["Other " + c]
size = {k: out_n.get(k, 0) + in_n.get(k, 0) for k in order}
total = sum(size.values())
GAP_N, GAP_C = np.deg2rad(0.6), np.deg2rad(4.0)
span = 2 * np.pi - GAP_N * (len(order) - len(CONT)) - GAP_C * len(CONT)
ang, a = {}, np.pi / 2 + np.deg2rad(8)                          # clockwise, starting near 12 o'clock
prev = None
for k in order:
    c = cont_of[k] if k in keep else k.replace("Other ", "")
    if prev is not None:
        a -= GAP_C if c != prev else GAP_N
    w = size[k] / total * span
    ang[k] = (a, a - w)                                         # start, end (clockwise)
    a -= w
    prev = c
R = 1.0


def arc_pts(a0, a1, r, n=30):
    t = np.linspace(a0, a1, max(2, int(abs(a1 - a0) / 0.02) + 2))
    return np.c_[r * np.cos(t), r * np.sin(t)]


axB.set_aspect("equal")
cur_o = {k: ang[k][0] for k in order}                           # outgoing flows first, then incoming
cur_i = {k: ang[k][0] - out_n.get(k, 0) / total * span for k in order}
ribbons = []
for (e, i), v in FLOW.sort_values().items():
    w = v / total * span
    a0, a1 = cur_o[e], cur_o[e] - w
    b0, b1 = cur_i[i], cur_i[i] - w
    cur_o[e], cur_i[i] = a1, b1
    ribbons.append((a0, a1, b0, b1, e))
for a0, a1, b0, b1, e in ribbons:
    p1, p2 = arc_pts(a0, a1, R), arc_pts(b0, b1, R)
    verts = list(p1) + [(0, 0), tuple(p2[0])] + list(p2[1:]) + [(0, 0), tuple(p1[0])]
    codes = [MPath.MOVETO] + [MPath.LINETO] * (len(p1) - 1) + [MPath.CURVE3, MPath.CURVE3] + \
            [MPath.LINETO] * (len(p2) - 1) + [MPath.CURVE3, MPath.CURVE3]
    ce_ = cont_of[e] if e in keep else e.replace("Other ", "")
    axB.add_patch(PathPatch(MPath(verts, codes), fc=CCOL[ce_], ec="none", alpha=0.45, lw=0, zorder=2))
for k in order:                                                 # country arcs and labels
    c = cont_of[k] if k in keep else k.replace("Other ", "")
    a0, a1 = ang[k]
    pts = np.r_[arc_pts(a0, a1, R), arc_pts(a1, a0, R + 0.05)]
    axB.add_patch(Polygon(pts, closed=True, fc=CCOL[c], ec="none", zorder=3))
    am = (a0 + a1) / 2
    deg = np.rad2deg(am) % 360
    flip = 90 < deg < 270
    if k.startswith("Other") and not any(cont_of.get(x) == c for x in keep):
        continue                                                # continent shown as a single node: its arc label names it
    axB.text(1.08 * np.cos(am), 1.08 * np.sin(am), "Others" if k.startswith("Other") else k,
             rotation=deg + 180 if flip else deg, rotation_mode="anchor", ha="right" if flip else "left", va="center")
ex_c, im_c = fl.groupby("ce_").kg.sum(), fl.groupby("ci_").kg.sum()
for c in CONT:                                                  # continent arcs: PFAS exported (imported), kg yr-1
    ks = [k for k in order if (cont_of.get(k) == c) or k == "Other " + c]
    a0, a1 = ang[ks[0]][0], ang[ks[-1]][1]
    pts = np.r_[arc_pts(a0, a1, 1.47), arc_pts(a1, a0, 1.51)]
    axB.add_patch(Polygon(pts, closed=True, fc=CCOL[c], ec="none"))
    am = (a0 + a1) / 2
    deg = np.rad2deg(am) % 360
    rot = deg - 90 if deg <= 180 else deg + 90
    axB.text(1.65 * np.cos(am), 1.65 * np.sin(am), f"{SHORT.get(c, c)}\n{ex_c[c]:.1f} ({im_c[c]:.1f})", rotation=rot,
             rotation_mode="anchor", ha="center", va="center", color=CCOL[c])
axB.set_xlim(-1.84, 1.84)
axB.set_ylim(-1.84, 1.84)
axB.axis("off")
total = fl.kg.sum()

# ---------------- d: source continent x consuming continent, with food-group pies ----------------
mcc = pd.read_csv(P / "FoodPFAS_MC_intake_continent.csv").set_index("region")
mce = pd.read_csv(P / "FoodPFAS_MC_continent_exports.csv").set_index("source_region")
grp_of = g.drop_duplicates("item").set_index("item").module.map(GROUP)
fa = fl_all.copy()
fa["src"] = [cont_of.get(e, cont_of.get(i)) for e, i in zip(fa.exporter, fa.importer)]   # outside the 188 (0.4%) -> importer
dd = d[d.iso3.isin(cty.iso3)].copy()
dd["edi"], dd["src"] = dd.dom, dd.iso3.map(cont_of)
# imports without bilateral partners (only Cuba, "Meat, Other": global export-weighted mean in step8) -> importer's continent
dd["imp_all"] = dd.alpha * dd.imp_CE * dd.g_day / BW
res = dd.groupby(["iso3", "item"]).imp_all.sum().sub(fa.groupby(["importer", "item"]).edi.sum().rename_axis(["iso3", "item"]),
                                                        fill_value=0)
res = res[res > 1e-9].rename("edi").reset_index()
res["src"] = res.iso3.map(cont_of)
parts = pd.concat([dd[["iso3", "src", "item", "edi"]], res[["iso3", "src", "item", "edi"]],
                   fa[["importer", "src", "item", "edi"]].rename(columns={"importer": "iso3"})])
parts = parts[parts.iso3.isin(cty.iso3)]
parts["food"] = parts["item"].map(grp_of)
parts["cons"] = parts.iso3.map(cont_of)
cpop = cty.groupby("continent").population.sum()
parts["edi_w"] = parts.edi * parts.iso3.map(pop) / parts.cons.map(cpop)               # population weighted in the consumer
parts["kg"] = parts.edi * BW * parts.iso3.map(pop) * 365 / 1e12
E = parts.groupby(["src", "cons"]).edi_w.sum().unstack().reindex(index=CONT, columns=CONT).fillna(0)
M = E / E.sum() * 100                                                                   # rows: source, columns: consumer
F = parts.groupby(["src", "cons", "food"]).edi_w.sum()
edi_c = E.sum()
exp_kg = {sr: parts[(parts.src == sr) & (parts.cons != sr)].kg.sum() for sr in CONT}
binsM = [0, 25, 50, 75, 100]
cmapM, normM = ListedColormap(["#e6f0fc", "#9cc3f2", "#4a8fe0", "#1f66bf"]), BoundaryNorm(binsM, 4)
n = len(CONT)
for i, sr in enumerate(CONT):                                                          # row i = source continent
    for j, cc in enumerate(CONT):                                                      # column j = consuming continent
        y0 = n - 1 - i
        v = M.loc[sr, cc]
        axD.add_patch(plt.Rectangle((j, y0), 1, 1, fc=cmapM(normM(min(v, 99.99))), ec="white", lw=1.2))
        tc = "white" if v >= 50 else INK
        if v < 0.5:
            axD.text(j + 0.5, y0 + 0.5, f"{v:.1f}", ha="center", va="center", color=tc)
            continue
        axD.text(j + 0.5, y0 + 0.81, f"{v:.1f}", ha="center", va="center", color=tc, fontweight="bold" if i == j else "normal")
        fr = F.loc[(sr, cc)].reindex(FOODS).fillna(0)
        fr = fr / fr.sum()
        cx, cy, r = j + 0.5, y0 + 0.35, 0.26
        axD.add_patch(Circle((cx, cy), r + 0.03, fc="white", ec="none"))
        a0 = 90.0
        for k in FOODS:                                                                # clockwise from 12 o'clock
            if fr[k] > 0:
                axD.add_patch(Wedge((cx, cy), r, a0 - 360 * fr[k], a0, fc=FCOL[k], ec="white", lw=0.25))
                a0 -= 360 * fr[k]
axD.set_xlim(0, n)
axD.set_ylim(0, n)
axD.set_aspect("equal")
axD.set_xticks(np.arange(n) + 0.5)
axD.set_xticklabels([ABBR[c] for c in CONT])
axD.set_yticks(np.arange(n) + 0.5)
axD.set_yticklabels([ABBR[c] for c in CONT][::-1])
axD.tick_params(length=0, pad=2)
for sp in axD.spines.values():
    sp.set_visible(False)
axD.set_xlabel("Consuming continent", labelpad=2)
axD.set_ylabel("Source continent", labelpad=2)
caD = fig.add_axes([0.585 + 0.04, 0.112 + YF, 6 * CELL / 180 - 0.08, 0.011])
cb = ColorbarBase(caD, cmap=cmapM, norm=normM, orientation="horizontal", boundaries=binsM, ticks=binsM, spacing="uniform")
cb.set_label("Share of EDI (%)", labelpad=1)
caD.tick_params(length=2, width=0.5, pad=1)
for sp in caD.spines.values():
    sp.set_linewidth(0.5)

fig.legend(handles=[Patch(fc=FCOL[k], ec="none", label=k) for k in FOODS], loc="upper left", bbox_to_anchor=(0.575, 0.668 + YF),
           ncol=2, frameon=False, fontsize=9, handlelength=1.0, handleheight=0.8, columnspacing=0.8, handletextpad=0.3,
           labelspacing=0.15)
fig.text(0.008, YM + 0.010, "C", fontsize=10, fontweight="bold", va="top", ha="left")
fig.text(0.498, YM + 0.010, "D", fontsize=10, fontweight="bold", va="top", ha="left")
fig.text(0.008, 0.995, "A", fontsize=10, fontweight="bold", va="top", ha="left")
fig.text(0.515, 0.995, "B", fontsize=10, fontweight="bold", va="top", ha="left")

fig.savefig(OUT / "Fig2_trade.pdf")
fig.savefig(OUT / "Fig2_trade.png", dpi=300)
with pd.ExcelWriter(OUT / "Fig2_source_data.xlsx") as w:
    out = cty[["iso3", "grade", "continent", "population", "EDI_notrade_CE", "EDI_trade_CE", "EDI_GT_pct", "imported_share_pct"]].copy()
    out["above_TWI_only_with_trade"] = out.iso3.isin(cross)
    out.round(4).to_excel(w, sheet_name="cd_countries", index=False)
    FLOW.rename("PFAS_kg_yr").reset_index().rename(columns={"ne": "exporter", "ni": "importer"}).round(5).to_excel(
        w, sheet_name="a_flows", index=False)
    M.round(3).rename_axis("source \\ consuming").to_excel(w, sheet_name="b_share_pct")
    F.unstack().reindex(columns=FOODS).fillna(0).div(F.groupby(level=[0, 1]).sum(), axis=0).mul(100).round(2).to_excel(
        w, sheet_name="b_food_group_pct")
    pd.DataFrame({"EDI_trade_CE": edi_c, "EDI_p2.5": mcc["EDI_trade_p2.5"], "EDI_p97.5": mcc["EDI_trade_p97.5"],
                  "export_kg_yr_CE": exp_kg, "export_p2.5": mce["export_kg_yr_p2.5"],
                  "export_p97.5": mce["export_kg_yr_p97.5"]}).reindex(CONT).round(4).to_excel(w, sheet_name="a_b_totals")
print("saved", OUT / "Fig2_trade.pdf", "total traded PFAS kg/yr:", round(total, 1))
