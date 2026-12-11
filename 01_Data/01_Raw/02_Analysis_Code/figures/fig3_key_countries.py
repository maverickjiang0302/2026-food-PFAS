# Figure 3. PFAS (ΣPFAS) embedded in the food supply of four key countries (after Chen et al. 2025 Nat. Food, Fig. 2):
#   China, the USA, Germany and Brazil. Selection rule: among countries with measured concentration data
#   (grade A or B), rank by PFAS carried in food trade (imports + exports, kg yr-1) and keep the top country of each
#   continent; the four largest are China (Asia), Germany (Europe), the USA (North America) and Brazil (South America).
# a-d, map: the five largest import partners (green arrows, into the country) and the five largest export partners
#   (blue arrows, out of the country), ranked by PFAS mass; arrow width is proportional to PFAS mass.
#   Heat maps: for each partner, share of the country's traded food quantity (Food, %), share of its traded PFAS
#   (PFAS, %) and mean ΣPFAS concentration of that flow (Conc, ng g-1). Exports are counted as the food the partner
#   imports from the country (step8 flows).
# e-h, bars: PFAS moved by trade in each food group (kg yr-1): imported (left) and exported (right); numbers =
#   totals. Domestic production by food group is kept in the source data.
# Central estimates (CE), 2020-2022.
# Inputs: 01_Data/02_Processed/FoodPFAS_trade_virtual_flows.csv, FoodPFAS_trade_conc_country_item.csv,
#         FoodPFAS_trade_intake_country.csv, FoodPFAS_global_concentration_long.csv;
#         01_Data/01_Raw/NaturalEarth/ne_110m_admin0_countries_simplified.geojson
# Output: 04_Figures/Fig3_key_countries.pdf / .png and Fig3_source_data.xlsx

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.colors import BoundaryNorm, ListedColormap

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "01_Data" / "02_Processed"
OUT = ROOT / "04_Figures"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42})
INK, BORDER = "#0b0b0b", "#9a9a9a"
BW = 65.0
KEY = [("CHN", "China"), ("USA", "USA"), ("DEU", "Germany"), ("BRA", "Brazil")]
WORLD = (-170, 192, -54, 75)                                 # a little ocean east/south of New Zealand
CIMP, CEXP = "#1b9e77", "#1f66bf"
FOCAL, PARTNER, LAND = "#e5742f", "#f1e3c6", "#f2f2f2"
GROUP = {"Cereals": "Cereals", "Starchy roots": "Roots & pulses", "Pulses & nuts": "Roots & pulses", "Vegetables": "Vegetables",
         "Fruits": "Fruits", "Meat": "Meat & offal", "Fish & seafood": "Fish & seafood", "Eggs": "Eggs", "Milk": "Milk"}
FOODS = ["Fish & seafood", "Vegetables", "Fruits", "Meat & offal", "Cereals", "Milk", "Roots & pulses", "Eggs"]
RMIN = {"NZL": 6.0}                                          # small country: wider spread of arrow end points
EXTRA_XY = {"HKG": (114.2, 22.3), "SGP": (103.8, 1.35), "MLT": (14.4, 35.9), "BHR": (50.5, 26.0), "MUS": (57.6, -20.3)}

# ---------------- data ----------------
g = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
d = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
cty = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv").set_index("iso3")
fl = pd.read_csv(P / "FoodPFAS_trade_virtual_flows.csv")
grp = g.drop_duplicates("item").set_index("item").module.map(GROUP)
ce = g.groupby(["iso3", "item"]).CE_ng_g.sum()
fl["C"] = [ce.get((e, i), np.nan) for e, i in zip(fl.exporter, fl["item"])]
fl["C"] = fl.C.fillna(fl.conc_CE_sum)                          # exporters outside the 188 countries: step8 value
fl["t"] = fl.g_day_imported_per_cap * fl["pop"] * 365 / 1e6    # food, t yr-1
fl["kg"] = fl.t * 1e6 * fl.C / 1e12                            # PFAS, kg yr-1
fl["food"] = fl["item"].map(grp)
d["food"] = d["item"].map(grp)
d["dom_kg"] = (1 - d.alpha) * d.CE * d.g_day * d.iso3.map(cty.population) * 365 / 1e12

geo = json.load(open(ROOT / "01_Data" / "01_Raw" / "NaturalEarth" / "ne_110m_admin0_countries_simplified.geojson"))


def centroid(ring):
    x, y = ring[:, 0], ring[:, 1]
    cr = x * np.roll(y, -1) - np.roll(x, -1) * y
    a = cr.sum() / 2
    if a == 0:
        return x.mean(), y.mean(), 0.0
    return ((x + np.roll(x, -1)) * cr).sum() / (6 * a), ((y + np.roll(y, -1)) * cr).sum() / (6 * a), abs(a)


polys, cent = {}, dict(EXTRA_XY)
NAME = {(f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]): f["properties"]["name"]
        for f in geo["features"]}
NAME.update({"USA": "USA", "GBR": "UK", "KOR": "South Korea", "RUS": "Russia", "HKG": "Hong Kong"})
for f in geo["features"]:
    iso = f["properties"]["iso"] if f["properties"]["iso"] != "-99" else f["properties"]["iso_eh"]
    if iso == "ATA":
        continue
    rings = [np.array(p[0]) for p in (f["geometry"]["coordinates"] if f["geometry"]["type"] == "MultiPolygon"
                                      else [f["geometry"]["coordinates"]])]
    polys[iso] = rings
    best = max((centroid(r) for r in rings), key=lambda t: t[2])
    cent[iso] = best[:2]
cent.update({"USA": (-98.5, 39.5), "CAN": (-100, 56), "RUS": (60, 58), "NOR": (9, 61), "FRA": (2.5, 46.6),
             "CHN": (104, 34), "NZL": (172, -41), "BRA": (-52, -10), "MYS": (102, 4)})

src_rows = []
TABLE = {}


def panel(axm, iso):
    imp = fl[fl.importer == iso].groupby("exporter")[["t", "kg"]].sum()
    exp_ = fl[fl.exporter == iso].groupby("importer")[["t", "kg"]].sum()
    ti, te = imp.sum(), exp_.sum()
    top_i, top_e = imp.kg.nlargest(5).index, exp_.kg.nlargest(5).index
    partners = set(top_i) | set(top_e)
    for c, rings in polys.items():
        fc = FOCAL if c == iso else PARTNER if c in partners else LAND
        for r in rings:
            axm.add_patch(Polygon(r, closed=True, fc=fc, ec=BORDER, lw=0.25))
    x0, x1_, y0_, y1_ = WORLD
    kmax = max(imp.kg.max(), exp_.kg.max())

    def inside(p):
        return x0 < p[0] < x1_ and y0_ < p[1] < y1_

    span = x1_ - x0
    fx, fy = cent[iso]
    arrows = []
    for kind, top, tab, tot, col in [("import", top_i, imp, ti, CIMP), ("export", top_e, exp_, te, CEXP)]:
        for p in top:
            if p not in cent:
                continue
            q = cent[p]
            off = not inside(q)
            if off:                                                    # partner off the zoomed map: enter from the edge
                q = (x1_ - 1.5, min(max(q[1], y0_ + 3), y1_ - 3))
            ang = np.degrees(np.arctan2(q[1] - fy, q[0] - fx))
            arrows.append(dict(kind=kind, p=p, q=q, off=off, tab=tab, tot=tot, col=col, ang=ang,
                               dist=np.hypot(q[0] - fx, q[1] - fy)))
    # each arrow gets its own end point on an ellipse inside the focal country, in the direction of its partner;
    # end points are pushed apart (>= 34 degrees) so that the arrows do not meet in one point
    arrows.sort(key=lambda a: a["ang"])
    th = np.array([a["ang"] for a in arrows], float) % 360
    SEP = 34
    for _ in range(500):
        o = np.argsort(th)
        moved = False
        for k in range(len(o)):
            i, j = o[k], o[(k + 1) % len(o)]
            gap = (th[j] - th[i]) % 360
            if gap < SEP - 1e-6:
                th[i] = (th[i] - (SEP - gap) / 2 - 0.1) % 360
                th[j] = (th[j] + (SEP - gap) / 2 + 0.1) % 360
                moved = True
        if not moved:
            break
    main = max(polys[iso], key=lambda r: centroid(r)[2])          # main land mass of the focal country
    rx = max(0.36 * (main[:, 0].max() - main[:, 0].min()), RMIN.get(iso, 0))   # end points on an ellipse
    ry = max(0.36 * (main[:, 1].max() - main[:, 1].min()), RMIN.get(iso, 0))   # inside the country
    for a, t_ in zip(arrows, th):
        a["end"] = (min(fx + rx * np.cos(np.radians(t_)), x1_ - 1.5), max(fy + ry * np.sin(np.radians(t_)), y0_ + 1.5))
    for kind_ in ["import", "export"]:                             # levels counted within imports / exports
        level, prev = 0, None
        for a in [a for a in arrows if a["kind"] == kind_]:
            level = level + 1 if prev is not None and abs(a["ang"] - prev) < 22 else 0
            prev = a["ang"]
            a["level"] = level
    for a in arrows:
        level = a["level"]
        a["rad"] = [0.18, 0.38, 0.58, 0.78][min(level, 3)]
        a["bulge"] = [0.04, 0.12, 0.20, 0.28][min(level, 3)]   # cap for long arrows, fraction of map width
    for a in arrows:
        kind, p, q, tab, tot, col, rad = a["kind"], a["p"], a["q"], a["tab"], a["tot"], a["col"], a["rad"]
        if kind == "import":
            st, en = q, a["end"]
        else:
            st, en = a["end"], q
        (xa, ya), (xb, yb) = st, en
        L = np.hypot(xb - xa, yb - ya)
        rad = min(rad, a["bulge"] * span / max(L, 1e-6))           # long arrows: modest, but still distinct, bulge
        if abs(xb - xa) > abs(yb - ya):                            # east-west arrows: imports bow north, exports south
            rad = abs(rad) * (np.sign(xb - xa) if kind == "export" else -np.sign(xb - xa))
        cx, cy = (xa + xb) / 2 + rad * (yb - ya), (ya + yb) / 2 - rad * (xb - xa)
        pad_y = 0.08 * (y1_ - y0_)
        if not (y0_ + pad_y < 0.5 * cy + 0.25 * (ya + yb) < y1_ - pad_y):   # curve would leave the map: bend the other way
            rad = -rad
        lw = 0.6 + 3.0 * tab.kg[p] / kmax
        axm.add_patch(FancyArrowPatch(st, en, connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>,head_length=3,head_width=2",
                                      lw=lw, color=col, zorder=4, shrinkA=1, shrinkB=1, alpha=0.9))
        conc = tab.kg[p] * 1e12 / (tab.t[p] * 1e6)
        TABLE.setdefault(iso, {"import": [], "export": []})[kind].append(
            (p, tab.t[p] / tot.t * 100, tab.kg[p] / tot.kg * 100, conc, tab.kg[p]))
        src_rows.append({"country": iso, "direction": kind, "partner": p, "food_t_yr": tab.t[p],
                         "PFAS_kg_yr": tab.kg[p], "share_quantity_pct": tab.t[p] / tot.t * 100,
                         "share_PFAS_pct": tab.kg[p] / tot.kg * 100, "conc_ng_g": conc})
    axm.set_xlim(x0, x1_)
    axm.set_ylim(y0_, y1_)
    axm.set_aspect("equal")
    axm.set_xticks([])
    axm.set_yticks([])
    for sp in axm.spines.values():
        sp.set_linewidth(0.6)



def bars(axb, iso, labels):
    """PFAS moved by trade, by food group: imports (left, green) and exports (right, blue), kg yr-1."""
    dom = d[d.iso3 == iso].groupby("food").dom_kg.sum().reindex(FOODS).fillna(0)
    im_f = fl[fl.importer == iso].groupby("food").kg.sum().reindex(FOODS).fillna(0)
    ex_f = fl[fl.exporter == iso].groupby("food").kg.sum().reindex(FOODS).fillna(0)
    for lab, sr in [("domestic", dom), ("imported", im_f), ("exported", ex_f)]:
        src_rows.append({"country": iso, "direction": lab + "_by_food", "PFAS_kg_yr": sr.sum(),
                         **{f"{k}_kg_yr": sr[k] for k in FOODS}})
    y = np.arange(len(FOODS))[::-1]
    axb.barh(y, -im_f.values, color=CIMP, height=0.68, lw=0)
    axb.barh(y, ex_f.values, color=CEXP, height=0.68, lw=0)
    m = next(v for v in [0.2, 0.4, 0.6, 0.8, 1, 1.5, 2, 3, 4, 5, 6, 8, 10] if v >= max(im_f.max(), ex_f.max()))
    axb.set_xlim(-m, m)
    axb.set_xticks([-m, -m / 2, 0, m / 2, m])
    axb.set_xticklabels([f"{abs(v):g}" for v in [-m, -m / 2, 0, m / 2, m]])
    axb.axvline(0, color=INK, lw=0.5)
    axb.set_yticks(y)
    axb.set_yticklabels(FOODS if labels else [])
    axb.set_ylim(-0.6, len(FOODS) - 0.4)
    axb.tick_params(length=2, width=0.5, pad=2)
    axb.tick_params(axis="y", length=0)
    for sp in ["top", "right", "left"]:
        axb.spines[sp].set_visible(False)
    axb.text(-m, len(FOODS) - 0.3, f"Imports\n{im_f.sum():.1f}", color=CIMP, ha="left", va="bottom", linespacing=1.0)
    axb.text(m, len(FOODS) - 0.3, f"Exports\n{ex_f.sum():.1f}", color=CEXP, ha="right", va="bottom", linespacing=1.0)
    axb.set_xlabel("PFAS (kg yr$^{-1}$)", labelpad=1)


SB = [0, 5, 10, 20, 30, 40, 100]                                  # share bins (%)
CB = [0, 0.1, 0.2, 0.3, 0.5, 2]                            # concentration bins (ng g-1)
SCM = ListedColormap(plt.get_cmap("Blues")(np.linspace(0.12, 0.92, 6)))
CCM = ListedColormap(plt.get_cmap("Purples")(np.linspace(0.12, 0.92, 5)))
SN, CN = BoundaryNorm(SB, 6), BoundaryNorm(CB, 5)


def draw_heat(axh, iso, kind, header, footer):
    """Top five partners (rows) x Food share, PFAS share, concentration (columns)."""
    rows = sorted(TABLE[iso][kind], key=lambda r: -r[4])
    col = CIMP if kind == "import" else CEXP
    for n, (p, q, m, c, _) in enumerate(rows):
        for j, (v, cm, nm) in enumerate([(q, SCM, SN), (m, SCM, SN), (c, CCM, CN)]):
            axh.add_patch(plt.Rectangle((j, 4 - n), 1, 1, fc=cm(nm(v)), ec="white", lw=1.0))
        axh.text(-0.12, 4.5 - n, NAME.get(p, p), ha="right", va="center", color=col)
    axh.set_xlim(0, 3)
    axh.set_ylim(0, 5)
    axh.axis("off")
    if footer:                                                     # column names under the last row, slanted
        for j, hh in enumerate(["Food mass", "PFAS mass", "PFAS conc."]):
            axh.text(j + 0.62, -0.15, hh, ha="right", va="top", rotation=45, rotation_mode="anchor")
    if header:
        axh.text(1.5, 5.25, "Imports" if kind == "import" else "Exports", ha="center", va="bottom",
                 color=col, fontweight="bold")


FH = 218
fig = plt.figure(figsize=(180 / 25.4, FH / 25.4))
MX, MW = 0.035, 0.465
MH = MW * 180 / FH * (WORLD[3] - WORLD[2]) / (WORLD[1] - WORLD[0])
GAP = 0.028
top = 0.966
for n, (iso, name) in enumerate(KEY):
    y0 = top - (n + 1) * MH - n * GAP
    fig.text(0.004, y0 + MH + 0.004, "ABCD"[n], fontsize=10, fontweight="bold", va="bottom", ha="left")
    fig.text(MX, y0 + MH + 0.0045, name, va="bottom", ha="left")
    axm = fig.add_axes([MX, y0, MW, MH])
    panel(axm, iso)
    for kind, x in [("import", 0.618), ("export", 0.868)]:
        draw_heat(fig.add_axes([x, y0 + MH * 0.20, 0.127, MH * 0.80]), iso, kind, n == 0, n == 3)

yb, hb = 0.044, 0.150
for n, (iso, name) in enumerate(KEY):
    x = 0.185 + n * 0.205
    axb = fig.add_axes([x, yb, 0.165, hb])
    bars(axb, iso, n == 0)
    fig.text(x - 0.028, yb + hb + 0.031, "EFGH"[n], fontsize=10, fontweight="bold", va="bottom", ha="left")

h = [Line2D([], [], color=CIMP, lw=2, label="Import"), Line2D([], [], color=CEXP, lw=2, label="Export"),
     Patch(fc=FOCAL, ec=BORDER, lw=0.3, label="Focal country"),
     Patch(fc=PARTNER, ec=BORDER, lw=0.3, label="Top five partners")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, top - 4 * MH - 3 * GAP - 0.036), ncol=4,
           frameon=False, fontsize=9, handlelength=1.6, columnspacing=1.2, handletextpad=0.4)
yk = top - 4 * MH - 3 * GAP - 0.040 - 0.035
for x, cm, nm, bb, lab in [(0.585, SCM, SN, SB, "Share of mass (%)"), (0.805, CCM, CN, CB, "PFAS conc. (ng g$^{-1}$)")]:
    cax = fig.add_axes([x, top - 4 * MH - 3 * GAP - 0.064, 0.175, 0.007])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=nm, cmap=cm), cax=cax, orientation="horizontal",
                      spacing="uniform", ticks=bb)
    cb.ax.set_xticklabels([f"{v:g}" for v in bb])
    cb.ax.tick_params(length=2, width=0.5, pad=1)
    cb.outline.set_linewidth(0.5)
    cax.set_title(lab, fontsize=9, pad=2)
fig.savefig(OUT / "Fig3_key_countries.pdf")
fig.savefig(OUT / "Fig3_key_countries.png", dpi=300)
pd.DataFrame(src_rows).round(5).to_excel(OUT / "Fig3_source_data.xlsx", index=False)
print("saved", OUT / "Fig3_key_countries.pdf")
