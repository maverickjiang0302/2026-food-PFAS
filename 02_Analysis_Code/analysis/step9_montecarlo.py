# -*- coding: utf-8 -*-
"""
step9: Monte Carlo uncertainty analysis of dietary PFAS intake (95% uncertainty intervals of the main results)

The central values of the main results use the central estimate CE of step7 (interval-censored regression); uncertainty intervals follow Chen et al. 2025 Nat Food
and Chen et al. 2019 / Zhang et al. 2021 Nat Commun: input parameters are sampled from their distributions, the calculation is repeated N times,
and the 2.5th and 97.5th percentiles are reported.

Concentration sampling for each "country × food item × compound" cell (log10 scale, parameters from mc_type / mc_mu / mc_sd / mc_lower / mc_upper of step7):
  - model (no measurement of this cell in the country, modeled): log-normal, with log10 SD sd derived from the cross-validation-calibrated 95% prediction interval (interval width / 3.92),
    and the mean kept at the central estimate (log10 center shifted down by ½·sd²·ln10), i.e. the uncertainty represents only the spread around the central value without changing it;
  - censored (measured, but partly or fully below the limit, so the true value is known only to lie in [LB, UB]): truncated normal with the model prediction as mean and the model residual σ as SD,
    truncated at [log10 LB, log10 UB] (lower limit −∞ when all non-detects);
  - measured (nearly fully detected): N(log10 measured, 0.5/√n), with 0.5 the assumed log10 SD between single samples.
Consumption (FBS per capita supply): log-normal with log10 SD 0.04 (about ±10%, assumed), independent across countries × food items.
Trade shares, import shares and body weight (65 kg) are fixed. Source countries outside the 188 countries (small islands, etc.) use the subregional median CE and are not sampled.
Within a draw, a country's concentrations are used both for its own consumption and for the food it exports (consistent).

Outputs (01_Data/02_Processed/):
  FoodPFAS_MC_intake_country.csv      EDI by country: CE (central value), MC median, 2.5% and 97.5% (without/with trade),
                                     also for national annual intake (kg/yr); probability of exceeding TWI/7
  FoodPFAS_MC_intake_continent.csv    population-weighted EDI by continent and worldwide (as above)
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import truncnorm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import step6_intake_notrade as s6   # noqa: E402

ROOT = HERE.parents[1]
P = ROOT / "01_Data" / "02_Processed"
N = 1000
SEED = 20261115
CONS_SD = 0.04          # log10 SD of consumption (about ±10%)
BW = s6.BW
TWI_DAY = 4.4 / 7
CONT = ["Africa", "Asia", "Europe", "North America", "Oceania", "South America"]
# source × consumption matrix by continent (consistent with Figs. 1 and 2)
REGIONS = ["Europe", "Asia", "North America", "South America", "Africa", "Oceania"]


def main():
    rng = np.random.default_rng(SEED)
    g = pd.read_csv(P / "FoodPFAS_global_concentration_long.csv")
    tc = pd.read_csv(P / "FoodPFAS_trade_conc_country_item.csv")
    ci = pd.read_csv(P / "FoodPFAS_trade_intake_country.csv")
    fl = pd.read_csv(P / "FoodPFAS_trade_virtual_flows.csv", usecols=["importer", "exporter", "item", "share"])

    g = g.sort_values(["iso3", "item", "compound"]).reset_index(drop=True)
    countries = sorted(g.iso3.unique())
    cidx = {c: i for i, c in enumerate(countries)}

    # ---------- concentration sampling ----------
    C = np.empty((len(g), N), dtype=np.float32)
    z = rng.standard_normal((len(g), N)).astype(np.float32)
    mu, sd = g.mc_mu.values, g.mc_sd.fillna(0.3).values
    t = g.mc_type.values
    # modeled and measured cells: log-normal with the mean kept at the central value (log10 center shifted down by ½·σ²·ln10);
    # otherwise symmetric sampling on the log scale would raise the mean on the original scale by a factor exp(½(σ ln10)²) and bias the results upward
    for kind in ["model", "measured"]:
        m = t == kind
        C[m] = 10 ** (mu[m, None] - 0.5 * sd[m, None] ** 2 * np.log(10) + sd[m, None] * z[m])
    m = np.where(t == "censored")[0]
    lo = np.where(np.isfinite(g.mc_lower.values), g.mc_lower.values, -np.inf)
    up = g.mc_upper.values
    a = (lo[m] - mu[m]) / sd[m]
    b = (up[m] - mu[m]) / sd[m]
    y = truncnorm.rvs(a[:, None], b[:, None], loc=mu[m, None], scale=sd[m, None], size=(len(m), N), random_state=rng)
    C[m] = (10 ** y).astype(np.float32)
    C[g.CE_ng_g.values <= 0] = 0
    print(f"  concentration sampling: {len(g):,} cells × {N} draws (model {int((t == 'model').sum())}, interval censored {len(m)}, measured {int((t == 'measured').sum())})")

    # ---------- consumption, import shares ----------
    key = g[["iso3", "item", "compound"]]
    tcm = key.merge(tc[["iso3", "item", "compound", "alpha", "g_day", "imp_CE"]], on=["iso3", "item", "compound"], how="left")
    alpha = tcm.alpha.fillna(0).values.astype(np.float32)
    gday = tcm.g_day.fillna(0).values.astype(np.float32)
    ci_item = g.groupby(["iso3", "item"]).ngroup().values           # one consumption draw shared by each country × food item
    G = gday[:, None] * (10 ** (CONS_SD * rng.standard_normal((ci_item.max() + 1, N)))).astype(np.float32)[ci_item]

    # ---------- concentration of the imported part: Σ share × source-country concentration ----------
    att = s6.load_att()
    ce_sub = g.groupby(["subregion", "item", "compound"]).CE_ng_g.median()          # the global dataset includes subregions
    ce_glob = g.groupby(["item", "compound"]).CE_ng_g.median()
    row = {k: i for i, k in enumerate(zip(g.iso3, g["item"], g.compound))}
    IMP = np.zeros_like(C)
    has_imp = np.zeros(len(g), dtype=bool)
    fl = fl[fl["item"].isin(set(g["item"]))]
    for (imp, it), d in fl.groupby(["importer", "item"]):
        if imp not in cidx:
            continue
        for k in s6.EFSA4:
            r_imp = row.get((imp, it, k))
            if r_imp is None:
                continue
            acc = np.zeros(N, dtype=np.float32)
            for ex, sh in zip(d.exporter, d.share):
                r = row.get((ex, it, k))
                if r is not None:
                    acc += sh * C[r]
                else:
                    sub = att.subregion.get(ex)
                    v = ce_sub.get((sub, it, k), ce_glob.get((it, k), 0.0))
                    acc += sh * np.float32(v)
            IMP[r_imp] = acc
            has_imp[r_imp] = True
    nb = ~has_imp & (alpha > 0)                                    # imports without bilateral partners (Cuba, Meat, Other): as in step8,
    IMP[nb] = tcm.imp_CE.fillna(0).values[nb, None].astype(np.float32)   # the global export-weighted mean concentration is used (fixed)
    IMP[~has_imp & ~nb] = C[~has_imp & ~nb]
    EFF = (1 - alpha[:, None]) * C + alpha[:, None] * IMP

    # ---------- EDI with trade split by source region: domestic production goes to the country's region, imports to the exporter's region ----------
    cont_of = g.drop_duplicates("iso3").set_index("iso3").continent.to_dict()
    ridx = {r: i for i, r in enumerate(REGIONS)}
    reg_row = np.array([ridx[cont_of[c]] for c in g.iso3])
    SRC = np.zeros((len(countries), len(REGIONS), N), dtype=np.float64)        # part of each country's EDI from each region
    gi0 = g.iso3.map(cidx).values
    own = ((1 - alpha[:, None]) * C + np.where(has_imp, 0, 1)[:, None] * alpha[:, None] * IMP) * G / BW   # imports without bilateral partners go to the country's own continent
    np.add.at(SRC, (gi0, reg_row), own)
    for (imp, it), d in fl.groupby(["importer", "item"]):
        if imp not in cidx:
            continue
        for k in s6.EFSA4:
            r_imp = row.get((imp, it, k))
            if r_imp is None:
                continue
            for ex, sh in zip(d.exporter, d.share):
                r = row.get((ex, it, k))
                if r is not None:
                    x = sh * C[r]
                else:
                    sub = att.subregion.get(ex)
                    x = sh * np.full(N, ce_sub.get((sub, it, k), ce_glob.get((it, k), 0.0)), dtype=np.float32)
                rg = cont_of.get(ex)
                rg = ridx.get(rg, reg_row[r_imp])                              # exporters outside the 188 countries (~0.4%) → continent of the importer, as in the figures
                SRC[cidx[imp], rg] += alpha[r_imp] * x * G[r_imp] / BW

    # ---------- EDI by country ----------
    gi = g.iso3.map(cidx).values
    def per_country(X):
        out = np.zeros((len(countries), N), dtype=np.float64)
        np.add.at(out, gi, X * G / BW)
        return out
    E0, E1 = per_country(C), per_country(EFF)
    rr = SRC.sum(axis=1).mean(1) / E1.mean(1)
    print(f"  sum of source-split parts / EDI with trade: {rr.min():.4f}–{rr.max():.4f}")

    res = pd.DataFrame({"iso3": countries})
    ci = ci.set_index("iso3").reindex(countries)
    pop = ci.population.values
    for lab, E, ce_col in [("notrade", E0, "EDI_notrade_CE"), ("trade", E1, "EDI_trade_CE")]:
        res[f"EDI_{lab}_CE"] = ci[ce_col].values
        res[f"EDI_{lab}_MCmedian"] = np.median(E, axis=1)
        res[f"EDI_{lab}_p2.5"] = np.percentile(E, 2.5, axis=1)
        res[f"EDI_{lab}_p97.5"] = np.percentile(E, 97.5, axis=1)
        res[f"P_exceed_TWI7_{lab}"] = (E > TWI_DAY).mean(axis=1)
        T = E * BW * pop[:, None] * 365 / 1e12
        res[f"total_{lab}_CE_kg_yr"] = res[f"EDI_{lab}_CE"] * BW * pop * 365 / 1e12
        res[f"total_{lab}_p2.5_kg_yr"] = np.percentile(T, 2.5, axis=1)
        res[f"total_{lab}_p97.5_kg_yr"] = np.percentile(T, 97.5, axis=1)
    for c in ["grade", "continent", "population", "EDI_notrade_LB", "EDI_notrade_UB", "EDI_trade_LB", "EDI_trade_UB"]:
        res[c] = ci[c].values
    res.to_csv(P / "FoodPFAS_MC_intake_country.csv", index=False, encoding="utf-8-sig")

    # ---------- continents and world (population-weighted) ----------
    rows = []
    cont = ci.continent.values
    for k in CONT + ["World"]:
        sel = np.ones(len(countries), bool) if k == "World" else (cont == k)
        w = pop[sel] / pop[sel].sum()
        r = {"region": k, "n_countries": int(sel.sum()), "population_million": pop[sel].sum() / 1e6}
        for lab, E, ce_col in [("notrade", E0, "EDI_notrade_CE"), ("trade", E1, "EDI_trade_CE")]:
            pw = (E[sel] * w[:, None]).sum(axis=0)
            r[f"EDI_{lab}_CE"] = float((ci[ce_col].values[sel] * w).sum())
            r[f"EDI_{lab}_p2.5"], r[f"EDI_{lab}_p97.5"] = np.percentile(pw, [2.5, 97.5])
            for bnd in ["LB", "UB"]:
                r[f"EDI_{lab}_{bnd}"] = float((ci[f"EDI_{lab}_{bnd}"].values[sel] * w).sum())
            tot = (E[sel] * BW * pop[sel, None] * 365 / 1e12).sum(axis=0)
            r[f"total_{lab}_CE_kg_yr"] = float((ci[ce_col].values[sel] * BW * pop[sel] * 365 / 1e12).sum())
            r[f"total_{lab}_p2.5_kg_yr"], r[f"total_{lab}_p97.5_kg_yr"] = np.percentile(tot, [2.5, 97.5])
        rows.append(r)
    rc = pd.DataFrame(rows)
    rc.to_csv(P / "FoodPFAS_MC_intake_continent.csv", index=False, encoding="utf-8-sig")

    # ---------- continent × continent: share (%) of the EDI of the consuming region from each source region, with 95% intervals ----------
    creg = np.array([ridx[cont_of[c]] for c in countries])
    out = []
    for j, rc_ in enumerate(REGIONS):                                       # consuming region
        sel = creg == j
        w = pop[sel] / pop[sel].sum()
        S = (SRC[sel] * w[:, None, None]).sum(axis=0)                       # region × N, population-weighted EDI by source
        tot = S.sum(axis=0)
        for i, rs in enumerate(REGIONS):                                    # source region
            pct = S[i] / tot * 100
            kg = (SRC[sel, i] * BW * pop[sel, None] * 365 / 1e12).sum(axis=0)
            out.append({"consumer_region": rc_, "source_region": rs, "pct_MCmedian": np.median(pct),
                        "pct_p2.5": np.percentile(pct, 2.5), "pct_p97.5": np.percentile(pct, 97.5),
                        "EDI_MCmedian": np.median(S[i]), "EDI_p2.5": np.percentile(S[i], 2.5),
                        "EDI_p97.5": np.percentile(S[i], 97.5), "kg_yr_MCmedian": np.median(kg),
                        "kg_yr_p2.5": np.percentile(kg, 2.5), "kg_yr_p97.5": np.percentile(kg, 97.5),
                        "EDI_trade_region_p2.5": np.percentile(tot, 2.5), "EDI_trade_region_p97.5": np.percentile(tot, 97.5),
                        "n_countries": int(sel.sum()), "population_million": pop[sel].sum() / 1e6})
    pd.DataFrame(out).to_csv(P / "FoodPFAS_MC_continent_matrix.csv", index=False, encoding="utf-8-sig")
    KG = SRC * BW * pop[:, None, None] * 365 / 1e12                          # country × source region × N, kg/yr
    exp = []
    for i, rs in enumerate(REGIONS):                                        # PFAS supplied by each source continent to other continents
        x = KG[creg != i, i].sum(axis=0)
        exp.append({"source_region": rs, "export_kg_yr_MCmedian": np.median(x), "export_kg_yr_p2.5": np.percentile(x, 2.5),
                    "export_kg_yr_p97.5": np.percentile(x, 97.5)})
    pd.DataFrame(exp).to_csv(P / "FoodPFAS_MC_continent_exports.csv", index=False, encoding="utf-8-sig")

    print(rc[["region", "EDI_notrade_LB", "EDI_notrade_CE", "EDI_notrade_p2.5", "EDI_notrade_p97.5", "EDI_notrade_UB",
              "EDI_trade_CE", "total_notrade_CE_kg_yr", "total_notrade_p2.5_kg_yr", "total_notrade_p97.5_kg_yr"]].round(2).to_string(index=False))
    print(f"  countries with CE above TWI/7: without trade {(res.EDI_notrade_CE > TWI_DAY).sum()}, with trade {(res.EDI_trade_CE > TWI_DAY).sum()}; "
          f"countries with exceedance probability > 95%: {(res.P_exceed_TWI7_notrade > 0.95).sum()}")
    chk = (res.EDI_notrade_CE >= res["EDI_notrade_p2.5"]) & (res.EDI_notrade_CE <= res["EDI_notrade_p97.5"])
    print(f"  countries with CE inside the MC 95% interval: {chk.sum()} / {len(res)}")


if __name__ == "__main__":
    main()
