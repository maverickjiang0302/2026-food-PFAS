# -*- coding: utf-8 -*-
"""
step7: complete the global EFSA-4 concentration dataset for "country × food item × compound" and calibrate the errors of the estimates
Inputs: step6 cleaning rules and concentration summaries (functions imported from step6_intake_notrade.py); FAOSTAT FBS (consumption, used only to define the countries and food items)
Outputs (01_Data/02_Processed/):
  FoodPFAS_global_concentration_dataset.xlsx   global dataset + methods + validation results + intake by country computed from it
  FoodPFAS_global_concentration_long.csv       the same data in long format

Why not the "median substitution" of step6: the step6 leave-one-country-out validation shows that borrowing subregional/income-group/global medians places only ~30% of predictions within a factor of 2 of the measurements,
and the hierarchy is no better than the global median alone. The reason is that median substitution ignores "the concentration level of other foods in the same country" (e.g. fish and meat are both high in China,
so vegetables are probably high too). Approaches in the literature:
  - Chen 2019 / Zhang 2021 / Chen 2025: hierarchical substitution (same region, global mean, same species group × same sea area);
  - research plan (appendix), part 5, items 5 and 6: hierarchical "partial pooling" by food + leave-one-country-out cross-validation + widened prediction intervals;
  - Zhang 2021: concentrations treated as log-normal, with uncertainty propagated on the log scale.
This script combines these approaches into one additive model on the log scale (equivalent to partial pooling with random effects), selects the pooling strength by cross-validation and calibrates the prediction intervals.

Model (log scale; detected cells y = log10(MB), MB = (LB + UB) / 2; cells with all non-detects are censored, i.e. only y < log10(UB) is known,
and are handled iteratively by EM, replacing them in each round with the conditional expectation of a truncated normal E[y | y < log10 UB], so that non-detects with high limits of detection are not mistaken for "high concentrations"):
  y[c, i, k] = μ + a[i, k]                       food item × compound (global baseline; fish split as in FBS into freshwater, demersal, pelagic, crustaceans, cephalopods, molluscs, etc.)
             + u[c] + u[c, k]                     overall country level and country × compound (e.g. PFOA generally high in a country); estimated only for countries with data on at least two food groups,
                                                  otherwise a high value in one group (e.g. only fish measured) would be extended to all foods of the country
             + v[c, p]                            country × food group (p: fish and seafood, meat, offal, milk, eggs, cereals, vegetables, fruits, starchy roots, pulses)
             + r[s] + r[s, p] + g[q] + g[q, p]    subregion, income group and their × food group terms (used when a country has no data at all)
             + ε
  Effects are shrunk by ridge regression (L2 penalty): for data-rich countries the effects stay close to their own measurements; for data-poor countries they are pulled toward the region/income group/world.
  Shrinkage strength (scale factors of each group of columns): country effects are selected by "food left out" and region/income-group effects by "country left out" cross-validation, with errors averaged within and then across countries so that data-rich countries do not dominate. Observations are weighted by sample number: w = √n (capped at 30), so effects of countries with few samples are shrunk more.
  Records with data only at the food-group level (e.g. "Fish & seafood (mixed)", "Cereals (mixed)", "Meat (mixed)") enter the model as separate "mixed" food items to estimate v[c, p].

LB / UB: the model estimates MB. LB and UB of estimates are derived from the ΣLB/ΣMB and ΣUB/ΣMB ratios of the same food item × compound in the global measurements.
Prediction intervals: 2.5th and 97.5th percentiles of the cross-validation residuals, calibrated separately for three scenarios ("same food group measured in country / only other foods measured in country / no data in country"),
          so that the 95% interval covers 95% of the validation data (empirical calibration).

Fish: fish are currently estimated by the 8 FBS fish items (a coarse version of the ISSCAAP species groups of Chen 2025) × country × sea-area proxy (country/subregion effects).
    Once FishStat data are available, switch to the Chen 2025 method: concentrations by species group × FAO fishing area, weighted by the fishing areas of the fish each country consumes;
    trophic-level differences can be corrected with the trophic magnification factors (TMF) of Ricolfi 2025: C(TL) = C(TL0) × TMF^(TL − TL0).
Only some compounds missing: a[i, k] and u[c, k] carry the level of measured compounds in the same food to unmeasured compounds (comparable to the MeHg/THg ratio used by Chen 2019).
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import Ridge

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import step6_intake_notrade as s6   # noqa: E402

P = s6.P
SEED = 1
GRID_LOG = []
MEAS_SD = 0.5    # sampling error of measured means: log10 SD between single samples ≈ 0.5 (assumed); error of the mean = 0.5/√n
N0_SHRINK = 3.0                                   # "prior sample number" for shrinking small-sample measurements toward the model
GRID = [0.1, 0.3, 1.0, 3.0]                       # scale factors of each group of effect columns (larger = weaker shrinkage)
FLOOR = 1e-4                                 # ng/g, floor before taking logs
# Labels of "mixed" (group-level) food items. The "~n" prefix keeps their sort order after all FBS items and in a fixed order,
# which determines the random assignment of cross-validation folds (changing it changes the folds and the selected shrinkage).
MIX_ORDER = ["Offal", "Milk", "Fruits", "Meat", "Vegetables", "Starchy roots", "Eggs", "Cereals", "Pulses & nuts", "Fish & seafood"]
MIXED = {p: f"~{n} {p} (mixed)" for n, p in enumerate(MIX_ORDER)}
MIX2MOD = {v: k for k, v in MIXED.items()}


# ---------------- 1. Observations: country × food item × compound ----------------
def observations():
    x = s6.load_conc()
    x = x[~(x.data_type.eq("official") & x.sampling_strategy.astype(str).str.contains("Selective", case=False))].copy()
    x["item2"] = x["item"].fillna(x["pool"].map(MIXED))
    c = s6.wmean_rep(x, ["iso3", "item2", "compound"])
    c["pool"] = c.item2.map(lambda i: "Offal" if i == "Offals, Edible" else s6.ITEM2MOD.get(i, MIX2MOD.get(i, i)))
    c["MB"] = (c.LB + c.UB) / 2
    # Interval censoring: the true concentration lies in [LB, UB]. Fully detected cells have LB ≈ UB (interval width ≤ 1.25x, treated as exact);
    # partly detected cells (some samples below the limit) and cells with all non-detects (LB = 0) are known only as intervals and estimated by the model within the interval.
    c["cens"] = c.LB <= 0                              # all non-detects
    c["exact"] = (c.LB > 0) & (c.UB <= 1.25 * c.LB)    # (nearly) all detected
    c["c"] = np.log10(c.UB.clip(lower=FLOOR))          # upper end of the interval
    c["lo"] = np.where(c.LB > 0, np.log10(c.LB.clip(lower=FLOOR)), -np.inf)   # lower end of the interval (−∞ when all non-detects)
    c["y"] = np.log10(c.MB.clip(lower=FLOOR))
    c["w"] = np.sqrt(c.n.clip(lower=1, upper=900))   # √n, capped at 30: data with few samples have less influence on country effects
    c["w"] = c.w / c.w.mean()                         # normalized (mean 1), so the penalty is relative to the amount of data
    att = s6.load_att()
    c = c.join(att[["subregion", "income"]], on="iso3")
    c["subregion"] = c.subregion.fillna("Unknown")
    c["income"] = c.income.fillna("Unknown")
    c = c[c.iso3 != "ATA"]                             # Antarctica has no population
    return c.rename(columns={"item2": "item"})


# ---------------- 2. Design matrix ----------------
GROUPS = ["ik", "c", "ck", "cp", "s", "sp", "q", "qp"]


MIN_POOLS = 2   # minimum number of food groups with data before the "overall country level" is estimated (otherwise a high value in one group is extended to all foods)


def keys(d, eligible=None):
    ce = d.iso3.where(d.iso3.isin(eligible)) if eligible is not None else d.iso3
    return {"ik": d["item"] + "|" + d.compound, "c": ce, "ck": ce + "|" + d.compound, "cp": d.iso3 + "|" + d["pool"],
            "s": d.subregion, "sp": d.subregion + "|" + d["pool"], "q": d.income, "qp": d.income + "|" + d["pool"]}


# Column order of the design matrix. The food-group and "Unknown" labels were originally non-ASCII (CJK) strings that sorted
# after all ASCII labels; the iterative ridge solver (lsqr) depends slightly on column order, so the original order is kept
# to reproduce the published results exactly.
LEGACY_RANK = {"Offal": 0, "Milk": 1, "Fruits": 2, "Meat": 3, "Vegetables": 4, "Starchy roots": 5, "Eggs": 6,
               "Cereals": 7, "Pulses & nuts": 8, "Fish & seafood": 9, "Unknown": 10}


LEGACY_GROUPS = {"cp", "s", "sp", "q", "qp"}   # groups whose keys contain food-group or "Unknown" labels


def legacy_key(v):
    return "|".join(chr(0x4E00 + LEGACY_RANK[t]) if t in LEGACY_RANK else t for t in v.split("|"))


class Model:
    def __init__(self, scale):
        self.scale = scale          # dict group -> column scale factor

    def _X(self, d, fit=False):
        if fit:
            pools = d.groupby("iso3")["pool"].nunique()
            self.eligible = set(pools[pools >= MIN_POOLS].index)
        k = keys(d, self.eligible)
        if fit:
            self.levels = {g: {v: j for j, v in enumerate(sorted(set(k[g].dropna()), key=legacy_key if g in LEGACY_GROUPS else None))} for g in GROUPS}
        blocks = []
        for g in GROUPS:
            idx = k[g].map(self.levels[g])
            ok = idx.notna().values
            rows = np.arange(len(d))[ok]
            m = sparse.csr_matrix((np.full(ok.sum(), self.scale[g]), (rows, idx[ok].astype(int).values)),
                                  shape=(len(d), len(self.levels[g])))
            blocks.append(m)
        return sparse.hstack(blocks).tocsr()

    def fit(self, d):
        self.r = Ridge(alpha=1.0, solver="lsqr", fit_intercept=True, random_state=SEED)
        self.r.fit(self._X(d, fit=True), d.y.values, sample_weight=d.w.values)
        return self

    def predict(self, d):
        return self.r.predict(self._X(d))


EM_ITER = 15


def trunc_mean(mu, sig, lo, hi):
    """Expectation of the normal distribution N(mu, sig) truncated to (lo, hi)"""
    from scipy.stats import norm
    a, b = (lo - mu) / sig, (hi - mu) / sig
    z = np.clip(norm.cdf(b) - norm.cdf(a), 1e-12, None)
    m = mu + sig * (norm.pdf(a) - norm.pdf(b)) / z
    return np.clip(m, lo, hi)


def fit_em(d, scale):
    """Interval-censored regression (EM): (nearly) fully detected cells use log10(MB); partly detected cells are known only as log10 LB < y < log10 UB;
    cells with all non-detects are known only as y < log10 UB. In each round, using the current predictions μ and the residual SD σ (estimated from the exact cells),
    interval cells are replaced by the conditional expectation of a truncated normal E[y | interval] and the model is refitted (EM algorithm for a Tobit-type model)."""
    ex = d.exact.values
    m = Model(scale).fit(d[ex]) if ex.sum() > 0 else Model(scale).fit(d)
    for _ in range(EM_ITER):
        mu = m.predict(d)
        r = (d.y.values - mu)[ex]
        sig = max(np.sqrt(np.average(r ** 2, weights=d.w.values[ex])), 0.1)
        y = np.where(ex, d.y.values, trunc_mean(mu, sig, d.lo.values, d.c.values))
        m = Model(scale).fit(d.assign(y=y))
    m.sigma = sig
    return m


def default_scale(sc_country, sc_inter, sc_region):
    return {"ik": 10.0, "c": sc_country, "ck": sc_inter, "cp": sc_inter, "s": sc_region, "sp": sc_region,
            "q": sc_region, "qp": sc_region}


# ---------------- 3. Cross-validation ----------------
def folds(d, by, k=10):
    g = d[by].astype(str).agg("|".join, axis=1) if isinstance(by, list) else d[by]
    u = pd.Series(g.unique()).sample(frac=1, random_state=SEED).values
    f = {v: i % k for i, v in enumerate(u)}
    return g.map(f).values


def baseline_median(train, test):
    """Median substitution of step6: same subregion → same income group → global (medians of country values, at least 2 countries)"""
    out = []
    for _, r in test.iterrows():
        o = train[(train["item"] == r["item"]) & (train.compound == r.compound) & (train.iso3 != r.iso3)]
        val = np.nan
        for key in ["subregion", "income"]:
            sub = o[o[key] == r[key]]
            if sub.iso3.nunique() >= 2:
                val = sub.y.median()
                break
        if np.isnan(val) and len(o):
            val = o.y.median()
        out.append(val)
    return np.array(out)


def cross_validate(d, scale, scenario):
    """scenario = 'food': food left out (a whole country × food item removed); 'country': country left out (the whole country removed)"""
    by = ["iso3", "item"] if scenario == "food" else "iso3"
    f = folds(d, by)
    pred = np.full(len(d), np.nan)
    base = np.full(len(d), np.nan)
    for k in range(10):
        tr, te = d[f != k], d[f == k]
        pred[f == k] = fit_em(tr, scale).predict(te)
        base[f == k] = baseline_median(tr[tr.exact], te)
    return pred, base


def scores(obs, pred):
    e = pred - obs
    ok = ~np.isnan(e)
    e = e[ok]
    return {"n": int(ok.sum()), "Within 2x": float(np.mean(np.abs(e) <= np.log10(2))),
            "Within 10x": float(np.mean(np.abs(e) <= 1)), "Median abs log10 error": float(np.median(np.abs(e))),
            "Bias (mean log10 error)": float(np.mean(e))}


# ---------------- 4. Main workflow ----------------
def main():
    d = observations()
    pos = d[d.UB > 0].reset_index(drop=True)
    print(f"  observations: {len(pos)} country × food item × compound cells ({int(pos.cens.sum())} with all non-detects, treated as censored), {pos.iso3.nunique()} countries")

    # 4.1 Shrinkage strength: country effects are selected by "food left out" cross-validation (they act when other foods are measured in the country);
    #     region/income-group effects by "country left out" cross-validation (they act only when a whole country lacks data, as for the 140 grade-C countries).
    #     Errors are computed only on detected cells, averaged within and then across countries (so data-rich countries do not dominate). Two alternating rounds; the score table is printed.
    det = pos.exact.values          # cross-validation is scored only on (nearly) fully detected cells (true value known)

    def cv_err(sc, scen):
        f = folds(pos, ["iso3", "item"] if scen == "food" else "iso3")
        pr = np.full(len(pos), np.nan)
        for k in range(10):
            pr[f == k] = fit_em(pos[f != k], sc).predict(pos[f == k])
        e = pd.Series(np.abs(pr - pos.y.values)[det])
        return e.groupby(pos.iso3.values[det]).mean().mean()

    sc_c, sc_i, sc_r = 1.0, 1.0, 1.0
    grid_log = []
    for rnd in range(2):
        res = {(a, b): cv_err(default_scale(a, b, sc_r), "food") for a in GRID for b in GRID}
        sc_c, sc_i = min(res, key=res.get)
        grid_log += [{"Round": rnd + 1, "Cross-validation": "Food left out", "Country": a, "Country × compound/group": b, "Region/income group": sc_r, "Mean log10 error": v} for (a, b), v in res.items()]
        res_r = {c: cv_err(default_scale(sc_c, sc_i, c), "country") for c in GRID}
        sc_r = min(res_r, key=res_r.get)
        grid_log += [{"Round": rnd + 1, "Cross-validation": "Country left out", "Country": sc_c, "Country × compound/group": sc_i, "Region/income group": c, "Mean log10 error": v} for c, v in res_r.items()]
    best_s = default_scale(sc_c, sc_i, sc_r)
    GRID_LOG.extend(grid_log)
    gl = pd.DataFrame(grid_log)
    print(gl[gl["Round"] == 2].sort_values(["Cross-validation", "Mean log10 error"]).groupby("Cross-validation").head(4).round(3).to_string(index=False))
    print(f"  selected scale factors: country {sc_c}, country × compound/group {sc_i}, region/income group {sc_r}")

    # 4.2 Cross-validation in two scenarios: model vs median substitution
    val_rows, resid = [], {}
    for scen, lab in [("food", "Food left out (other foods measured in country)"), ("country", "Country left out")]:
        pr, bs = cross_validate(pos, best_s, scen)
        det = pos.exact.values          # cross-validation is scored only on (nearly) fully detected cells (true value known)
        for meth, v in [("Model (censored regression + partial pooling)", pr), ("Median substitution (step6)", bs)]:
            val_rows.append({"Scenario": lab, "Method": meth, **scores(pos.y.values[det], v[det])})
        r = np.where(det, pr - pos.y.values, np.nan)      # prediction intervals are calibrated only on detected cells
        if scen == "food":
            same_pool = pos.groupby(["iso3", "pool"]).item.transform("nunique") > 1
            resid["Same food group measured in country"] = r[same_pool.values]
            resid["Only other foods measured in country"] = r[~same_pool.values]
        else:
            resid["No data in country"] = r
        pos[f"cv_pred_{scen}"] = pr
    val = pd.DataFrame(val_rows)
    bym = []
    for scen, lab in [("food", "Food left out"), ("country", "Country left out")]:
        for p_, g in pos.groupby("pool"):
            g = g[g.exact]
            bym.append({"Scenario": lab, "Method": "Model (censored regression + partial pooling)", "Food group": p_, **scores(g.y.values, g[f"cv_pred_{scen}"].values)})
    pos[["iso3", "item", "pool", "compound", "LB", "UB", "MB", "n", "exact", "cens", "y", "cv_pred_food", "cv_pred_country"]].to_csv(
        P / "FoodPFAS_global_concentration_cv_predictions.csv", index=False, encoding="utf-8-sig")   # used for the supplementary figure (model validation)
    for k_, g in pos[pos.exact].groupby("compound"):
        bym.append({"Scenario": "Food left out", "Method": "Model (censored regression + partial pooling)", "Food group": f"Compound {k_}", **scores(g.y.values, g["cv_pred_food"].values)})
    val = pd.concat([val, pd.DataFrame(bym)], ignore_index=True)
    print(val.round(3).to_string(index=False))
    q = {k: (np.nanquantile(v, 0.025), np.nanquantile(v, 0.975)) for k, v in resid.items()}
    cal = pd.DataFrame([{"Scenario": k, "Residual 2.5%": lo, "Residual 97.5%": hi, "Interval factor low": 10 ** lo, "Interval factor high": 10 ** hi,
                         "n": int(np.sum(~np.isnan(resid[k])))} for k, (lo, hi) in q.items()])
    print(cal.round(3).to_string(index=False))

    # 4.3 Fit to all data and predict worldwide
    model = fit_em(pos, best_s)
    fbs = s6.load_fbs()
    att = s6.load_att()
    countries = sorted(set(fbs.iso3))                  # only countries with consumption (FBS) are kept; countries/areas without consumption are not in the dataset
    keep, _ = s6.adequate_items(d)
    items = [i for i in s6.ITEM2MOD if i in keep]     # food items with too few measurements are excluded (as in step6)
    print(f"  food items excluded: {', '.join(sorted(set(s6.ITEM2MOD) - keep))}")
    grid = pd.MultiIndex.from_product([countries, items, s6.EFSA4], names=["iso3", "item", "compound"]).to_frame(index=False)
    grid["module"] = grid["item"].map(s6.ITEM2MOD)
    grid["pool"] = np.where(grid["item"].eq("Offals, Edible"), "Offal", grid.module)
    grid = grid.join(att[["continent", "subregion", "income"]], on="iso3")
    grid["subregion"] = grid.subregion.fillna("Unknown")
    grid["income"] = grid.income.fillna("Unknown")
    grid["pred_log10_MB"] = model.predict(grid)
    obs = d[["iso3", "item", "compound", "LB", "UB", "MB", "n", "n_datasets"]]
    grid = grid.merge(obs, on=["iso3", "item", "compound"], how="left")

    has_c = set(d.iso3)
    has_cp = set(zip(d.iso3, d["pool"]))
    grid["status"] = np.select(
        [grid.MB.notna(),
         [(c, p) in has_cp for c, p in zip(grid.iso3, grid["pool"])],
         grid.iso3.isin(has_c)],
        ["Measured", "Modeled (same food group measured in country)", "Modeled (only other foods measured in country)"], "Modeled (no data in country)")
    def ratios(by):   # ratios of sums ΣLB/ΣMB, ΣUB/ΣMB (medians would become 0 because of the many non-detects)
        t = d[d.MB > 0].groupby(by)[["LB", "UB", "MB"]].sum()
        return pd.DataFrame({"rl": t.LB / t.MB, "ru": t.UB / t.MB})
    ratio, rmod = ratios(["item", "compound"]), ratios(["pool", "compound"])
    grid = grid.join(ratio, on=["item", "compound"]).join(rmod.add_suffix("_p"), on=["pool", "compound"])
    grid["rl"] = grid.rl.fillna(grid.rl_p).fillna(0.5)
    grid["ru"] = grid.ru.fillna(grid.ru_p).fillna(1.5)
    est = grid.status != "Measured"
    mb_hat = 10 ** grid.pred_log10_MB
    # Small-sample measurements are shrunk toward the model (posterior mean, empirical Bayes): log10 MB_final = (n·log10 measured + N0·model) / (n + N0), N0 = 3.
    # One sample gives the measurement a weight of 25%, 3 samples 50%, 30 samples 91%. Applied only to measured cells with detections; cells with all non-detects keep the measurement.
    det_meas = ~est & (grid.LB > 0) & (grid.MB > 0)
    n_obs = pd.to_numeric(grid.n, errors="coerce").fillna(1).clip(lower=1)
    wt = np.where(det_meas, n_obs / (n_obs + N0_SHRINK), 1.0)
    log_mix = wt * np.log10(grid.MB.where(grid.MB > 0, 1)) + (1 - wt) * grid.pred_log10_MB
    fac = np.where(det_meas, 10 ** log_mix / grid.MB.where(grid.MB > 0, 1), 1.0)
    grid["shrink_weight_measured"] = np.where(~est, wt, np.nan)
    grid["MB_final"] = np.where(est, mb_hat, grid.MB * fac)
    grid["LB_final"] = np.where(est, mb_hat * grid.rl, grid.LB * fac)
    grid["UB_final"] = np.where(est, mb_hat * grid.ru, grid.UB * fac)
    print(f"  small-sample shrinkage: {int(det_meas.sum())} measured cells with detections, {int((det_meas & (wt < 0.5)).sum())} with measurement weight < 0.5 (n < 3)")
    scen = grid.status.map({"Modeled (same food group measured in country)": "Same food group measured in country", "Modeled (only other foods measured in country)": "Only other foods measured in country",
                            "Modeled (no data in country)": "No data in country"})
    lo = scen.map({k: v[0] for k, v in q.items()})
    hi = scen.map({k: v[1] for k, v in q.items()})
    grid["MB_PI95_low"] = np.where(est, 10 ** (grid.pred_log10_MB + lo), np.nan)
    grid["MB_PI95_high"] = np.where(est, 10 ** (grid.pred_log10_MB + hi), np.nan)
    # Central estimate CE (main results):
    #   - measured cells with detections: measured MB (small samples shrunk toward the model);
    #   - measured cells with all non-detects: not "half the limit of detection" but the conditional expectation of the censored regression E[y | y < log10 UB]
    #     (inferred from detected data on the same food in other countries and other foods in the same country, and always below the limit; the model-based approach recommended by the EFSA 2010 guidance on left-censored data);
    #   - modeled cells: model prediction.
    # Monte Carlo sampling parameters are recorded as well (log10 scale): mc_mu, mc_sd, mc_upper (truncation limit of censored cells).
    lo_obs = np.where(grid.LB > 0, np.log10(grid.LB.clip(lower=FLOOR)), -np.inf)
    c_up = np.log10(grid.UB.where(grid.UB > 0, np.nan))
    exact_meas = ~est & (grid.LB > 0) & (grid.UB <= 1.25 * grid.LB)
    nd_meas = ~est & ~exact_meas & (grid.UB > 0)                 # partly detected + all non-detects: interval censored
    cond = trunc_mean(grid.pred_log10_MB.values, model.sigma, lo_obs, c_up.values)
    grid["CE_final"] = np.where(est, mb_hat, np.where(nd_meas, 10 ** cond, grid.MB * fac))
    grid["CE_final"] = grid.CE_final.fillna(0)
    meas = ~est
    grid.loc[meas, "CE_final"] = grid.loc[meas, "CE_final"].clip(grid.loc[meas, "LB_final"], grid.loc[meas, "UB_final"])   # measured cells stay within [LB, UB]
    pi_sd = (np.log10(grid.MB_PI95_high) - np.log10(grid.MB_PI95_low)) / (2 * 1.96)
    grid["mc_type"] = np.where(est, "model", np.where(nd_meas, "censored", "measured"))
    grid["mc_mu"] = np.where(est | nd_meas, grid.pred_log10_MB, np.log10(grid.CE_final.clip(lower=1e-9)))
    grid["mc_sd"] = np.where(est, pi_sd, np.where(nd_meas, model.sigma, MEAS_SD / np.sqrt(n_obs.clip(upper=900))))
    grid["mc_lower"] = np.where(nd_meas, lo_obs, np.nan)
    grid["mc_upper"] = np.where(nd_meas, c_up, np.nan)
    print(f"  central estimate CE: {int(nd_meas.sum())} partly detected or non-detect measured cells use the conditional expectation of the interval-censored regression (σ = {model.sigma:.2f})")

    out = grid[["continent", "subregion", "income", "iso3", "module", "item", "compound", "status", "LB_final",
                "MB_final", "UB_final", "CE_final", "MB_PI95_low", "MB_PI95_high", "n", "n_datasets", "shrink_weight_measured",
                "mc_type", "mc_mu", "mc_sd", "mc_lower", "mc_upper"]].rename(
        columns={"LB_final": "LB_ng_g", "MB_final": "MB_ng_g", "UB_final": "UB_ng_g", "CE_final": "CE_ng_g", "n": "n_samples"})
    out.to_csv(P / "FoodPFAS_global_concentration_long.csv", index=False, encoding="utf-8-sig")

    # 4.4 Intake by country from the completed dataset (same basis as step6: FBS 2020–2022, 65 kg)
    it = out.merge(fbs, on=["iso3", "item"], how="inner", suffixes=("", "_f"))
    for b in ["LB", "MB", "UB"]:
        it[f"intake_{b}"] = it[f"{b}_ng_g"] * it.g_day * 7 / s6.BW
    it["own"] = it.status.eq("Measured")
    ci = it.groupby("iso3").agg(intake_LB=("intake_LB", "sum"), intake_MB=("intake_MB", "sum"), intake_UB=("intake_UB", "sum"),
                                measured_share_pct=("intake_MB", lambda v: 0)).reset_index()
    share = it.assign(m=it.intake_MB * it.own).groupby("iso3").m.sum() / it.groupby("iso3").intake_MB.sum()
    ci["measured_share_pct"] = ci.iso3.map(100 * share)
    s6r = pd.read_csv(P / "FoodPFAS_intake_country.csv")[["iso3", "grade", "excluded_g_day_pct", "intake_LB_ng_kgbw_wk", "intake_UB_ng_kgbw_wk"]]
    for b in ["LB", "MB", "UB"]:
        ci[f"EDI_{b}_ng_kgbw_day"] = ci[f"intake_{b}"] / 7          # units of Qiu 2025
        ci[f"intake_{b}_ng_person_day"] = ci[f"intake_{b}"] * s6.BW / 7
    ci = ci.merge(s6r, on="iso3", how="left").join(att[["continent", "subregion", "income"]], on="iso3")
    ci = ci.rename(columns={"intake_LB_ng_kgbw_wk": "step6_LB", "intake_UB_ng_kgbw_wk": "step6_UB"}).sort_values("intake_LB", ascending=False)
    print(ci.groupby("grade")[["intake_LB", "step6_LB", "intake_MB", "intake_UB", "step6_UB", "measured_share_pct"]].median().round(2))

    # 4.5 Write Excel
    write_excel(out, val, cal, ci, best_s, pos)
    print(f"  global dataset: {out.iso3.nunique()} countries × {len(items)} food items × 4 compounds = {len(out)} cells; "
          + "，".join(f"{k} {v}" for k, v in out.status.value_counts().items()))


def write_excel(out, val, cal, ci, sc, pos):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    F = "Arial"
    H = PatternFill("solid", fgColor="1F4E78")
    wb = Workbook()
    ws = wb.active
    ws.title = "Methods"
    for i, t in enumerate(METHOD_TEXT.strip("\n").split("\n"), 1):
        c = ws.cell(i, 1, t)
        c.font = Font(name=F, size=10, bold=t.startswith("§"))
        c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 150

    def table(name, df, fmt=None):
        w = wb.create_sheet(name)
        for j, h in enumerate(df.columns, 1):
            c = w.cell(1, j, h)
            c.font = Font(name=F, bold=True, color="FFFFFF", size=9)
            c.fill = H
            c.alignment = Alignment(horizontal="center", wrap_text=True)
        for i, row in enumerate(df.itertuples(index=False), 2):
            for j, v in enumerate(row, 1):
                if isinstance(v, float) and np.isnan(v):
                    v = None
                elif isinstance(v, (np.floating,)):
                    v = float(v)
                elif isinstance(v, (np.integer,)):
                    v = int(v)
                c = w.cell(i, j, v)
                c.font = Font(name=F, size=9)
                if fmt and isinstance(v, float):
                    c.number_format = fmt
        for j, h in enumerate(df.columns, 1):
            w.column_dimensions[get_column_letter(j)].width = max(9, min(26, len(str(h)) * 1.7))
        w.freeze_panes = "A2"
        w.auto_filter.ref = f"A1:{get_column_letter(len(df.columns))}{len(df) + 1}"
        return w

    table("Global dataset", out, "0.0000")
    wide = out.pivot_table(index=["continent", "subregion", "iso3"], columns=["module", "item"], values="MB_ng_g",
                           aggfunc="sum").reset_index()
    wide.columns = [" | ".join([str(x) for x in c if x]) for c in wide.columns]
    table("Wide_EFSA4_sum_MB", wide, "0.000")
    table("Cross-validation", val, "0.000")
    table("Prediction intervals", cal, "0.000")
    table("Intake by country", ci, "0.00")
    pd_s = pd.DataFrame([{"Group": k, "Scale": v} for k, v in sc.items()])
    table("Model parameters", pd_s)
    if GRID_LOG:
        table("Grid search", pd.DataFrame(GRID_LOG).round(4))
    wb.save(P / "FoodPFAS_global_concentration_dataset.xlsx")


METHOD_TEXT = """
Global EFSA-4 food concentration dataset: methods (step7_global_concentration.py)

§1 What the dataset is
Concentrations (ng/g wet weight; LB, MB and UB) for every country (all 187 countries/areas in the FAOSTAT food balance sheets, 2010–2022 release) × 24 FBS food items × 4 PFAS (PFOS, PFOA, PFNA, PFHxS).
The "status" column gives the source of each value: Measured / Modeled (same food group measured in country) / Modeled (only other foods measured in country) / Modeled (no data in country). All estimates have calibrated 95% prediction intervals (MB_PI95_low, MB_PI95_high).

§2 Measured values
- Small-sample measurements are shrunk toward the model: measurements from very few samples (e.g. a single sample) are noisy and could let one unusual sample dominate a country (e.g. a single PFOA value of 4.1 ng/g in Portuguese demersal fish). Following empirical Bayes, (n × measured + 3 × modeled)/(n + 3) is taken on the log scale: one sample gives the measurement 25%, 3 samples 50%, 30 samples 91%. Applied only to measured cells with detections; cells with all non-detects keep the measurement; the shrink_weight_measured column gives the weight of the measurement.
As in step6, main-analysis data are cleaned following EFSA 2020 (removing samples before 2007, targeted sampling, whole fish, fish liver, game offal, dairy products other than liquid milk and duplicate values; records of a single PFAS > 10 ng/g are removed as suspected contamination, fish included, except livestock offal). Representativeness has three tiers (1 official monitoring and total diet studies, 2 retail markets and fishery landings, 3 local catch, farms and other), each country × food item uses only the highest tier available, and values are averaged weighted by sample number within and then across datasets. Offal and meat are separated.
Food items with too few measurements are excluded: if any EFSA-4 compound is measured in fewer than 3 countries, the whole item is removed (barley, rye, millet, sorghum, other cereals, nuts, other aquatic animals), without estimation, and its consumption is not counted. The removed consumption is a median of 1.1% of total consumption of the 9 food groups, higher in the Sahel (Chad 30%, Niger 30%, Burkina Faso 22%, Mali 19%), where intake is underestimated; the excluded_g_day_pct column of the "Intake by country" sheet gives the share.

§3 Why a new method
The "median substitution" of step6 (same subregion → same income group → global median, following Chen 2019, Chen 2025 and Zhang 2021) places only ~30% of predictions within a factor of 2 of the measurements in leave-one-country-out validation, and the hierarchy is no better than the global median. The main reason is that it ignores "the concentration level of other foods in the same country".

§4 Estimation: additive model on the log scale (partial pooling)
y = log10(MB) = global baseline of food item × compound + overall country level + country × compound + country × food group + subregion (× group) + income group (× group) + error.
- The "overall country level" is estimated only for countries with data on at least two food groups; for countries with data on one group only (e.g. Portugal, fish only), the data adjust only that group, and other foods follow the subregion, income group and global levels.
- Effects are shrunk by ridge regression: for data-rich countries the effects are determined mainly by their own measurements; for countries with few or no data they are pulled toward the subregion, income group and global levels. This is the "hierarchical partial pooling" recommended in the research plan and is comparable to the hierarchical substitution of Zhang 2021 and Chen 2025, but also uses information on other foods in the country.
- Shrinkage strength is selected on a grid in two steps over two alternating rounds (see the "Grid search" sheet): country and country × compound/group factors by "food left out" cross-validation, and region/income-group factors by "country left out" cross-validation (they act only when a whole country lacks data); errors are averaged within and then across countries so that data-poor and data-rich countries count equally. Weights are normalized to a mean of 1.
- Observations are weighted by sample number (√n, capped at 30), so data with few samples have less influence on country effects and one or two high samples cannot make a whole country appear high.
- When only some compounds are missing, the "food item × compound" and "country × compound" terms carry information from measured to unmeasured compounds (the idea of the MeHg/THg ratio used by Chen 2019).
- Non-detects: cells with all non-detects are not set to "half the limit of detection" but treated as censored observations (known only to be below the limit) and estimated by EM (the censored likelihood recommended in part 5, item 4 of the research plan). Otherwise countries with high limits of detection (e.g. Irish meat with a limit of 1 ng/g and all non-detects) would be misjudged as highly contaminated.
- LB and UB of estimates: converted from MB with the ΣLB/ΣMB and ΣUB/ΣMB ratios of the same food item × compound in the global measurements (ratios of sums rather than medians, because the many non-detects would make median ratios 0).
- Central estimate CE (main results, column CE_ng_g): every cell is treated as interval censored, with the true concentration in [LB, UB]. Nearly fully detected cells (UB ≤ 1.25 LB) use the measurement; partly detected and non-detect cells use the conditional expectation E[y | LB < y < UB] of the interval-censored regression (Tobit-type model, EM algorithm), which borrows detected data on the same food in other countries and other foods in the same country and always lies within [LB, UB]; cells without measurements in the country use the model prediction. "Half the limit of detection" (MB) is not used, because with many non-detects and high limits MB mainly reflects the limit rather than the true concentration (e.g. the MB intake of the UK is 35 times the LB). LB and UB are given in the supplement as a sensitivity analysis (as in EFSA 2020).
- Monte Carlo uncertainty (step9_montecarlo.py): the mc_type / mc_mu / mc_sd / mc_lower / mc_upper columns give the sampling distribution of each cell (log10 scale).

§5 Calibration
1. Two cross-validations (see the "Cross-validation" sheet, evaluated only on detected cells because non-detect cells have no exact true value): (a) food left out — all compounds of a country × food item are removed and re-estimated; (b) country left out — all data of a country are removed and re-estimated. Both are compared with the median substitution of step6.
2. Prediction intervals (see the "Prediction intervals" sheet): from detected cells, the 2.5th and 97.5th percentiles of the cross-validation residuals are taken separately for three scenarios (same food group measured in country / only other foods measured / no data) as the 95% interval of estimates in that scenario, so that the intervals cover 95% of the validation data (empirical calibration) without assuming normality.
3. These intervals are used as the concentration uncertainty distributions (log scale) in the Monte Carlo simulation, following Zhang 2021 and Chen 2025.

§6 Fish and seafood
- Current: fish enter the model by the 8 FBS fish items (freshwater, demersal, pelagic, other marine fish, crustaceans, cephalopods, other molluscs, other aquatic animals), a coarse version of the species groups of Chen 2025; country × fish-group effects reflect local water contamination.
- Once FishStat is available (Chen 2025 method): concentrations by "species group × FAO fishing area", filled when missing from ① same species group + same area → ② same species group + nearest sampled country → ③ same trophic group + same area → ④ same species group worldwide, then weighted by the origin of the fish each country consumes (domestic fishing areas, aquaculture, import origins) to give concentrations at the place of consumption.
- Trophic-level correction (optional): within a species group with different trophic levels, the trophic magnification factors (TMF) of Ricolfi 2025 are applied, C(TL) = C(TL0) × TMF^(TL − TL0).
- Qiu 2025 predicts fish concentrations from seawater concentrations with a food-web model, which requires global seawater PFAS data not yet available; listed as a future extension.

§7 Use
- Consumption: FAOSTAT release of July 2024 covering 2010–2022 (Zenodo 10.5281/zenodo.13941470), mean of 2020–2022. Body weight follows Qiu 2025 Science, 65 kg for adults; the "Intake by country" sheet gives EDI (ng/kg bw/day), ng/person/day and ng/kg bw/week (intake_LB/MB/UB, for comparison with the TWI of 4.4). The October 2025 release lacks Japan and 10 other countries under review, so the previous release is used for all countries.
- Main results rely on countries whose values are mainly "Measured" (grade A of step6); global totals report the measured share of each country (measured_share_pct in the "Intake by country" sheet).
- Values "Modeled (no data in country)" are used only for global and regional totals, not for ranking countries; their prediction intervals and cross-validation errors are reported in the paper.
"""

if __name__ == "__main__":
    main()
