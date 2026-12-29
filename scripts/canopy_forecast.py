"""A canopy forecast that is refitted every year, against the simple guesses. Plan and pass marks: plans/canopy_forecast.md.

A row is one stretch, one starting quarter t and one lead time h of 1 to 4 quarters. The thing to forecast is canopy at t + h.
Forecasts that start in year Y come from a fit on rows whose forecast quarter is in year Y - 1 or earlier, and every input of a
row uses only quarters up to t. `leak` checks both by replacing later values with random numbers.

usage: canopy_forecast.py leak CELLS.nc
       canopy_forecast.py select CELLS.nc SELECT.json           2014-18 only: scores the candidates and picks one
       canopy_forecast.py score CELLS.nc SELECT.json OUT.json   2019-25, the chosen candidate only
       canopy_forecast.py after CELLS.nc SELECT.json OUT.json   checks added after the result was seen; none is a pass mark
       canopy_forecast.py forward CELLS.nc SELECT.json OUT.csv  the four quarters after the record ends, from a fit on everything observed
"""
import os, sys, json, copy, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import roc_auc_score
from kelp_table import load, REGIONS, CAP

H, LOW, FIRST, NEED = (1, 2, 3, 4), 0.10, 7, 0.05
SELECT_YEARS, TEST_YEARS = (2014, 2018), (2019, 2025)
TREES = dict(loss="absolute_error", learning_rate=0.05, max_iter=300, max_leaf_nodes=15, min_samples_leaf=40, l2_regularization=1.0, early_stopping=False, random_state=0)
HIST = ["now"] + [f"l{i}" for i in range(1, 8)] + ["ly", "mean4", "max8", "nobs8", "low_run", "clim_now", "clim_t", "tq", "lat", "lon", "region"]
TEMP = ["a0", "a1", "a2", "a3", "mhw4", "mhwdd4", "cold4", "sst_now", "sstmax4"]
NEAR = ["nb_now", "nb_ly", "reg_now", "reg_ly", "reg_low"]
LINEAR = ["clim_t", "a0", "a1", "a2", "a3", "mhw4", "cold4", "clim_x_anom", "clim_x_mhw", "now", "ly"]
CANDS = {1: "Refitted straight-line model", 2: "Trees, canopy history", 3: "Trees, plus temperature", 4: "Trees, plus neighbours", 5: "Half and half",
         6: "Trees, recent years count more"}
COLS = {2: HIST, 3: HIST + TEMP, 4: HIST + TEMP + NEAR, 6: HIST + TEMP + NEAR}
GUESSES = {"Stays what it is now": "now", "Same quarter last year": "ly", "Usual for that quarter before 2014": "clim_t"}
CHANGING = ("z", "anom", "mhw", "mhw_dd", "cold", "sst", "sst_max")
INPUTS = sorted(set(HIST + TEMP + NEAR + LINEAR))
r4 = lambda x: round(float(x), 4)


def lag(x, i):
    out = np.full(x.shape, np.nan)
    out[:, i:] = x[:, :x.shape[1] - i]
    return out


def over(x, k, fn):
    """fn over the k quarters ending at each quarter."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return fn(np.stack([lag(x, i) for i in range(k)]), axis=0)


def near(t):
    """Which stretches sit within 25 km of each one, not counting itself."""
    la, lo = np.radians(t.lat), np.radians(t.lon)
    a = np.sin((la[:, None] - la[None]) / 2) ** 2 + np.cos(la[:, None]) * np.cos(la[None]) * np.sin((lo[:, None] - lo[None]) / 2) ** 2
    return ((2 * 6371 * np.arcsin(np.sqrt(a)) < 25) & ~np.eye(len(la), dtype=bool)).astype(float)


def frames(t):
    """One table for each lead time: every stretch and starting quarter, its inputs, and the canopy to forecast where observed."""
    z = np.asarray(t.z, float)
    C, T = z.shape
    fin = np.isfinite(z)
    zero = np.where(fin, z, 0)
    low = fin & (zero < LOW)
    clim = np.stack([np.nanmean(z[:, t.train_t & (t.quarter == q)], axis=1) for q in (1, 2, 3, 4)], axis=1)
    run, r = np.zeros((C, T)), np.zeros(C)                         # quarters in a row under LOW; an unobserved quarter changes nothing
    for j in range(T):
        r = np.where(fin[:, j], np.where(low[:, j], r + 1, 0), r)
        run[:, j] = r
    W = near(t)
    n = W @ fin.astype(float)
    nb = np.where(n > 0, (W @ zero) / np.maximum(n, 1), np.nan)
    reg, reg_low = np.full((C, T), np.nan), np.full((C, T), np.nan)
    for k in range(len(REGIONS)):
        m = t.region == k
        n = fin[m].sum(0)
        reg[m] = np.where(n > 0, zero[m].sum(0) / np.maximum(n, 1), np.nan)
        reg_low[m] = np.where(n > 0, low[m].sum(0) / np.maximum(n, 1), np.nan)
    base = {"now": z, **{f"l{i}": lag(z, i) for i in range(1, 8)}, "mean4": over(z, 4, np.nanmean), "max8": over(z, 8, np.nanmax),
            "nobs8": over(fin.astype(float), 8, np.nansum), "low_run": np.minimum(run, 40), "a0": t.anom, "a1": lag(t.anom, 1), "a2": lag(t.anom, 2),
            "a3": lag(t.anom, 3), "mhw4": over(t.mhw, 4, np.nanmean), "mhwdd4": over(t.mhw_dd, 4, np.nanmean), "cold4": over(t.cold, 4, np.nanmean),
            "sst_now": t.sst, "sstmax4": over(t.sst_max, 4, np.nanmax), "nb_now": nb, "reg_now": reg, "reg_low": reg_low}
    origins = np.arange(FIRST, T)
    grid = lambda v: np.broadcast_to(v, (C, len(origins))).ravel()
    out = {}
    for h in H:
        tt, qi = origins + h, t.quarter[origins] - 1 + h
        y = np.full((C, len(origins)), np.nan)
        y[:, tt < T] = z[:, tt[tt < T]]
        f = {k: v[:, origins] for k, v in base.items()}
        f["ly"], f["nb_ly"], f["reg_ly"] = (lag(v, 4 - h)[:, origins] for v in (z, nb, reg))      # a year before the forecast quarter
        f["ly2"], f["ly3"] = lag(z, 8 - h)[:, origins], lag(z, 12 - h)[:, origins]                    # two and three years before it; not model inputs
        f["clim_now"], f["clim_t"] = clim[:, t.quarter[origins] - 1], clim[:, qi % 4]
        d = pd.DataFrame({k: np.asarray(v, float).ravel() for k, v in f.items()})
        d["cell"], d["t"], d["oyear"], d["tyear"] = grid(np.arange(C)[:, None]), grid(origins), grid(t.year[origins]), grid(t.year[origins] + qi // 4)
        d["tq"], d["lat"], d["lon"], d["region"] = grid(qi % 4 + 1).astype(float), grid(t.lat[:, None]), grid(t.lon[:, None]), grid(t.region[:, None])
        d["block"], d["y"] = grid(np.floor(t.lat).astype(int)[:, None]), y.ravel()
        d["clim_x_anom"], d["clim_x_mhw"] = d.clim_t * (d.a0 + d.a1 + d.a2 + d.a3) / 4, d.clim_t * d.mhw4
        out[h] = d
    return out


def forecast(d, cand, Y, h):
    """Forecasts for the rows of d that start in year Y, from a fit on rows whose forecast quarter is in year Y - 1 or earlier."""
    tr = ((d.tyear <= Y - 1) & d.y.notna() & d.now.notna()).values
    pr = (d.oyear == Y).values
    assert (d.t.values[tr] + h).max() < d.t.values[pr].min(), "the fit would see the future"
    if cand == 5:
        return (forecast(d, 4, Y, h) + d.ly.values[pr]) / 2
    if cand == 1:
        p, full = np.full(pr.sum(), np.nan), d[LINEAR].notna().all(axis=1).values
        for k in range(len(REGIONS)):
            a, b = tr & full & (d.region.values == k), pr & full & (d.region.values == k)
            if a.sum() < 200 or not b.any():
                continue
            beta = np.linalg.lstsq(np.column_stack([np.ones(a.sum()), d.loc[a, LINEAR].values]), d.y.values[a], rcond=None)[0]
            p[b[pr]] = np.clip(np.column_stack([np.ones(b.sum()), d.loc[b, LINEAR].values]) @ beta, 0, CAP)
        return p
    w = 0.5 ** ((Y - 1 - d.tyear.values[tr]) / 5) if cand == 6 else None
    m = HistGradientBoostingRegressor(**TREES).fit(d.loc[tr, COLS[cand]].values, d.y.values[tr], sample_weight=w)
    return np.clip(m.predict(d.loc[pr, COLS[cand]].values), 0, CAP)


def run(F, cands, years):
    """Forecasts from each candidate asked for, for every row that starts in the given years. Rows that cannot be scored are dropped."""
    parts = []
    for h in H:
        d = F[h]
        for Y in years:
            g = d.loc[d.oyear == Y, ["cell", "t", "oyear", "tyear", "region", "block", "y", "now", "ly", "clim_t", "ly2", "ly3", "max8"]].copy()
            g["h"] = h
            for c in cands:
                g[f"m{c}"] = (g["m4"].values + g.ly.values) / 2 if c == 5 and "m4" in g else forecast(d, c, Y, h)
            parts.append(g)
    g = pd.concat(parts, ignore_index=True)
    g = g[g[["y", "now", "ly"]].notna().all(axis=1)]
    assert g[[f"m{c}" for c in cands]].notna().all().all(), "a scored row has no forecast"
    return g


mae = lambda g, col: float((g.y - g[col]).abs().mean())


def select(path, out):
    F = frames(load(path))
    g = run(F, list(CANDS), range(SELECT_YEARS[0], SELECT_YEARS[1] + 1))
    g = g[g.tyear <= SELECT_YEARS[1]]
    assert g.oyear.min() >= SELECT_YEARS[0] and g.tyear.max() <= SELECT_YEARS[1]
    o = {"years": list(SELECT_YEARS), "rows": len(g), "stretches": int(g.cell.nunique()),
         "candidates": [{"id": c, "name": name, "all": r4(mae(g, f"m{c}")), "by_lead": [r4(mae(g[g.h == h], f"m{c}")) for h in H]} for c, name in CANDS.items()],
         "guesses": [{"name": name, "all": r4(mae(g, col)), "by_lead": [r4(mae(g[g.h == h], col)) for h in H]} for name, col in GUESSES.items()]}
    best = min(c["all"] for c in o["candidates"])
    o["chosen"] = next(c["id"] for c in o["candidates"] if c["all"] <= best + 0.0005)
    with open(out, "w") as f:
        json.dump(o, f, indent=1)
    for c in o["candidates"] + o["guesses"]:
        print(f"{c['name']:36s} {c['all']:.4f}   by lead time {c['by_lead']}")
    print(f"chosen on {SELECT_YEARS[0]}-{SELECT_YEARS[1]}: candidate {o['chosen']}, {CANDS[o['chosen']]} ({len(g)} rows)")


def table(g):
    o = {"n": len(g), "model": r4(mae(g, "model")), "guesses": {k: r4(mae(g, c)) for k, c in GUESSES.items()}}
    o["best"] = min(o["guesses"], key=o["guesses"].get)
    o["bar"] = o["guesses"][o["best"]]
    o["gain"] = r4(1 - mae(g, "model") / mae(g, GUESSES[o["best"]]))
    return o


def interval(g, col, rng, n=2000):
    """95% interval of the model's gain over one guess, resampling 1-degree latitude blocks."""
    s = pd.DataFrame({"b": g.block.values, "m": (g.y - g.model).abs().values, "g": (g.y - g[col]).abs().values}).groupby("b").sum().values
    d = s[rng.integers(0, len(s), (n, len(s)))].sum(axis=1)
    return [r4(x) for x in np.percentile(1 - d[:, 0] / d[:, 1], [2.5, 97.5])]


def score(path, sel, out):
    with open(sel) as f:
        S = json.load(f)
    c, t = S["chosen"], load(path)
    g = run(frames(t), [c], range(TEST_YEARS[0] - 1, int(t.year.max()) + 1)).rename(columns={f"m{c}": "model"})
    test, fresh, rng = g[g.tyear.between(*TEST_YEARS)], g[g.tyear > TEST_YEARS[1]], np.random.default_rng(0)
    A = table(test)
    A["ci"] = interval(test, GUESSES[A["best"]], rng)
    leads = []
    for h in H:
        x = table(test[test.h == h])
        leads.append({"lead": h, **x, "ci": interval(test[test.h == h], GUESSES[x["best"]], rng)})
    regions = [{"region": REGIONS[k][0], **table(test[test.region == k])} for k in range(len(REGIONS))]
    won_r, won_l = sum(x["model"] < x["bar"] for x in regions), sum(x["model"] < x["bar"] for x in leads)
    one, two, three = bool(A["gain"] >= NEED and A["ci"][0] > 0), bool(won_r >= 4), bool(won_l == len(H))
    bar = GUESSES[A["best"]]
    g4 = test[test.h == 4]
    o = {"chosen": c, "name": CANDS[c], "need": NEED, "years": list(TEST_YEARS), "stretches": int(test.cell.nunique()), "blocks": int(test.block.nunique()),
         "selection": S, "all": A, "by_lead": leads, "by_region": regions,
         "marks": {"one": one, "two": two, "regions_won": int(won_r), "three": three, "leads_won": int(won_l)},
         "verdict": "passes" if one and two and three else "beats the bar on average only" if one else "fails",
         "rmse": {"model": r4(np.sqrt(((test.y - test.model) ** 2).mean())), "bar": r4(np.sqrt(((test.y - test[bar]) ** 2).mean()))},
         "bias": {"model": r4((test.model - test.y).mean()), "bar": r4((test[bar] - test.y).mean())},
         "low_call": {"n": len(g4), "share_low": r4((g4.y < LOW).mean()), "model": r4(((g4.model < LOW) == (g4.y < LOW)).mean()),
                      "same_as_now": r4(((g4.now < LOW) == (g4.y < LOW)).mean())},
         "fresh": {"years": [int(fresh.tyear.min()), int(fresh.tyear.max())], **table(fresh)} if len(fresh) else None,
         "yearly": [{"year": int(y), "n": len(x), "model": r4(mae(x, "model")), **{k: r4(mae(x, col)) for k, col in GUESSES.items()}} for y, x in g[g.tyear >= TEST_YEARS[0]].groupby("tyear")]}
    with open(out, "w") as f:
        json.dump(o, f, indent=1)
    print(f"candidate {c}, {CANDS[c]}; {A['n']} rows, {o['stretches']} stretches, {o['blocks']} blocks")
    print(f"all lead times: model {A['model']}, bar {A['bar']} ({A['best']}), gain {A['gain']:+.1%}, 95% interval {A['ci'][0]:+.1%} to {A['ci'][1]:+.1%}")
    for x in leads:
        print(f"  {x['lead']} ahead: model {x['model']}, bar {x['bar']} ({x['best']}), gain {x['gain']:+.1%}, {x['ci'][0]:+.1%} to {x['ci'][1]:+.1%}")
    for x in regions:
        print(f"  {x['region']:24s} model {x['model']}, bar {x['bar']} ({x['best']}), gain {x['gain']:+.1%}, n {x['n']}")
    print(f"marks: 1 {one}; 2 {two} ({won_r} of 5 regions); 3 {three} ({won_l} of 4 lead times). verdict: {o['verdict']}")
    print("rmse", o["rmse"], "bias", o["bias"], "low call", o["low_call"], "fresh", o["fresh"])


def spoil(t, after, rng):
    """A copy of the table with every canopy and temperature value after quarter number `after` replaced by random numbers."""
    s = copy.copy(t)
    for k in CHANGING:
        x = np.asarray(getattr(t, k), float).copy()
        x[:, after + 1:] = rng.normal(1, 5, x[:, after + 1:].shape)
        setattr(s, k, x)
    return s


def leak(path):
    t = load(path)
    F, rng = frames(t), np.random.default_rng(1)
    same = lambda a, b: np.array_equal(np.asarray(a, float), np.asarray(b, float), equal_nan=True)
    at = lambda y, q: int(np.where((t.year == y) & (t.quarter == q))[0][0])
    for y, q in ((2014, 1), (2016, 2), (2019, 4), (2023, 1), (2025, 4)):
        t0 = at(y, q)
        G = frames(spoil(t, t0, rng))
        for h in H:
            assert same(F[h].loc[F[h].t == t0, INPUTS], G[h].loc[G[h].t == t0, INPUTS]), f"inputs at {y} Q{q} changed with later data"
            assert not same(F[h].loc[F[h].t == t0 + 1, INPUTS], G[h].loc[G[h].t == t0 + 1, INPUTS]), "the check itself is broken"
    print("inputs: identical at 5 starting quarters x 4 lead times after later data was replaced with random numbers")
    for Y in (2019, 2024):
        G = frames(spoil(t, at(Y - 1, 4), rng))
        for h in H:
            a, b = F[h], G[h]
            assert same(a.loc[a.tyear <= Y - 1, INPUTS + ["y"]], b.loc[b.tyear <= Y - 1, INPUTS + ["y"]]), "the fitting rows changed with later data"
            mix = pd.concat([b[b.tyear <= Y - 1], a[a.oyear == Y]], ignore_index=True)        # fitted on the spoiled table, asked about the true year
            for c in (1, 4, 6):
                assert same(forecast(a, c, Y, h), forecast(mix, c, Y, h)), f"candidate {c} forecasts for {Y} changed with later data"
    print("fits: forecasts for 2019 and 2024 identical after everything from the forecast year on was replaced with random numbers")


def after(path, sel, out):
    """Checks added after the test result was seen. None of them is a pass mark."""
    with open(sel) as f:
        c = json.load(f)["chosen"]
    g = run(frames(load(path)), [c], range(TEST_YEARS[0] - 1, TEST_YEARS[1] + 1)).rename(columns={f"m{c}": "model"})
    g, rng = g[g.tyear.between(*TEST_YEARS)].copy(), np.random.default_rng(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        g["s2"], g["s3"] = np.nanmean(g[["ly", "ly2"]].values, axis=1), np.nanmean(g[["ly", "ly2", "ly3"]].values, axis=1)
        g["med3"] = np.nanmedian(g[["ly", "ly2", "ly3"]].values, axis=1)
    smooth = {"Mean of the same quarter, last two years": "s2", "Mean of the same quarter, last three years": "s3", "Middle value of the same quarter, last three years": "med3"}
    o = {"n": len(g), "smooth": [{"name": k, "error": r4(mae(g, col)), "model": r4(mae(g, "model")), "gain": r4(1 - mae(g, "model") / mae(g, col)), "ci": interval(g, col, rng)}
                                 for k, col in smooth.items()]}
    saved = ((g.y - g.ly).abs() - (g.y - g.model).abs())
    o["by_start"] = [{"name": name, "n": int(m.sum()), "share_of_rows": r4(m.mean()), "model": r4(mae(g[m], "model")), "last_year": r4(mae(g[m], "ly")),
                      "gain": r4(1 - mae(g[m], "model") / mae(g[m], "ly")), "share_of_gain": r4(saved[m].sum() / saved.sum())}
                     for name, m in (("Under 10% of a good year at the start", g.now < LOW), ("At or above 10% at the start", g.now >= LOW))]
    g4 = g[g.h == 4]
    lo, hi = g4[g4.now < LOW], g4[g4.now >= 0.25]
    o["changes"] = {"rises": {"n": len(lo), "rose": int((lo.y >= 0.25).sum()), "model": r4(roc_auc_score(lo.y >= 0.25, lo.model)),
                              "best_of_last_two_years": r4(roc_auc_score(lo.y >= 0.25, lo.max8.fillna(0))), "canopy_now": r4(roc_auc_score(lo.y >= 0.25, lo.now))},
                    "falls": {"n": len(hi), "fell": int((hi.y < LOW).sum()), "model": r4(roc_auc_score(hi.y < LOW, -hi.model)), "canopy_now": r4(roc_auc_score(hi.y < LOW, -hi.now))}}
    with open(out, "w") as f:
        json.dump(o, f, indent=1)
    print(json.dumps(o, indent=1))


def forward(path, sel, out):
    with open(sel) as f:
        c = json.load(f)["chosen"]
    t = load(path)
    F, last, parts = frames(t), t.z.shape[1] - 1, []
    for h in H:
        d = F[h]
        tr, pr = (d.y.notna() & d.now.notna()).values, ((d.t == last) & d.now.notna() & d.ly.notna()).values
        assert d.y[pr].isna().all() and (d.t.values[tr] + h).max() <= last
        w = 0.5 ** ((d.tyear.values[tr].max() - d.tyear.values[tr]) / 5) if c == 6 else None
        m = HistGradientBoostingRegressor(**TREES).fit(d.loc[tr, COLS[4 if c == 5 else c]].values, d.y.values[tr], sample_weight=w)
        p = np.clip(m.predict(d.loc[pr, COLS[4 if c == 5 else c]].values), 0, CAP)
        g = d.loc[pr, ["cell", "lat", "lon", "region", "tyear", "tq", "now", "ly"]].copy()
        g["forecast"] = (p + g.ly.values) / 2 if c == 5 else p
        g["lead"] = h
        parts.append(g)
    g = pd.concat(parts, ignore_index=True)
    cell = g.cell.astype(int).values
    o = pd.DataFrame({"lat": g.lat.round(4), "lon": g.lon.round(4), "region": [REGIONS[int(k)][0] for k in g.region], "quarter": [f"{int(y)}Q{int(q)}" for y, q in zip(g.tyear, g.tq)],
                      "quarters_ahead": g.lead, "forecast": g.forecast.round(4), "guess_same_quarter_last_year": g.ly.round(4), "guess_stays_as_now": g.now.round(4),
                      "good_year_m2": np.round(t.scale[cell]).astype(int), "forecast_hectares": (g.forecast.values * t.scale[cell] / 1e4).round(2)})
    o = o.sort_values(["lat", "lon", "quarters_ahead"]).reset_index(drop=True)
    o.to_csv(out, index=False)
    print(f"wrote {out}: {len(o)} forecasts for {o[['lat', 'lon']].drop_duplicates().shape[0]} stretches, quarters {sorted(o.quarter.unique())}, from the record's last quarter {int(t.year[last])}Q{int(t.quarter[last])}")
    print(f"mean forecast {o.forecast.mean():.3f}, mean same quarter last year {o.guess_same_quarter_last_year.mean():.3f}; forecast under 10% of a good year: {(o.forecast < LOW).mean():.1%}")


if __name__ == "__main__":
    {"leak": leak, "select": select, "score": score, "after": after, "forward": forward}[sys.argv[1]](*sys.argv[2:])
