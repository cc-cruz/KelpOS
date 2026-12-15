"""Resilience analysis: which stretches of coast lost canopy in a heat event, which held, and what explains it.

A stretch's response to an event is log((yearly peak canopy in the event years + EPS) / (the same in the years before
+ EPS)): 0 is no change, -0.69 is half, below about -2 is close to total loss. The script asks:

  1. Which measure of heat tracks the response: heat relative to the place and season, or absolute temperature?
  2. How well do heat, place and history predict it on coast the model has not seen? One-degree latitude blocks are
     held out in turn, so a model cannot score by copying a stretch's neighbours.
  3. Do the same associations appear in quiet years, when there was no event (placebo)? If they do, they are
     regression to the mean or a standing difference between places, not a response to the event.
  4. Did the same stretches hold in both the 1997-98 El Nino and the 2014-16 heatwave?

usage: resilience.py CELLS.nc OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import rankdata
from sklearn.ensemble import RandomForestRegressor
from kelp_table import load, window, REGIONS

EPS, MIN_BASE, BLOCK, BOOT = 0.05, 0.1, 1.0, 1000
ISLANDS = {"Northern Channel Islands": (33.85, 34.15, -120.50, -119.33), "Santa Barbara Island": (33.42, 33.52, -119.10, -118.98),
           "San Nicolas": (33.18, 33.32, -119.62, -119.38), "Santa Catalina": (33.27, 33.52, -118.65, -118.28),
           "San Clemente": (32.77, 33.07, -118.65, -118.32), "Cedros and San Benito": (28.0, 28.42, -115.65, -115.12),
           "Natividad": (27.83, 27.92, -115.25, -115.13), "Guadalupe": (28.8, 29.25, -118.45, -118.15)}
HEAT = {"mhw_days": "Heatwave days", "mhw_dd": "Heatwave degree-days", "anom": "Mean temperature vs normal",
        "anom_summer": "Summer temperature vs normal", "warm_q": "Warmest quarter, absolute", "hot_day": "Hottest day, absolute"}
REL, ABS = ["mhw_days", "mhw_dd", "anom", "anom_summer"], ["warm_q", "hot_day"]
PLACE, HIST = ["lat", "summer", "cool", "log_ha", "near", "island"], ["base", "cv"]

warnings.simplefilter("ignore", RuntimeWarning)      # all-missing rows give NaN, which is what we want
rng = np.random.default_rng(0)
t = load(sys.argv[1])
C = len(t.lat)
block = np.floor(t.lat / BLOCK).astype(int)
members = [np.where(block == b)[0] for b in np.unique(block)]

# ---- traits of the place, none of which use canopy
island = np.zeros(C, bool)
for name, (a, b, c, d) in ISLANDS.items():
    m = (t.lat >= a) & (t.lat <= b) & (t.lon >= c) & (t.lon <= d)
    island |= m
    print(f"island box {name}: {m.sum()} cells")
east = np.array([t.lon[np.abs(t.lat - la) <= 0.2].max() for la in t.lat])
stray = (~island) & (t.lon < east - 0.3)
print(f"islands: {island.sum()} cells flagged; {stray.sum()} unflagged cells sit over 0.3 degrees west of their neighbours:",
      [(round(float(a), 2), round(float(b), 2)) for a, b in zip(t.lat[stray], t.lon[stray])][:12])
summer = t.sst[:, t.train_t & (t.quarter == 3)].mean(1)
cool = summer - np.polyval(np.polyfit(t.lat, summer, 3), t.lat)          # warmer (+) or cooler (-) than usual for the latitude
ha = t.npx * 0.09
km = np.hypot((t.lon[:, None] - t.lon[None, :]) * np.cos(np.radians(t.lat))[:, None], t.lat[:, None] - t.lat[None, :]) * 111.2
near = np.log1p(((km < 25) & (km > 0)) @ ha)                             # kelp habitat within 25 km, other cells only
place = {"lat": t.lat, "summer": summer, "cool": cool, "log_ha": np.log(ha), "near": near, "island": island.astype(float)}


def event(base, heat, during, after=None, recent=None):
    b = window(t, *base)
    ok = b >= MIN_BASE
    resp = lambda w: np.where(ok, np.log((window(t, *w) + EPS) / (np.where(ok, b, 1) + EPS)), np.nan)
    years = (t.years >= base[0]) & (t.years <= base[1])
    q = (t.year >= heat[0]) & (t.year <= heat[1])
    e = {"resist": resp(during), "base": np.where(ok, b, np.nan), "lvl_base": np.where(ok, b, np.nan), "lvl_during": np.where(ok, window(t, *during), np.nan),
         "cv": np.where(ok, np.nanstd(t.peak[:, years], axis=1) / np.where(ok, b, 1), np.nan),
         "mhw_days": t.mhw[:, q].sum(1), "mhw_dd": t.mhw_dd[:, q].sum(1), "anom": t.anom[:, q].mean(1),
         "anom_summer": t.anom[:, q & (t.quarter == 3)].mean(1), "warm_q": t.sst[:, q].max(1), "hot_day": t.sst_max[:, q].max(1), **place}
    if after: e["recover"] = resp(after)
    if recent: e["recent"] = resp(recent)
    return e


def spearman(x, y, g=None):
    m = np.isfinite(x) & np.isfinite(y)
    return float(np.corrcoef(rankdata(x[m]), rankdata(y[m]))[0, 1]) if m.sum() >= 12 else np.nan


def within(x, y, g):
    """Rank correlation after removing the differences between regions: ranks are taken inside each region."""
    m = np.isfinite(x) & np.isfinite(y)
    a, b = [], []
    for k in np.unique(g[m]):
        i = m & (g == k)
        if i.sum() >= 8:
            a.append(rankdata(x[i]) / i.sum() - 0.5); b.append(rankdata(y[i]) / i.sum() - 0.5)
    return float(np.corrcoef(np.concatenate(a), np.concatenate(b))[0, 1]) if a else np.nan


def interval(stat, *arrays):
    """95% interval from resampling whole one-degree blocks of coast, since neighbouring stretches are not independent."""
    out = []
    for _ in range(BOOT):
        idx = np.concatenate([members[i] for i in rng.integers(0, len(members), len(members))])
        out.append(stat(*(a[idx] for a in arrays)))
    lo, hi = np.nanpercentile(out, [2.5, 97.5])
    return round(float(lo), 2), round(float(hi), 2)


def held_out(e, names, target, trees=300):
    """Predict each one-degree block from a forest fitted on all the others. Returns predictions and two reference
    predictions made the same way: the mean of the other blocks, and the mean of the other blocks in the same region."""
    y = e[target]
    X = np.column_stack([e[n] for n in names]) if names else np.zeros((C, 0))
    ok = np.isfinite(y) & np.isfinite(X).all(1)
    pred, flat, regional = (np.full(C, np.nan) for _ in range(3))
    for b in np.unique(block[ok]):
        te, tr = ok & (block == b), ok & (block != b)
        flat[te] = y[tr].mean()
        for r in np.unique(t.region[te]):
            same = tr & (t.region == r)
            regional[te & (t.region == r)] = y[same].mean() if same.sum() >= 5 else y[tr].mean()
        if names:
            pred[te] = RandomForestRegressor(trees, min_samples_leaf=5, max_features=0.5, random_state=0, n_jobs=-1).fit(X[tr], y[tr]).predict(X[te])
    return pred, flat, regional


def skill(y, pred, ref):
    m = np.isfinite(pred) & np.isfinite(ref) & np.isfinite(y)
    return float(1 - ((y[m] - pred[m]) ** 2).sum() / ((y[m] - ref[m]) ** 2).sum()) if m.sum() >= 12 else np.nan


def score(e, names, target, label, trees=300):
    pred, flat, regional = held_out(e, names, target, trees)
    y = e[target]
    row = {"set": label, "n": int(np.isfinite(pred).sum()), "r2": round(skill(y, pred, flat), 2), "r2_ci": interval(skill, y, pred, flat),
           "r2_region": round(skill(y, pred, regional), 2), "r2_region_ci": interval(skill, y, pred, regional),
           "rho_within": round(within(pred, y, t.region), 2)}
    return row, pred


def r2(v):
    return None if v is None or not np.isfinite(v) else round(float(v), 2)


out = {"heat_names": HEAT}
E14 = event(base=(2004, 2013, 6), heat=(2014, 2016), during=(2014, 2016, 2), after=(2017, 2022, 4), recent=(2023, 2026, 2))
E98 = event(base=(1988, 1996, 5), heat=(1997, 1998), during=(1998, 1998, 1), after=(1999, 2003, 3))
events = {"2014-16": E14, "1997-98": E98}

print("\nyearly peak by region around 1997-98 (mean over stretches):")
for i, (name, _, _) in enumerate(REGIONS):
    print(f"  {name:24s}", " ".join(f"{y}:{np.nanmean(t.peak[t.region == i][:, t.years == y]):.2f}" for y in range(1995, 2002)))

# ---- 1. which measure of heat tracks the response
print("\n1. rank correlation of each heat measure with the response (all stretches | within regions), 95% block intervals")
out["heat"] = []
for ev, e in events.items():
    for target in ("resist", "recover"):
        n = int(np.isfinite(e[target]).sum())
        print(f"\n  {ev} {target}: n={n}, median ratio {np.exp(np.nanmedian(e[target])):.2f}")
        for k, label in HEAT.items():
            row = {"event": ev, "response": target, "measure": k, "n": n,
                   "r": r2(spearman(e[k], e[target])), "ci": interval(spearman, e[k], e[target]),
                   "r_within": r2(within(e[k], e[target], t.region)), "ci_within": interval(within, e[k], e[target], t.region)}
            out["heat"].append(row)
            print(f"    {label:30s} {row['r']:+.2f} {row['ci']}   | {row['r_within']:+.2f} {row['ci_within']}")

# ---- at what scale does the response vary
print("\nwhere the variation in the 2014-16 response sits")
y = E14["resist"]; ok = np.isfinite(y)
total = ((y[ok] - y[ok].mean()) ** 2).sum()
share = lambda g: sum(((y[ok & (g == k)] - y[ok & (g == k)].mean()) ** 2).sum() for k in np.unique(g[ok])) / total
between_region, between_block = 1 - share(t.region), 1 - share(block)
resid = np.where(ok, y - np.array([y[ok & (t.region == r)].mean() for r in t.region]), np.nan)
pairs = np.triu(np.ones((C, C), bool), 1) & ok[:, None] & ok[None, :]
out["scale"] = {"between_regions": r2(between_region), "between_blocks": r2(between_block - between_region), "within_blocks": r2(1 - between_block), "correlogram": []}
print(f"  between the 5 regions {between_region:.0%}; between one-degree blocks inside a region {between_block - between_region:.0%}; inside a block {1 - between_block:.0%}")
for a, b in [(0, 8), (8, 15), (15, 30), (30, 60), (60, 120), (120, 250)]:
    m = pairs & (km >= a) & (km < b)
    i, j = np.where(m)
    c = float(np.corrcoef(resid[i], resid[j])[0, 1])
    out["scale"]["correlogram"].append({"km": [a, b], "pairs": int(m.sum()), "r": round(c, 2)})
    print(f"  stretches {a}-{b} km apart: correlation of response {c:+.2f} ({m.sum()} pairs)")

# ---- 2. prediction on coast the model has not seen
SETS = [("Heat relative to normal", REL), ("Absolute temperature", ABS), ("All heat measures", REL + ABS), ("Place", PLACE),
        ("History before the event", HIST), ("Place + history", PLACE + HIST), ("Everything", REL + ABS + PLACE + HIST)]
out["cv"] = []
preds = {}
for ev, e in events.items():
    for target in ("resist", "recover"):
        print(f"\n2. {ev} {target}: skill on held-out one-degree blocks (1 = perfect, 0 = no better than the reference)")
        print(f"    {'':28s} vs coast mean           vs region mean          rank corr within regions")
        for label, names in SETS:
            row, pred = score(e, names, target, label)
            row.update(event=ev, response=target)
            out["cv"].append(row); preds[ev, target, label] = pred
            print(f"    {label:28s} {row['r2']:+.2f} {str(row['r2_ci']):16s} {row['r2_region']:+.2f} {str(row['r2_region_ci']):16s} {row['rho_within']:+.2f}")

# ---- 3. placebo: the same analysis in windows where nothing happened
print("\n3. placebo windows: 10 years before, 3 'event' years, as for 2014-16")
out["placebo"] = []
print(f"    {'window':10s} {'median':>7s} {'spread':>7s} | rank corr within regions with: base level, variability, summer temp, heat of 2014-16 | held-out skill vs region mean: history, place")
close = np.triu(np.ones((C, C), bool), 1) & (km < 8)
for y0 in list(range(1999, 2012)) + [2014]:
    follows = y0 + 8 <= 2013 or y0 == 2014
    e = event(base=(y0 - 10, y0 - 1, 6), heat=(y0, y0 + 2), during=(y0, y0 + 2, 2), after=(y0 + 3, y0 + 8, 4) if follows else None)
    yv = e["resist"]
    dev = yv - np.array([np.nanmean(yv[t.region == r]) for r in t.region])
    i, j = np.where(close & np.isfinite(dev)[:, None] & np.isfinite(dev)[None, :])
    row = {"start": y0, "real": y0 == 2014, "n": int(np.isfinite(yv).sum()), "median_ratio": r2(np.exp(np.nanmedian(yv))), "sd": r2(np.nanstd(yv)),
           "sd_within": r2(np.nanstd(yv - np.array([np.nanmean(yv[t.region == r]) for r in t.region]))),
           "r_base": r2(within(e["base"], yv, t.region)), "r_cv": r2(within(e["cv"], yv, t.region)),
           "r_summer": r2(within(summer, yv, t.region)), "r_heat14": r2(within(E14["warm_q"], yv, t.region)),
           "r_own_days": r2(within(e["mhw_days"], yv, t.region)), "r_own_warm": r2(within(e["warm_q"], yv, t.region)),
           "r_neighbour": r2(np.corrcoef(dev[i], dev[j])[0, 1]), "r_follow": r2(within(yv, e["recover"], t.region)) if follows else None,
           "r_prev": r2(within(E98["resist"], yv, t.region)) if y0 >= 2001 else None}
    for label, names in (("hist", HIST), ("place", PLACE)):
        pred, flat, regional = held_out(e, names, "resist", trees=150)
        row["r2_" + label] = r2(skill(yv, pred, regional))
    out["placebo"].append(row)
    print(f"    {y0}-{y0 + 2:<5d} {row['median_ratio']:7.2f} {row['sd_within']:7.2f} | {row['r_base']:+.2f} {row['r_cv']:+.2f} {row['r_summer']:+.2f} {row['r_heat14']:+.2f} | {row['r2_hist']:+.2f} {row['r2_place']:+.2f}"
          f"   own heat: days {row['r_own_days']:+.2f}, warm q {row['r_own_warm']:+.2f} | neighbours <8 km {row['r_neighbour']:+.2f} | next 6 yrs {row['r_follow'] if row['r_follow'] is not None else '   -'}"
          f" | 1998 response {row['r_prev'] if row['r_prev'] is not None else '   -'}" + ("   <- the real event" if y0 == 2014 else ""))

# ---- 4. the same stretches in two events
print("\n4. do the same stretches hold in both events?")
out["cross"] = []
for label, a, b in [("1998 response vs 2014-16 response", E98["resist"], E14["resist"]),
                    ("2014-16 response vs recovery by 2017-22", E14["resist"], E14["recover"]),
                    ("2017-22 level vs 2023-26 level", E14["recover"], E14["recent"]),
                    ("recovery after 1998 vs recovery after 2014-16", E98["recover"], E14["recover"])]:
    row = {"pair": label, "n": int((np.isfinite(a) & np.isfinite(b)).sum()), "r": r2(spearman(a, b)), "ci": interval(spearman, a, b),
           "r_within": r2(within(a, b, t.region)), "ci_within": interval(within, a, b, t.region)}
    out["cross"].append(row)
    print(f"    {label:48s} n={row['n']}: {row['r']:+.2f} {row['ci']} | within regions {row['r_within']:+.2f} {row['ci_within']}")

out["transfer"] = []
for names, what in ((REL + ABS + PLACE + HIST, "everything"), (REL + ABS + PLACE, "heat + place, no history")):
  for src, dst in (("1997-98", "2014-16"), ("2014-16", "1997-98")):
      a, b = events[src], events[dst]
      Xa, Xb = np.column_stack([a[n] for n in names]), np.column_stack([b[n] for n in names])
      oka, okb = np.isfinite(a["resist"]) & np.isfinite(Xa).all(1), np.isfinite(b["resist"]) & np.isfinite(Xb).all(1)
      pred = np.full(C, np.nan)
      pred[okb] = RandomForestRegressor(500, min_samples_leaf=5, max_features=0.5, random_state=0, n_jobs=-1).fit(Xa[oka], a["resist"][oka]).predict(Xb[okb])
      row = {"features": what, "fit": src, "test": dst, "n": int(okb.sum()), "r": r2(spearman(pred, b["resist"])), "ci": interval(spearman, pred, b["resist"]),
             "r_within": r2(within(pred, b["resist"], t.region)), "ci_within": interval(within, pred, b["resist"], t.region)}
      out["transfer"].append(row)
      print(f"    forest ({what}) fitted on {src}, asked to rank {dst}: {row['r']:+.2f} {row['ci']} | within regions {row['r_within']:+.2f} {row['ci_within']} (n={row['n']})")


# ---- 5. checks on the choices behind the null result
print("\n5a. by region: rank correlation of heat with the response (n)")
out["by_region"] = []
for ev, e in events.items():
    for i, (name, _, _) in enumerate(REGIONS):
        m = t.region == i
        row = {"event": ev, "region": name, "n": int(np.isfinite(e["resist"][m]).sum()), "median_ratio": r2(np.exp(np.nanmedian(e["resist"][m]))),
               **{k: r2(spearman(e[k][m], e["resist"][m])) for k in ("mhw_days", "anom", "warm_q", "hot_day")}}
        out["by_region"].append(row)
        print(f"    {ev} {name:24s} n={row['n']:3d} median ratio {row['median_ratio'] if row['median_ratio'] is not None else float('nan'):.2f} | heatwave days {row['mhw_days']}, vs normal {row['anom']}, warmest quarter {row['warm_q']}, hottest day {row['hot_day']}")

print("\n5b. other ways to define the 2014-16 response: rank corr within regions with heatwave days | warmest quarter | the main definition")
base = E14["lvl_base"]
yrs = (t.years >= 2014) & (t.years <= 2016)
low = np.where(np.isfinite(t.peak[:, yrs]).sum(1) >= 2, np.nanmin(np.where(np.isfinite(t.peak[:, yrs]), t.peak[:, yrs], 9), axis=1), np.nan)
pre, ev_q = (t.year >= 2004) & (t.year <= 2013), (t.year >= 2014) & (t.year <= 2016)
usual = np.stack([np.nanmean(t.z[:, pre & (t.quarter == q)], axis=1) for q in (1, 2, 3, 4)], axis=1)[:, t.quarter[ev_q] - 1]
seen = np.isfinite(t.z[:, ev_q]) & np.isfinite(usual)
got, exp = np.where(seen, t.z[:, ev_q], 0).sum(1), np.where(seen, usual, 0).sum(1)
alts = {"mean of yearly peaks 2014-16 (main)": E14["resist"],
        "yearly peaks 2015-16 only": np.log((window(t, 2015, 2016, 2) + EPS) / (base + EPS)),
        "lowest yearly peak in 2014-16": np.log((low + EPS) / (base + EPS)),
        "every observed quarter, against the usual for the season": np.where((seen.sum(1) >= 6) & (exp / np.maximum(seen.sum(1), 1) >= 0.03), np.log((got + EPS * seen.sum(1)) / (exp + EPS * seen.sum(1))), np.nan)}
out["definitions"] = []
for label, yv in alts.items():
    row = {"definition": label, "n": int(np.isfinite(yv).sum()), "days": r2(within(E14["mhw_days"], yv, t.region)), "days_ci": interval(within, E14["mhw_days"], yv, t.region),
           "warm": r2(within(E14["warm_q"], yv, t.region)), "warm_ci": interval(within, E14["warm_q"], yv, t.region), "main": r2(within(E14["resist"], yv, t.region)),
           "r98": r2(within(E98["resist"], yv, t.region)), "r98_ci": interval(within, E98["resist"], yv, t.region)}
    out["definitions"].append(row)
    print(f"    {label:58s} n={row['n']}: {row['days']:+.2f} {row['days_ci']} | {row['warm']:+.2f} {row['warm_ci']} | {row['main']:+.2f} | with 1998 response {row['r98']:+.2f} {row['r98_ci']}")

print("\n5c. at the scale of the temperature data: stretches sharing a 25 km temperature cell are pooled, weighted by bed size")
_, gid = np.unique(np.round(t.sst, 3), axis=0, return_inverse=True)
gid = gid.ravel()
out["pooled"] = []
for ev, e in events.items():
    okc = np.isfinite(e["lvl_base"]) & np.isfinite(e["lvl_during"])
    G = gid.max() + 1
    w = np.bincount(gid[okc], weights=t.scale[okc], minlength=G)
    b = np.bincount(gid[okc], weights=(t.scale * e["lvl_base"])[okc], minlength=G)
    d = np.bincount(gid[okc], weights=(t.scale * e["lvl_during"])[okc], minlength=G)
    cnt = np.bincount(gid[okc], minlength=G)
    keep = cnt >= 2
    resp = np.where(keep, np.log((d + EPS * w) / np.maximum(b + EPS * w, 1e-9)), np.nan)
    first = np.array([np.where(gid == g)[0][0] for g in range(G)])
    glat, greg = np.array([t.lat[gid == g].mean() for g in range(G)]), t.region[first]
    gmem = [np.where(np.floor(glat / BLOCK) == k)[0] for k in np.unique(np.floor(glat / BLOCK))]
    def ci(stat, *arrays):
        vals = []
        for _ in range(BOOT):
            idx = np.concatenate([gmem[i] for i in rng.integers(0, len(gmem), len(gmem))])
            vals.append(stat(*(a[idx] for a in arrays)))
        return tuple(round(float(v), 2) for v in np.nanpercentile(vals, [2.5, 97.5]))
    print(f"    {ev}: {int(keep.sum())} temperature cells with 2 or more stretches")
    for k in ("mhw_days", "anom", "warm_q", "hot_day"):
        x = e[k][first]
        row = {"event": ev, "measure": k, "n": int(np.isfinite(resp).sum()), "r": r2(spearman(x, resp)), "ci": ci(spearman, x, resp),
               "r_within": r2(within(x, resp, greg)), "ci_within": ci(within, x, resp, greg)}
        out["pooled"].append(row)
        print(f"      {HEAT[k]:30s} {row['r']:+.2f} {row['ci']} | within regions {row['r_within']:+.2f} {row['ci_within']}")

print("\n5d. share of stretches in a prolonged low state: yearly peak under 10% of a good year for 3 years running")
lowrun = np.zeros_like(t.peak, bool)
for j in range(2, len(t.years)):
    lowrun[:, j] = (t.peak[:, j - 2:j + 1] < 0.1).all(1)
known = np.zeros_like(lowrun)
for j in range(2, len(t.years)):
    known[:, j] = np.isfinite(t.peak[:, j - 2:j + 1]).all(1)
out["low_state"] = {"years": t.years.tolist(), "regions": {}}
for i, (name, _, _) in enumerate(REGIONS + [("All regions", 0, 0)]):
    m = np.ones(C, bool) if name == "All regions" else t.region == i
    share = np.where(known[m].sum(0) >= 10, lowrun[m].sum(0) / np.maximum(known[m].sum(0), 1), np.nan)
    out["low_state"]["regions"][name] = [None if not np.isfinite(v) else round(float(v), 3) for v in share]
    print(f"    {name:24s}", " ".join(f"{y}:{v:.0%}" for y, v in zip(t.years, share) if y in (1990, 1995, 1998, 2000, 2005, 2010, 2013, 2015, 2016, 2018, 2020, 2022, 2024, 2026) and np.isfinite(v)))

num = lambda a, nd=2: [None if not np.isfinite(v) else round(float(v), nd) for v in a]
out["cells"] = {"island": island.astype(int).tolist(), "warm_q": num(E14["warm_q"], 1), "hot_day": num(E14["hot_day"], 1), "anom": num(E14["anom"]),
                "resist": num(E14["resist"]), "recover": num(E14["recover"]), "resist98": num(E98["resist"]), "warm_q98": num(E98["warm_q"], 1),
                "pred": num(preds["2014-16", "resist", "Everything"])}
with open(sys.argv[2], "w") as f:
    json.dump(out, f, separators=(",", ":"))
print(f"\nwrote {sys.argv[2]}")
