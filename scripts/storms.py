"""Was it just stormier? A ninth attack on the claim that depleted stretches of coast have become slower to come back. The measure,
the check on the measure and what counts as a wound are in plans/storm_test.md, written before the wave data was downloaded.

A buoy's storm index for a winter (1 November to 31 March) is the 95th percentile of its daily maximum wave height, over its own
1985-2013 average. A region's index is the middle value of its buoys. The second run uses the roughest single day instead.

usage: storms.py CELLS.nc WAVES_DIR OUT.json
"""
import os, sys, json, glob, calendar, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from kelp_table import load, REGIONS
from low_state import table, at_risk, prep, logit, SETS, r3

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); NAMES = [r[0] for r in REGIONS]; COLS = sum(SETS["back"].values(), [])
LATE, LAND, SHARE, EARLY_MIN, LATE_MIN, GOOD, NEED = (2019, 2025), 2 / 3, .6, 12, 4, 1.2, 200
# buoy latitudes as listed by the archive
LAT = {"46087": 48.494, "46041": 47.353, "46029": 46.144, "46089": 45.908, "46050": 44.641, "46015": 42.747, "46027": 41.85, "46022": 40.763, "46014": 39.196, "46013": 38.242, "46026": 37.759,
       "46012": 37.363, "46042": 36.789, "46028": 35.741, "46011": 34.868, "46023": 34.714, "46054": 34.274, "46053": 34.248, "46025": 33.749, "46069": 33.67, "46086": 32.491, "46047": 32.433}
region_of = lambda lat: next(i for i, (_, a, b) in enumerate(REGIONS) if a <= lat < b)
days = lambda y: 151 + calendar.isleap(y)

# ---- the measure
W = {}
for f in sorted(glob.glob(sys.argv[2] + "/buoy_*_daily_max.csv")):
    s = os.path.basename(f).split("_")[1]; x = pd.read_csv(f, skiprows=[1], dtype={"station": str}); tm = pd.to_datetime(x.time, utc=True)
    x = x.assign(day=tm.dt.date, m=tm.dt.month, winter=np.where(tm.dt.month >= 11, tm.dt.year + 1, tm.dt.year))[lambda v: (v.m >= 11) | (v.m <= 3)].groupby(["winter", "day"]).WVHT.max().reset_index()
    w = x.groupby("winter").WVHT.agg(n="size", p95=lambda v: np.percentile(v, 95), top="max"); w = w[w.n >= SHARE * w.index.map(days)]; W[s] = w
buoys = [{"buoy": s, "lat": LAT[s], "region": NAMES[region_of(LAT[s])], "early": int(w.index.to_series().between(1985, 2013).sum()), "late": int(w.index.to_series().between(*LATE).sum())} for s, w in W.items()]
for b in buoys: b["used"] = bool(b["early"] >= EARLY_MIN and b["late"] >= LATE_MIN)
print("buoys (usable winters 1985-2013, 2019-25):"); [print("  ", b) for b in sorted(buoys, key=lambda b: -b["lat"])]
def index(col):
    """region by winter table of the storm index"""
    rows = []
    for b in buoys:
        if b["used"]: w = W[b["buoy"]]; rows.append(pd.DataFrame({"region": region_of(b["lat"]), "winter": w.index, "v": (w[col] / w[col][(w.index >= 1985) & (w.index <= 2013)].mean()).values}))
    return pd.concat(rows).groupby(["region", "winter"]).v.median().unstack("region")

t = load(sys.argv[1]); d = table(t)[0]
rate = lambda g, a, b: (float(g[g.year.between(a, b)].y.mean()), int(g.year.between(a, b).sum()))
def blocks_ci(g, f, n=1000):
    ix = {b: np.where(g.block.values == b)[0] for b in np.unique(g.block)}; ks = list(ix); v = [f(g.iloc[np.concatenate([ix[ks[i]] for i in rng.integers(len(ks), size=len(ks))])]) for _ in range(n)]; return [r3(u) for u in np.nanpercentile(v, [2.5, 97.5])]
def shortfall(learn, late, cols): p = logit(learn, cols).predict_proba(prep(late, cols, learn))[:, 1]; return {"ratio": r3(late.y.mean() / p.mean()), "seen": r3(late.y.mean()), "expected": r3(p.mean())}
def get(I, region, year): return np.array([I[r].get(y, np.nan) if r in I else np.nan for r, y in zip(region, year)], float)

def run(col, regions=range(5)):
    I = index(col); o = {}; keep = d.region.isin(list(regions)); x = d[keep].assign(storm=get(I, d.region[keep], d.year[keep]), storm_prior=get(I, d.region[keep], d.year[keep] - 1))
    back, fall = at_risk(x, "back"), at_risk(x, "low"); o["left_out"] = {"low stretch-years without an index": int(back.storm.isna().sum()), "of": len(back)}; back, fall = back[back.storm.notna()], fall[fall.storm.notna()]
    # is the measure any good: before 2014, do healthy stretches go low more often after the roughest third of region-winters than the calmest third
    pre = fall[fall.year < 2014]; rw = pre.drop_duplicates(["region", "year"]).storm; lo, hi = rw.quantile([1 / 3, 2 / 3]); f = lambda g: g[g.storm >= hi].y.mean() / g[g.storm <= lo].y.mean()
    o["measure"] = {"calm": r3(pre[pre.storm <= lo].y.mean()), "n_calm": int((pre.storm <= lo).sum()), "rough": r3(pre[pre.storm >= hi].y.mean()), "n_rough": int((pre.storm >= hi).sum()), "ratio": r3(f(pre)), "ci": blocks_ci(pre, f), "cuts": [r3(lo), r3(hi)]}
    o["measure"]["good"] = bool(o["measure"]["ratio"] >= GOOD and o["measure"]["ci"][0] > 1)
    # the same question for coming back, reported only
    pb = back[back.year < 2014]; fb = lambda g: g[g.storm >= hi].y.mean() / g[g.storm <= lo].y.mean(); o["back_after_rough"] = {"calm": r3(pb[pb.storm <= lo].y.mean()), "rough": r3(pb[pb.storm >= hi].y.mean()), "ratio": r3(fb(pb)), "ci": blocks_ci(pb, fb)}
    # 9a. usual or calmer winters only
    calm = back[back.storm <= 1]; e, l = rate(calm, 1985, 2013), rate(calm, *LATE); fa = lambda g: rate(g, *LATE)[0] / rate(g, 1985, 2013)[0]
    o["a"] = {"early": r3(e[0]), "n_early": e[1], "late": r3(l[0]), "n_late": l[1], "ratio": r3(l[0] / e[0]) if l[1] else None, "ci": blocks_ci(calm, fa) if l[1] else None, "enough": bool(l[1] >= NEED)}
    o["a"]["wounds"] = bool(o["a"]["enough"] and o["a"]["ratio"] > LAND); rough = back[back.storm > 1]; e2, l2 = rate(rough, 1985, 2013), rate(rough, *LATE); o["a_rough"] = {"early": r3(e2[0]), "n_early": e2[1], "late": r3(l2[0]), "n_late": l2[1]}
    # 9b. storms in the rule, on the same stretch-years
    both = back[back.storm_prior.notna()]; learn, late = both[both.year < 2014], both[both.year.between(*LATE)]; o["b"] = {"without": shortfall(learn, late, COLS), "with": shortfall(learn, late, COLS + ["storm", "storm_prior"]), "n_late": len(late)}
    m = logit(learn, COLS + ["storm", "storm_prior"]); o["b"]["coef"] = {"storm": r3(m.coef_[0][-2]), "storm_prior": r3(m.coef_[0][-1])}; o["b"]["wounds"] = bool(o["b"]["with"]["ratio"] > LAND)
    # reported
    o["eras"] = [{"region": NAMES[r], "early": r3(I[r][(I.index >= 1985) & (I.index <= 2013)].mean()), "late": r3(I[r][(I.index >= LATE[0]) & (I.index <= LATE[1])].mean()), "y2023": r3(I[r].get(2023, np.nan)), "roughest_late": int(I[r][(I.index >= LATE[0]) & (I.index <= LATE[1])].idxmax())} for r in regions if r in I]
    o["yearly"] = [{"year": int(y), **{NAMES[r]: r3(I[r].get(y, np.nan)) for r in regions if r in I}} for y in range(1985, 2027)]
    nb = back[back.year.between(*LATE)]; o["without_2023"] = {"all": r3(nb.y.mean()), "n": len(nb), "no_2023": r3(nb[nb.year != 2023].y.mean()), "n_no_2023": int((nb.year != 2023).sum())}
    o["verdict"] = "can't tell with this measure" if not o["measure"]["good"] else ("wounded" if o["a"]["wounds"] or o["b"]["wounds"] else ("can't tell" if not o["a"]["enough"] else "not wounded"))
    return o

out = {"limit": r3(LAND), "good_at": GOOD, "need": NEED, "buoys": sorted(buoys, key=lambda b: -b["lat"]), "runs": {}}
for nm, col, regs in (("95th percentile", "p95", range(5)), ("roughest day", "top", range(5)), ("95th percentile, without Baja California", "p95", range(1, 5)), ("roughest day, without Baja California", "top", range(1, 5))):
    o = out["runs"][nm] = run(col, regs); print(f"\n==== {nm}"); print("  left out:", o["left_out"]); print("  measure:", o["measure"]); print("  coming back after rough winters, before 2014:", o["back_after_rough"])
    print("  9a usual or calmer:", o["a"]); print("     rougher than usual:", o["a_rough"]); print("  9b:", o["b"]); print("  eras:"); [print("    ", e) for e in o["eras"]]; print("  2019-25 without 2023:", o["without_2023"]); print("  VERDICT:", o["verdict"])
v = [out["runs"][k]["verdict"] for k in ("95th percentile", "roughest day")]; out["verdict"] = v[0] if v[0] == v[1] else "depends on the measure"; print("\nOVERALL:", out["verdict"], v)
json.dump(out, open(sys.argv[3], "w"))
