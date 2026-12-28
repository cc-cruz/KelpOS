"""Try to kill the claim that depleted stretches of coast have become slower to come back. The attacks, and what counts as a kill,
are in plans/break_it_test.md, written before any of them was run.

usage: break_it.py CELLS.nc KELP.nc DIVERS.csv OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, xarray as xr, netCDF4 as nc
from scipy.optimize import minimize
from scipy.special import betaln, expit, logit as lg
from kelp_table import load, REGIONS, CAP
from low_state import states, table, at_risk, prep, logit, SETS, LOW, UP, r3

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); NAMES = [r[0] for r in REGIONS]; COLS = sum(SETS["back"].values(), []); LATE = (2019, 2025); LAND = 2 / 3
t = load(sys.argv[1]); Y = t.years; out = {"limit": r3(LAND)}
def yardstick(a, b, least):
    """the same table with the good year set from years a to b, for stretches with enough quarters and a real bed in them"""
    q = load(sys.argv[1]); raw = t.z * 1.0; m = (t.year >= a) & (t.year <= b); s = np.nanpercentile(np.where(np.isfinite(raw[:, m]).sum(1, keepdims=True) >= least, raw[:, m], np.nan), 95, 1); keep = np.isfinite(s) & (s * t.scale >= .02 * t.npx * 900)
    for k in ("lat", "lon", "npx", "region", "sst_km"): setattr(q, k, getattr(t, k)[keep])
    for k in ("anom", "mhw", "mhw_dd", "sst", "sst_max"): setattr(q, k, getattr(t, k)[keep])
    q.scale = (s * t.scale)[keep]; q.z = raw[keep] / s[keep][:, None]; q.peak = t.peak[keep] / s[keep][:, None]; return q
def risk(q): d = table(q)[0]; return d, at_risk(d, "back")
def rate(g, a, b): x = g[g.year.between(a, b)]; return float(x.y.mean()), len(x)
def blocks_ci(g, f, n=1000):
    ix = {b: np.where(g.block.values == b)[0] for b in np.unique(g.block)}; ks = list(ix); v = [f(g.iloc[np.concatenate([ix[ks[i]] for i in rng.integers(len(ks), size=len(ks))])]) for _ in range(n)]; return [r3(u) for u in np.nanpercentile(v, [2.5, 97.5])]
def shortfall(g, learn, late, cols=COLS): p = logit(learn, cols).predict_proba(prep(late, cols, learn))[:, 1]; return float(late.y.mean() / p.mean()), float(late.y.mean()), float(p.mean())
d, g = risk(t); pre, late = g[g.year < 2014], g[g.year.between(*LATE)]; main = shortfall(g, pre, late); out["main"] = {"before": r3(pre.y.mean()), "seen": r3(main[1]), "expected": r3(main[2]), "ratio": r3(main[0]), "n": len(late)}; print("the claim:", out["main"])

# ---- 1. the yardstick
out["yardstick"] = []; print("\n1. YARDSTICK (the 1984-98 row decides)")
for nm, a, b, least in (("Good year from 1984-98", 1984, 1998, 20), ("Good year from all years", 1984, 2025, 40), ("Good year from 1999-2013", 1999, 2013, 20), ("As published here, 1984-2013", 1984, 2013, 40)):
    q = yardstick(a, b, least); _, h = risk(q); f = lambda x: rate(x, *LATE)[0] / rate(x, 1999, 2013)[0]; e, l = rate(h, 1999, 2013), rate(h, *LATE); r = {"name": nm, "stretches": len(q.npx), "early": r3(e[0]), "n_early": e[1], "late": r3(l[0]), "n_late": l[1], "ratio": r3(f(h)), "ci": blocks_ci(h, f)}; out["yardstick"].append(r); print("  ", r)
y1 = out["yardstick"][0]; out["kill1"] = bool(y1["ratio"] > LAND or y1["ci"][1] >= 1)

# ---- 2 and 5. stubborn reefs
def stubborn(q, a, b, runs=2000):
    """each stretch keeps one chance of coming back for ever; learn the spread on years a to b, then play 2014-25 forward"""
    dd, h = risk(q); e = h[h.year.between(a, b)]; C = len(q.npx); n = np.bincount(e.cell, minlength=C); k = np.bincount(e.cell, weights=e.y, minlength=C)
    nll = lambda v: -(betaln(np.exp(v[0]) + k, np.exp(v[1]) + n - k) - betaln(np.exp(v[0]), np.exp(v[1])))[n > 0].sum(); al, be = np.exp(minimize(nll, [0, .5], method="Nelder-Mead").x)
    yr = e.groupby("year").y.agg(["sum", "size"]); shock = lg((yr["sum"] + .5) / (yr["size"] + 1)); shock = (shock - lg(e.y.mean())).values
    st = states(q.peak)[0]; j0 = int(np.where(q.years == 2014)[0][0]); s0 = st[:, j0 - 1].copy(); miss = s0 < 0
    for c in np.where(miss)[0]: w = st[c, :j0][st[c, :j0] >= 0]; s0[c] = w[-1] if len(w) else 0
    fall = dd[dd.before == 0].assign(f=lambda x: x.after).groupby(["region", "year"]).f.mean(); over = dd[dd.before == 0].groupby("year").after.mean(); P = rng.beta(al + k, be + n - k, size=(runs, C)); s = np.repeat(s0[None], runs, 0); seen_n = seen_k = 0; allow = {}
    for i, y in enumerate(range(2014, 2026)):
        z = rng.choice(shock, runs)[:, None]; u = rng.random((runs, C)); up = np.array([fall.get((r, y), over[y]) for r in q.region]); up = np.where(np.isfinite(up), up, over[y]); back = u < expit(lg(np.clip(P, 1e-4, 1 - 1e-4)) + z); low = s == 1
        if y >= LATE[0]: seen_n = seen_n + low.sum(1); seen_k = seen_k + (low & back).sum(1)
        s = np.where(low, ~back, u < up).astype(int)
    sim = seen_k / np.maximum(seen_n, 1); seen = rate(h, *LATE)[0]; share = float((table_low := (states(q.peak)[0][:, np.where(q.years == 2025)[0][0]] == 1)).mean()); rg = np.percentile(sim, [2.5, 50, 97.5]); return {"learned": [int(a), int(b)], "spread": [r3(float(v)) for v in np.percentile(rng.beta(al, be, 20000), [10, 50, 90])], "seen": r3(seen), "middle": r3(float(rg[1])), "range": [r3(float(rg[0])), r3(float(rg[2]))], "below": r3(float((sim <= seen).mean())), "low_2025": r3(share), "low_2025_sim": [r3(float(v)) for v in np.percentile(s.mean(1), [2.5, 50, 97.5])]}
out["stubborn"] = stubborn(t, 1985, 2013); print("\n2. STUBBORN REEFS", out["stubborn"]); out["kill2"] = bool(out["stubborn"]["range"][0] <= out["stubborn"]["seen"] <= out["stubborn"]["range"][1])
out["all_at_once"] = stubborn(yardstick(1984, 1998, 20), 1999, 2013); print("5. ALL AT ONCE", out["all_at_once"]); out["kill5"] = bool(out["all_at_once"]["range"][0] <= out["all_at_once"]["seen"] <= out["all_at_once"]["range"][1])

# ---- 3. the picked window
out["windows"] = []; print("\n3. EVERY EARLIER 7-YEAR WINDOW")
for a in range(1987, 2008): w = pre[pre.year.between(a, a + 6)]; r = shortfall(g, pre[~pre.year.between(a, a + 6)], w); out["windows"].append({"from": a, "ratio": r3(r[0]), "seen": r3(r[1]), "expected": r3(r[2]), "n": len(w)})
print("  ", " ".join(f"{w['from']}:{w['ratio']:.2f}" for w in out["windows"]), "| now", out["main"]["ratio"]); later = [{"from": a, "ratio": r3(shortfall(g, pre, g[g.year.between(a, a + 6)])[0])} for a in range(2014, 2020)]; out["later_windows"] = later; print("   since 2014:", later); out["kill3"] = bool(min(w["ratio"] for w in out["windows"]) <= out["main"]["ratio"])

# ---- 4. one region
out["leave_out"] = []; print("\n4. LEAVING OUT EACH REGION")
for i, n in enumerate(NAMES): r = shortfall(g, pre[pre.region != i], late[late.region != i]); o = shortfall(g, pre, late[late.region == i]); out["leave_out"].append({"region": n, "without": r3(r[0]), "alone": r3(o[0]), "seen": r3(o[1]), "expected": r3(o[2]), "n": int((late.region == i).sum())}); print("  ", out["leave_out"][-1])
out["kill4"] = bool(max(r["without"] for r in out["leave_out"]) > LAND)

# ---- 6. satellites
src = nc.Dataset(sys.argv[2]); src.set_auto_maskandscale(False); la, lo = src["latitude"][:], src["longitude"][:]; ok = np.isfinite(la) & np.isfinite(lo); key = lambda a, b: np.floor(a / .05).astype(np.int64) * 100000 + np.floor(b / .05).astype(np.int64) + 50000
pix = key(la[ok], lo[ok]); mine = key(t.lat, t.lon); order = np.argsort(mine); pos = np.clip(np.searchsorted(mine[order], pix), 0, len(mine) - 1); hit = mine[order][pos] == pix; cell = order[pos]; cnt = np.bincount(cell[hit], minlength=len(mine)); looks = np.full((len(mine), len(t.year)), np.nan)
for k in range(len(t.year)): v = src["passes"][k][ok][hit].astype(float); looks[:, k] = np.bincount(cell[hit], weights=np.maximum(v, 0), minlength=len(mine)) / np.maximum(cnt, 1)
yl = np.array([looks[:, t.year == y].sum(1) for y in Y]).T; print("\n6. SATELLITES; stretches matched", int((cnt > 0).sum()), "of", len(mine), "| looks a year:", {f"{a}-{b}": r3(float(yl[:, (Y >= a) & (Y <= b)].mean())) for a, b in ((1985, 1998), (1999, 2011), (2012, 2012), (2013, 2018), (2019, 2025))})
h = g.assign(looks=np.log(yl[g.cell.values, g.year.values - Y[0]] + 1)); hp, hl = h[h.year < 2014], h[h.year.between(*LATE)]; big = np.median(t.npx); few = hp.looks.quantile(.9)
out["satellite"] = [{"name": nm, "ratio": r3(r[0]), "seen": r3(r[1]), "expected": r3(r[2])} for nm, r in (("Number of looks added to the rule", shortfall(h, hp, hl, COLS + ["looks"])), ("Big beds only", shortfall(h, hp[t.npx[hp.cell] > big], hl[t.npx[hl.cell] > big])), ("Learned on 1999-2013 only, two satellites", shortfall(h, hp[hp.year >= 1999], hl)))]; [print("  ", r) for r in out["satellite"]]
out["looks"] = {"coef": r3(float(logit(hp, COLS + ["looks"]).coef_[0][-1])), "early": r3(float(yl[:, (Y >= 1985) & (Y <= 2013)].mean())), "late": r3(float(yl[:, (Y >= 2019) & (Y <= 2025)].mean()))}; print("   looks", out["looks"]); out["wound6"] = bool(max(r["ratio"] for r in out["satellite"][:2]) > LAND)

# ---- 7. divers
v = pd.read_csv(sys.argv[3], low_memory=False); print("\n7. DIVERS; sources", v.source.unique()); v = v[v.source != "reef_check"].assign(giant_kelp=lambda x: x.giant_kelp * 100); w = v.pivot_table(index="site", columns="year", values="giant_kelp").reindex(columns=range(1999, 2026)); w = w[(w.notna().sum(1) >= 8) & (w.loc[:, :2013].notna().sum(1) >= 3) & (w.loc[:, 2019:].notna().sum(1) >= 3)]; good = np.nanpercentile(w.values, 95, 1); w, good = w[good >= 2], good[good >= 2]; st = states(w.values / good[:, None])[0]; lat = v.groupby("site").lat.mean().reindex(w.index).values; R = []
for c in range(len(w)):
    for j in range(1, st.shape[1]):
        if st[c, j] >= 0 and st[c, j - 1] == 1: R.append((c, 1999 + j, int(st[c, j] == 0), lat[c]))
R = pd.DataFrame(R, columns=["site", "year", "y", "lat"]); R["block"] = np.floor(R.lat * 2); out["divers"] = []
for nm, m in (("All sites", R.lat > 0), ("South of Point Conception", R.lat < 34.45), ("North of it", R.lat >= 34.45)):
    x = R[m]; e, l = rate(x, 1999, 2013), rate(x, *LATE); f = lambda q: rate(q, *LATE)[0] / rate(q, 1999, 2013)[0]; out["divers"].append({"name": nm, "sites": int(x.site.nunique()), "early": r3(e[0]), "n_early": e[1], "mid": r3(rate(x, 2014, 2018)[0]), "late": r3(l[0]), "n_late": l[1], "ratio": r3(f(x)), "ci": blocks_ci(x, f)}); print("  ", out["divers"][-1])
out["wound7"] = bool(out["divers"][0]["ratio"] > LAND)

# ---- 8. heat
out["heat"] = []; print("\n8. SAME TEMPERATURE")
for nm, a, b in (("Cooler than normal", -9, 0), ("Within half a degree of normal", -.5, .5), ("Half to one degree warm", .5, 1), ("More than one degree warm", 1, 9)): x = g[g.temp_vs_normal.between(a, b)]; e, l = rate(x, 1985, 2013), rate(x, *LATE); out["heat"].append({"name": nm, "early": r3(e[0]), "n_early": e[1], "late": r3(l[0]), "n_late": l[1], "ratio": r3(l[0] / e[0]) if l[1] else None}); print("  ", out["heat"][-1])
cool = g[g.temp_vs_normal <= .5]; out["cool_ratio"] = r3(rate(cool, *LATE)[0] / rate(cool, 1985, 2013)[0]); print("   half a degree warm or cooler:", rate(cool, 1985, 2013), rate(cool, *LATE), out["cool_ratio"]); out["wound8"] = bool(out["cool_ratio"] > LAND)

# ---- fresh data
st = states(t.peak)[0]; q3 = np.full(t.peak.shape, np.nan)
for j, y in enumerate(Y): m = (t.year == y) & (t.quarter <= 3); q3[:, j] = np.where(np.isfinite(t.z[:, m]).sum(1) >= 2, np.nanmax(np.where(np.isfinite(t.z[:, m]), t.z[:, m], -1), 1), np.nan)
F = []
for j in range(1, len(Y)): w = (st[:, j - 1] == 1) & np.isfinite(q3[:, j]); F.append({"year": int(Y[j]), "n": int(w.sum()), "back": r3(float((q3[w, j] >= UP).mean())) if w.any() else None})
out["fresh"] = F; f = lambda a, b: r3(float(np.average([x["back"] for x in F if a <= x["year"] <= b], weights=[x["n"] for x in F if a <= x["year"] <= b]))); out["fresh_before"] = f(1985, 2013); print("\nFRESH DATA, back by September:", {"1985-2013": f(1985, 2013), "2014-18": f(2014, 2018), "2019-25": f(2019, 2025), "2026": F[-1]})
print("\nVERDICT", {k: out[k] for k in ("kill1", "kill2", "kill3", "kill4", "kill5", "wound6", "wound7", "wound8")})
with open(sys.argv[4], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())

# ---- added after seeing the results above
print("\nADDED AFTERWARDS"); st, dur, seen0 = states(t.peak); fell = np.where(dur > 0, Y[None] - dur + 1, 0); g["fell"] = fell[g.cell.values, g.year.values - Y[0] - 1]; g["k"] = dur[g.cell.values, g.year.values - Y[0] - 1]; g["seen0"] = seen0[g.cell.values, g.year.values - Y[0] - 1]
out["fresh_falls"] = []; w = g[g.seen0 & (g.k <= 3)]
for nm, a, b in (("1985-2013", 1985, 2013), ("2014-16", 2014, 2016), ("2017-18", 2017, 2018), ("2019-24", 2019, 2024)):
    x = w[w.fell.between(a, b)]; by = x.groupby("k").y.agg(["mean", "size"]); left = 1 - np.prod(1 - by["mean"].reindex([1, 2, 3]).fillna(0)); out["fresh_falls"].append({"fell": nm, "falls": int((x.k == 1).sum()), "rate": r3(float(x.y.mean())), "by_year": [r3(float(v)) for v in by["mean"]], "back_in_3": r3(float(left))}); print("   fell in", out["fresh_falls"][-1])
x = g[g.year.between(*LATE)]; out["who"] = {nm: {"n": int(len(q)), "rate": r3(float(q.y.mean()))} for nm, q in (("Fell before 2014", x[x.fell < 2014]), ("Fell in 2014-16", x[x.fell.between(2014, 2016)]), ("Fell in 2017-18", x[x.fell.between(2017, 2018)]), ("Fell since 2019", x[x.fell >= 2019]))}; print("   low in 2019-25, by when they fell:", out["who"])
out["fresh_falls_region"] = []
for i, n in enumerate(NAMES): a, b = w[(w.region == i) & w.fell.between(1985, 2013)], w[(w.region == i) & (w.fell >= 2019)]; out["fresh_falls_region"].append({"region": n, "early": r3(float(a.y.mean())), "late": r3(float(b.y.mean())) if len(b) else None, "n": len(b)}); print("  ", out["fresh_falls_region"][-1])
f = lambda q: q[q.fell >= 2019].y.mean() / q[q.fell <= 2013].y.mean(); out["fresh_ratio"] = {"ratio": r3(float(f(w))), "ci": blocks_ci(w, f)}; print("   fresh falls, later over earlier:", out["fresh_ratio"])
fw = [(a, r3(float(w[w.fell.between(a, a + 5)].y.mean()))) for a in range(1986, 2009)]; out["fresh_windows"] = fw; print("   every earlier 6-year window of falls:", fw)
# what if the satellite has read low since 2019? raise its canopy and ask again
out["drift"] = []; print("\n   if the satellite has read low since 2019, canopy raised by:")
for lift in (1, 1.4, 1.7, 2, 3, 4, 5):
    q = load(sys.argv[1]); late_t, late_y = t.year >= LATE[0], Y >= LATE[0]; q.z = np.where(late_t, np.minimum(t.z * lift, CAP), t.z); q.peak = np.where(late_y, np.minimum(t.peak * lift, CAP), t.peak); _, h = risk(q); hl = h[h.year.between(*LATE)]; r = shortfall(h, h[h.year < 2014], hl)
    s_, u_, n_ = states(q.peak); i = h.cell.values, h.year.values - Y[0] - 1; h["fell"], h["k"], h["seen0"] = (Y[None] - u_ + 1)[i], u_[i], n_[i]; z = h[h.seen0 & (h.k <= 3)]; a_, b_ = z[z.fell <= 2013].y.mean(), z[z.fell >= 2019].y.mean()
    out["drift"].append({"lift": lift, "ratio": r3(r[0]), "seen": r3(r[1]), "expected": r3(r[2]), "n": len(hl), "fresh": r3(float(b_ / a_)), "low_2025": r3(float((s_[:, Y == 2025] == 1).mean()))}); print("     ", out["drift"][-1])
with open(sys.argv[4], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
