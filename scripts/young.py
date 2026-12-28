"""Where does the life of a kelp plant break down on reefs that stay low: at the start, growing up, or staying alive?

Divers count the stipes on every plant over 1 m, and stipes stand in for age: young (1 to 4), growing (5 to 9), full (10
or more). The surveys do not follow single plants, so everything here is about densities at a site.

1. The ladder. At sites surveyed in 2004-2013 and again later, how did each size class change?
2. The start. On low stretches since 2014, how often do divers find any young plant, with and without dense urchins?
3. Carrying over. Full plants next summer = keep x full plants now + grow x smaller plants now. Counts are noisy, which
   alone drags "keep" down, so odd and even strips are used to correct each other (split-sample instruments).
4. A signal. Do young plants found on a low stretch go with the canopy coming back the next year?
5. Depth. The same comparison in the shallows (under 8 m), at 8 to 14 m and deeper than 14 m, with checks by area, team,
   date and bottom type, and what covers the reef.

Intervals resample whole sites (or stretches, in 4). Sites within 4 km of a stretch; urchin-dense is 5 or more per m2.

usage: young.py CELLS.nc RESILIENCE.json PLANTS.csv PLANTS_DEPTH.csv DIVERS.csv REEF.csv REEF_DEPTH.csv OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from kelp_table import load, SPLIT
from low_state import table, r3

warnings.simplefilter("ignore")
LATE, BOOT = 2019, 400
rng = np.random.default_rng(0)
t = load(sys.argv[1]); _, state, dur, _, last = table(t); last = int(last); col = {y: k for k, y in enumerate(t.years)}
with open(sys.argv[2]) as f:
    island = np.array(json.load(f)["cells"]["island"]).astype(bool)
reg = t.region
zone = np.select([reg == 3, reg == 2, (reg == 1) & island, reg == 1, reg == 0], ["Northern California", "Central California", "Southern California islands", "Southern California mainland", "Baja California"], "Oregon and Washington")
MAIN, ISL, CEN = "Southern California mainland", "Southern California islands", "Central California"
KEY = ["campus", "site"]
ci = lambda v: [r3(x) for x in np.nanpercentile(v, [2.5, 97.5])]
def boot(parts, f, n=BOOT): return [f(pd.concat([parts[i] for i in rng.integers(0, len(parts), len(parts))])) for _ in range(n)]

p = pd.read_csv(sys.argv[3])
s = p.groupby("site")[["lat", "lon"]].mean()
km = np.hypot((s.lon.values[:, None] - t.lon) * np.cos(np.radians(s.lat.values))[:, None], s.lat.values[:, None] - t.lat) * 111.2
s["cell"] = km.argmin(1); s = s[km.min(1) <= 4]
p = p.join(s[["cell"]], on="site", how="inner"); p["zone"] = zone[p.cell]
p["state"] = [state[a, col[y]] for a, y in zip(p.cell, p.year)]; p["long"] = [dur[a, col[y]] >= 4 for a, y in zip(p.cell, p.year)]
p["next"] = [state[a, col[y + 1]] if y < last else -1 for a, y in zip(p.cell, p.year)]
out = {"last": last, "late": f"{LATE}–{last % 100}", "sites": {z: int(p[p.zone == z].site.nunique()) for z in (MAIN, ISL, CEN)}}

# ---- 1. the ladder
BANDS = {"n1_2": "1 to 2", "n3_4": "3 to 4", "n5_9": "5 to 9", "n10_19": "10 to 19", "n20": "20 or more"}
V = list(BANDS) + ["young", "growing", "full", "stipes"]
def ladder(x, years, name, zn):
    a, b = (x[x.year.between(*w)].groupby(KEY)[V].mean() for w in ((2004, SPLIT - 1), years)); k = a.index.intersection(b.index); a, b = a.loc[k], b.loc[k]
    idx = rng.integers(0, len(k), (BOOT, len(k))); row = {"zone": zn, "what": name, "sites": len(k)}
    for v in V: row[v] = {"before": r3(a[v].mean()), "after": r3(b[v].mean()), "x": r3(b[v].sum() / a[v].sum()), "ci": ci(b[v].values[idx].sum(1) / a[v].values[idx].sum(1)), "down": r3((b[v] < a[v]).mean())}
    print(f"  {zn[-8:]:9s}{name:40s}{len(k):3d} sites  " + "  ".join(f"{BANDS.get(v, v)} x{row[v]['x']:.2f} {row[v]['ci']}" for v in V)); return row
print("1. change in plants per 100 m2 at the same sites, against 2004-2013")
out["bands"], out["ladder"], out["ladder_checks"] = list(BANDS.values()), [], []
for zn in (MAIN, ISL, CEN):
    x = p[p.zone == zn]
    out["ladder"] += [ladder(x, (SPLIT, LATE - 1), "2014–18", zn), ladder(x, (LATE, last), out["late"], zn)]
x = p[p.zone == MAIN].join(p[p.year < SPLIT].groupby(KEY).doy.median().rename("d0"), on=KEY)
for nm, y in (("Surveys within 3 weeks of the old date", x[(x.doy - x.d0).abs() <= 21]), ("Leaving out long-low stretch-years", x[~x.long]), ("Leaving out 2019, 2021 and 2023", x[~x.year.isin([2019, 2021, 2023])]), ("San Diego County", x[x.lat < 33.2]),
              ("Team VRG", x[x.campus == "VRG"]), ("Team UCSB", x[x.campus == "UCSB"])):
    out["ladder_checks"].append(ladder(y, (LATE, last), nm, MAIN))
out["yearly"] = [{"zone": zn, "rows": [{"year": int(y), "n": int(len(v)), **{c: r3(v[c].mean()) for c in ("young", "growing", "full")}} for y, v in p[(p.zone == zn) & (p.year >= 2004)].groupby("year") if len(v) >= 8]} for zn in (MAIN, ISL, CEN)]

# ---- 2. the start
dv = pd.read_csv(sys.argv[5]); dv = dv[dv.source == "statewide"].groupby(["site", "year"]).urchins.mean().reset_index()
u = p.merge(dv, on=["site", "year"]); u = u[u.year >= SPLIT]; u["dense"] = u.urchins >= 5
print("\n2. low stretches since 2014: share of surveys finding a young plant, a full plant")
out["start"] = []
for zn, dense in ((CEN, True), (ISL, True), (ISL, False), (MAIN, False)):
    y = u[(u.zone == zn) & (u.state == 1) & (u.dense == dense)]; parts = [v for _, v in y.groupby("site")]
    row = {"zone": zn, "dense": dense, "n": int(len(y)), "sites": len(parts), "young": r3((y.young > 0).mean()), "young_ci": ci(boot(parts, lambda v: (v.young > 0).mean())), "full": r3((y.full > 0).mean()), "full_ci": ci(boot(parts, lambda v: (v.full > 0).mean())), "young_d": r3(y.young.mean()), "full_d": r3(y.full.mean())}
    out["start"].append(row); print("  ", row)
m = p[(p.zone == MAIN) & (p.year >= LATE)]
out["long_low"] = {k: {"n": int(len(v)), "any_young": r3((v.young > 0).mean()), **{c: r3(v[c].mean()) for c in ("young", "growing", "full")}} for k, v in (("long", m[m.long]), ("up", m[m.state == 0]))}; print("   mainland since 2019", out["long_low"])

# ---- 3. carrying over
n = p[KEY + ["year", "young", "growing", "full", "doy"]].copy(); n["year"] -= 1
q = p.merge(n, on=KEY + ["year"], suffixes=("", "_n")); q["small"] = q.young + q.growing
def plain(x): return np.linalg.lstsq(x[["full", "small"]].values, x.full_n.values, rcond=None)[0]
def split(x):
    x = x.dropna(subset=["full0", "full1"]); a, b = x[["full0", "small0"]].values, x[["full1", "small1"]].values
    return np.linalg.solve(a.T @ b + b.T @ a, (a + b).T @ x.full_n.values)
def floor(x):
    return np.linalg.lstsq(np.c_[x[["full", "small"]].values, np.ones(len(x))], x.full_n.values, rcond=None)[0][:2]
def rates(x, fn, nm, zn):
    r = {"zone": zn, "what": nm}; b = {}
    for e, y in (("before", x[x.year < SPLIT]), ("after", x[x.year >= SPLIT])):
        est, b[e] = fn(y), np.array(boot([v for _, v in y.groupby("site")], fn)); r[e] = {"keep": r3(est[0]), "keep_ci": ci(b[e][:, 0]), "grow": r3(est[1]), "grow_ci": ci(b[e][:, 1]), "n": int(len(y)), "sites": int(y.site.nunique())}
    r["keep_change"], r["grow_change"] = ci(b["after"][:, 0] - b["before"][:, 0]), ci(b["after"][:, 1] - b["before"][:, 1])
    print(f"  {zn[-8:]:9s}{nm:38s} keep {r['before']['keep']:.2f} -> {r['after']['keep']:.2f} change {r['keep_change']} | grow {r['before']['grow']:.2f} -> {r['after']['grow']:.2f} change {r['grow_change']} | n {r['before']['n']}, {r['after']['n']}"); return r
print("\n3. full plants next summer = keep x full now + grow x smaller now")
out["carry"], both = [], q.assign(e=q.year < SPLIT).groupby("site").e.nunique()
for zn in (MAIN, ISL, CEN):
    x = q[q.zone == zn]
    for nm, fn, y in (("Corrected for count noise", split, x), ("Not corrected", plain, x), ("With a constant added", floor, x), ("Same sites before and after", split, x[x.site.map(both) == 2]), ("Surveys within 30 days of each other", split, x[(x.doy_n - x.doy).abs() <= 30])):
        out["carry"].append(rates(y, fn, nm, zn))
    tot = {}
    for e, y in (("before", x[(x.year < SPLIT) & (x.year >= 2004)]), ("after", x[x.year >= SPLIT])): tot[e] = [r3(y.full_n.sum() / (y.full + y.small).sum()), r3(y.full_n.sum() / y.full.sum())]
    out.setdefault("totals", {})[zn] = tot; print("     full plants next summer per plant of any size now, and per full plant now:", tot)

# ---- 4. a signal
c = p[(p.year >= SPLIT) & (p.state == 1) & (p.next >= 0) & p.zone.isin([MAIN, ISL, CEN])].groupby(["cell", "year"]).agg(young=("young", "mean"), full=("full", "mean"), back=("next", lambda v: int(v.iloc[0] == 0)), long=("long", "first"), zone=("zone", "first")).reset_index()
print("\n4. low stretches since 2014 that came back the next year, by young plants per 100 m2 the summer before")
out["signal"] = []
for zn, y in [("All three zones", c)] + [(z, c[c.zone == z]) for z in (MAIN, ISL, CEN)] + [("Low 4 years or more", c[c.long]), ("Low 1 to 3 years", c[~c.long])]:
    for nm, w in (("none", y.young == 0), ("up to 3", (y.young > 0) & (y.young <= 3)), ("over 3", y.young > 3)):
        v = y[w]; out["signal"].append({"zone": zn, "young": nm, "n": int(len(v)), "back": int(v.back.sum()), "rate": r3(v.back.mean()), "ci": ci(boot([g for _, g in v.groupby("cell")], lambda g: g.back.mean())) if len(v) else None})
    print(f"  {zn:30s}", " | ".join(f"{r['young']}: {r['back']} of {r['n']} ({r['rate']:.0%}) {r['ci']}" for r in out["signal"][-3:]))

# ---- 5. depth
GRP = KEY + ["year", "band"]; DEEP = ["under 8", "8 to 14", "over 14"]
dd = pd.read_csv(sys.argv[4]).join(s[["cell", "lat"]], on="site", how="inner"); dd["zone"] = zone[dd.cell]
dd = dd.merge(pd.read_csv(sys.argv[7]), on=GRP, how="left")
def by_depth(x, name, zn, years=(LATE, last), least=4):
    W = [x[x.year.between(*w)].groupby(KEY + ["band"])[["young", "full", "urchins", "rock", "depth", "doy"]].mean() for w in ((2004, SPLIT - 1), years)]; rows = []
    for b in DEEP:
        a, e = (w.xs(b, level="band") if b in w.index.get_level_values("band") else w.iloc[:0] for w in W); k = a.index.intersection(e.index)
        if len(k) < least: continue
        a, e = a.loc[k], e.loc[k]; i = rng.integers(0, len(k), (BOOT, len(k))); row = {"zone": zn, "what": name, "band": b, "sites": len(k), "down": int((e.full < a.full).sum())}
        for v in ("young", "full"): row[v] = {"before": r3(a[v].mean()), "after": r3(e[v].mean()), "x": r3(e[v].sum() / a[v].sum()), "ci": ci(e[v].values[i].sum(1) / a[v].values[i].sum(1))}
        for v in ("urchins", "rock", "depth"): row[v] = [r3(np.nanmean(a[v])), r3(np.nanmean(e[v]))]
        rows.append(row); print(f"  {zn[-8:]:9s}{name:34s}{b:8s}{len(k):3d} sites, full plants down at {row['down']:2d} | " + " | ".join(f"{v} {row[v]['before']:.1f} -> {row[v]['after']:.1f} x{row[v]['x']:.2f} {row[v]['ci']}" for v in ("young", "full")) + f" | urchins per m2 {row['urchins']} rock {row['rock']} metres {row['depth']}")
    return rows
print("\n5. depth: same sites, against 2004-2013")
m = dd[dd.zone == MAIN]; w = m.assign(e=np.select([m.year.between(2004, SPLIT - 1), m.year >= LATE], ["a", "b"], "")); w = w[w.e != ""]
allb = (w.band + w.e).groupby(w.site).nunique()[lambda v: v == 6].index; fix = m[m.site.isin(allb)]
m0 = m.join(m[m.year < SPLIT].groupby(KEY).doy.median().rename("d0"), on=KEY); out["depth_sites"] = int(len(allb))
out["depth"] = by_depth(fix, "All three depths", MAIN) + by_depth(fix, "2014–18", MAIN, (SPLIT, LATE - 1)) + by_depth(dd[dd.zone == ISL], "Islands", ISL) + by_depth(dd[dd.zone == CEN], "Central", CEN)
out["depth_checks"] = []
for nm, x in (("San Diego County", m[m.lat < 33.2]), ("Los Angeles and Orange", m[m.lat.between(33.2, 33.95)]), ("North of Santa Monica", m[m.lat > 33.95]), ("Team VRG", m[m.campus == "VRG"]), ("Team UCSB", m[m.campus == "UCSB"]), ("Surveys within 3 weeks", m0[(m0.doy - m0.d0).abs() <= 21]), ("Rocky bottom only", m[m.rock >= .9])):
    out["depth_checks"] += by_depth(x, nm, MAIN)
out["depth_yearly"] = [{"band": b, "rows": [{"year": int(y), "n": int(len(v)), "full": r3(v.full.mean()), "young": r3(v.young.mean()), "urchins": r3(v.urchins.mean())} for y, v in fix[(fix.band == b) & (fix.year >= 2007)].groupby("year") if len(v) >= 5]} for b in DEEP]
n5 = dd[GRP + ["young", "small", "full"]].copy(); n5["year"] -= 1; q5 = dd.merge(n5, on=GRP, suffixes=("", "_n")); q5 = q5[q5.zone == MAIN]
out["depth_carry"] = [{**rates(q5[q5.band == b], plain, "carry-over, " + b, MAIN), "band": b} for b in DEEP]
print("\n6. what covers the reef")
r = pd.read_csv(sys.argv[6]); x = q.merge(r[KEY + ["year", "coralline_turf", "understory_100m2"]], on=KEY + ["year"]); x = x[(x.zone == MAIN) & (x.year >= SPLIT)]
out["cover"] = []
for cvr in ("coralline_turf", "understory_100m2"):
    for tgt in ("young_n", "full_n"):
        y = x.assign(a=x.groupby(["campus", "year"])[cvr].rank(pct=True), b=x.groupby(["campus", "year"])[tgt].rank(pct=True)); row = {"cover": cvr, "plants": tgt, "r": r3(y.a.corr(y.b)), "ci": ci(boot([v for _, v in y.groupby("site")], lambda v: v.a.corr(v.b))), "n": int(len(y))}; out["cover"].append(row); print("  mainland, rank correlation within team and year", row)
print("\n7. Palos Verdes, where divers have cleared urchins since 2013, and everywhere else")
pv = lambda x: x.lat.between(33.68, 33.85); out["pv"] = []
for nm, x in (("Palos Verdes", fix[pv(fix)]), ("Without Palos Verdes", fix[~pv(fix)]), ("Palos Verdes, any depth", m[pv(m)]), ("South of Santa Monica, without Palos Verdes", m[(m.lat < 33.95) & ~pv(m)])):
    out["pv"] += by_depth(x, nm, MAIN)
with open(sys.argv[8], "w") as f:
    json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
print(f"\nwrote {sys.argv[8]}")
