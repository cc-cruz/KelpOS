"""What keeps the Southern California mainland low when urchins do not? Four suspects and one check on the instrument.

1. Spore supply. In 300 m patches, how often does an empty patch hold kelp again the next year, by distance to the
   nearest living canopy? If supply is the problem, the rate at a fixed distance stays the same and distances grow.
2. Water. A model fitted before 2014 on distance, years empty, how often the patch used to hold kelp and one measure of
   the water, then given the water that really occurred. Measures: temperature at 5 m on Scripps Pier, NOAA's index of
   nitrate brought up by upwelling (BEUTI, 32-34 N), and the 25 km satellite temperature.
3. Reef cover. What lies on the reef at dive sites surveyed both before 2014 and since 2019.
4. The satellite. Does it see less canopy for the same number of stipes counted by divers?

A patch is empty when its yearly peak is at most 1% of its good year and regrown when the next peak is at least 10%. The
good year is the 95th percentile before 2014. Living canopy is at least 0.18 ha in a patch. Water years run October to
September, the year leading into the summer peak.

usage: mainland.py CELLS.nc PATCHES.npz RESILIENCE.json DIVERS.csv REEF.csv PIER.zip BEUTI.csv OUT.json
"""
import os, sys, io, json, zipfile, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from kelp_table import load, SPLIT
from low_state import table, r3

warnings.simplefilter("ignore")
LATE, LIVING, EMPTY, GROWN, BOOT = 2019, .18, .01, .10, 300
BANDS, LABELS = [0, .45, 1, 2, 5, 1e4], ["under 0.5", "0.5 to 1", "1 to 2", "2 to 5", "over 5"]
rng = np.random.default_rng(0)
t = load(sys.argv[1])
d, state, dur, _, last = table(t); last = int(last)
with open(sys.argv[3]) as f:
    island = np.array(json.load(f)["cells"]["island"]).astype(bool)
reg = t.region
zone = np.select([reg == 3, reg == 2, (reg == 1) & island, reg == 1, reg == 0], ["Northern California", "Central California", "Southern California islands", "Southern California mainland", "Baja California"], "Oregon and Washington")
MAIN = "Southern California mainland"
ERAS = [("1985–2013", 1985, SPLIT - 1), (f"2014–18", SPLIT, LATE - 1), (f"{LATE}–{last % 100}", LATE, last)]
out = {"last": last, "eras": [e[0] for e in ERAS], "bands": LABELS}
pc = lambda v: f"{100 * v:.1f}%"
ci = lambda v: [r3(x) for x in np.nanpercentile(v, [2.5, 97.5])]

# ---- patches: yearly peak, empty spells, regrowth and distance to living canopy
z = np.load(sys.argv[2])
years = np.arange(1984, last + 1)
ann = np.full((len(z["lat"]), len(years)), np.nan, np.float32)
quarters = {}
for k, y in enumerate(years):
    q = z["canopy"][:, z["year"] == y] / 1e4
    ann[:, k] = np.where(np.isfinite(q).sum(1) >= 3, np.nanmax(np.where(np.isfinite(q), q, 0), axis=1), np.nan)
    quarters[y] = q
early = years < SPLIT
good = np.nanpercentile(ann[:, early], 95, axis=1)
rel = ann / good[:, None]
use = (z["npx"] >= 10) & (good >= .05 * z["npx"] * .09) & (z["cell"] >= 0) & (np.isfinite(ann[:, early]).sum(1) >= 15)
xy = np.c_[z["lon"] * 111.2 * np.cos(np.radians(z["lat"])), z["lat"] * 111.2]
run = np.zeros(rel.shape, int)
for k in range(len(years)):
    run[:, k] = np.where(rel[:, k] <= EMPTY, (run[:, k - 1] if k else 0) + 1, 0)
often = np.nansum(rel[:, early] >= GROWN, axis=1) / np.isfinite(rel[:, early]).sum(1)
rows = []
for k in range(1, len(years)):
    i = np.where(use & np.isfinite(rel[:, k]) & (rel[:, k - 1] <= EMPTY))[0]
    km = cKDTree(xy[ann[:, k - 1] >= LIVING]).query(xy[i])[0]
    ok = rel[i, k] >= GROWN
    nxt = rel[i, k + 1] if k + 1 < len(years) else np.full(len(i), np.nan)
    rows.append(pd.DataFrame({"patch": i, "year": years[k], "km": km, "y": ok.astype(int), "quarter": (rel[i, k] >= .25).astype(float), "twice": ((quarters[years[k]][i] >= GROWN * good[i, None]).sum(1) >= 2).astype(float),
                              "stays": np.where(np.isfinite(nxt), ok & (nxt >= GROWN), np.nan), "empty": run[i, k - 1], "often": often[i]}))
g = pd.concat(rows, ignore_index=True)
g["cell"] = z["cell"][g.patch]; g["zone"] = zone[g.cell]
g["band"] = pd.cut(g.km, BANDS, labels=LABELS); g["era"] = pd.cut(g.year, [0, SPLIT - 1, LATE - 1, 9999], labels=out["eras"])
out.update(patches=int(use.sum()), patches_main=int((use & (zone[np.maximum(z["cell"], 0)] == MAIN)).sum()), stretches_main=int((zone == MAIN).sum()))
print(f"{use.sum()} patches ({out['patches_main']} on the mainland), {len(g)} empty patch-years")

print("\n1. share of empty patches with kelp again the next year, by km to the nearest living canopy")
out["distance"], out["split"] = [], []
for zn in [MAIN, "Southern California islands", "Baja California", "Central California", "Northern California", "Oregon and Washington"]:
    h = g[g.zone == zn]
    for e in out["eras"]:
        x = h[h.era == e]; a = x.groupby("band", observed=False).y.agg(["mean", "size"])
        out["distance"].append({"zone": zn, "era": e, "rate": [r3(m) if n >= 40 else None for m, n in a.values], "n": [int(n) for n in a["size"]], "all": r3(x.y.mean()), "n_all": int(len(x)), "km": r3(x.km.median())})
        print(f"  {zn:29s} {e:10s} " + "  ".join(f"{b}: {pc(m)} ({int(n)})" for b, (m, n) in zip(LABELS, a.values)) + f" | all {pc(x.y.mean())}, middle distance {x.km.median():.1f} km")
    def share(h):
        a, b = h[h.year < SPLIT], h[h.year >= LATE]
        ra, wa, wb = a.groupby("band", observed=False).y.mean(), a.band.value_counts(normalize=True), b.band.value_counts(normalize=True)
        return (ra * wb).sum() - (ra * wa).sum(), b.y.mean() - a.y.mean()
    m, tot = share(h); parts = {c: x for c, x in h.groupby("cell")}; bs = []
    for _ in range(BOOT):
        a, b = share(pd.concat([parts[c] for c in rng.choice(list(parts), len(parts))])); bs.append(a / b)
    out["split"].append({"zone": zn, "fall": r3(tot), "from_distance": r3(m), "share": r3(m / tot), "ci": ci(bs)})
    print(f"     fall {100 * tot:.1f} points, of which being further from living kelp {100 * m:.1f} ({m / tot:.0%}, {ci(bs)})")
h = g[g.zone == MAIN]
out["strict"] = []
for nm, x, col in (("All empty patches", h, "y"), ("Regrown to 25% of a good year", h, "quarter"), ("Kelp seen in two or more quarters", h, "twice"), ("Regrown and still there a year later", h, "stays"),
                   ("Best ground only: kelp in half of years before 2014", h[h.often >= .5], "y"), ("Best ground, within 1 km of kelp, empty 1 or 2 years", h[(h.often >= .5) & (h.km < 1) & (h.empty <= 2)], "y")):
    v = [x[x.era == e][col] for e in out["eras"]]
    out["strict"].append({"what": nm, "rate": [r3(a.mean()) for a in v], "n": [int(a.notna().sum()) for a in v]})
    print(f"  mainland, {nm:54s} " + " | ".join(f"{pc(a.mean())} of {a.notna().sum()}" for a in v))

# ---- 2. water
L = zipfile.ZipFile(sys.argv[6]).read("LaJolla_TEMP_1916-202606.csv").decode("latin-1").splitlines()
head = next(i for i, l in enumerate(L) if l.startswith("YEAR"))
p = pd.read_csv(io.StringIO("\n".join(L[head:]))).iloc[:, :9]
p["date"] = pd.to_datetime(dict(year=p.YEAR, month=p.MONTH, day=p.DAY), errors="coerce")
p["deep"] = p.BOT_TEMP_C.where(p.BOT_FLAG == 0)
p = p.dropna(subset=["date"]).drop_duplicates("date").set_index("date")[["deep"]]["1983-10":]
base = p[:f"{SPLIT - 1}"]
clim = base.deep.groupby(base.index.dayofyear).mean()
clim = pd.concat([clim, clim, clim]).rolling(31, center=True).mean().iloc[len(clim):2 * len(clim)]
p["anom"] = p.deep - clim.reindex(p.index.dayofyear).values
p["cold"] = (p.deep < 14.5).astype(float).where(p.deep.notna())
wy = lambda i: np.where(i.month >= 10, i.year + 1, i.year)
b = pd.read_csv(sys.argv[7], skiprows=[1]); b["time"] = pd.to_datetime(b.time).dt.tz_localize(None)
b = b[b.latitude.between(32, 34)].groupby("time").BEUTI.mean()
s = pd.DataFrame({"y": np.where(t.quarter == 4, t.year + 1, t.year), "a": t.anom[zone == MAIN].mean(0)}).groupby("y").a.mean()
W = pd.DataFrame({"pier": p.groupby(wy(p.index)).anom.mean(), "cold": p.groupby(wy(p.index)).cold.mean(), "nitrate": b.groupby(wy(b.index)).mean()[lambda v: v.index >= 1989], "satellite": s})
out["yearly"] = [{"year": int(y), "rate": r3(x.y.mean()), "n": int(len(x)), "km": r3(x.km.median()), **{c: r3(W[c].get(y, np.nan)) for c in W}} for y, x in h.groupby("year") if y >= 1986]
MEASURES = [("none", "No water measure", []), ("pier", "Temperature at 5 m, Scripps Pier", ["pier"]), ("cold", "Share of days under 14.5 °C at 5 m", ["cold"]), ("nitrate", "Nitrate brought up by upwelling", ["nitrate"]), ("satellite", "Satellite temperature, 25 km", ["satellite"])]
m = h.assign(logkm=np.log(h.km + .1), logempty=np.log(h["empty"])).join(W, on="year"); m = m[m.year >= 1989]
tr = m[m.year < SPLIT]; yrs = np.sort(tr.year.unique()); by = {y: x for y, x in tr.groupby("year")}
PER = {"mid": m[m.year.between(SPLIT, LATE - 1)], "late": m[m.year >= LATE], str(last): m[m.year == last]}
out["water"] = {"from": int(yrs[0]), "observed": {k: r3(x.y.mean()) for k, x in PER.items()}, "n": {k: int(len(x)) for k, x in PER.items()}, "means": {c: [r3(W[c].loc[a:b].mean()) for a, b in ((1989, SPLIT - 1), (SPLIT, LATE - 1), (LATE, last))] for c in W}, "models": []}
print(f"\n2. mainland regrowth expected by a rule fitted on {yrs[0]}-{SPLIT - 1}; observed {({k: pc(x.y.mean()) for k, x in PER.items()})}")
for key, label, extra in MEASURES:
    cols = ["logkm", "logempty", "often"] + extra; mu, sd = tr[cols].mean(), tr[cols].std()
    X = lambda x: ((x[cols] - mu) / sd).values
    fit = lambda x: LogisticRegression(C=1.0, max_iter=2000).fit(X(x), x.y)
    pr = lambda M, x: M.predict_proba(X(x))[:, 1]
    M = fit(tr); bs = {k: [] for k in PER}
    for _ in range(BOOT):
        B = fit(pd.concat([by[y] for y in rng.choice(yrs, len(yrs))]))
        for k, x in PER.items(): bs[k].append(pr(B, x).mean())
    left = np.array([(by[y].y.mean(), pr(fit(tr[tr.year != y]), by[y]).mean()) for y in yrs])
    span, gaps = last - LATE + 1, []                                # placebo: the same length of run before 2014, left out of the fit
    for a in range(yrs[0], SPLIT - span + 1):
        w = tr.year.between(a, a + span - 1); gaps.append(tr[w].y.mean() - pr(fit(tr[~w]), tr[w]).mean())
    row = {"key": key, "label": label, "left_out": r3(spearmanr(*left.T)[0]), "expected": {k: r3(pr(M, x).mean()) for k, x in PER.items()}, "ci": {k: ci(v) for k, v in bs.items()}, "gap": r3(PER["late"].y.mean() - pr(M, PER["late"]).mean()), "placebo": [r3(min(gaps)), r3(max(gaps))]}
    out["water"]["models"].append(row)
    print(f"  {label:36s} left-out years {row['left_out']:+.2f} | " + " | ".join(f"{k} {pc(row['expected'][k])} [{pc(row['ci'][k][0])}, {pc(row['ci'][k][1])}]" for k in PER) + f" | gap since {LATE} {100 * row['gap']:+.1f} points, quiet {span}-year runs {100 * min(gaps):+.1f} to {100 * max(gaps):+.1f}")
print("  means before 2014, 2014-18, since 2019:", out["water"]["means"])

# ---- 3. reef cover
def to_cell(x):
    s = x.groupby("site")[["lat", "lon"]].mean()
    km = np.hypot((s.lon.values[:, None] - t.lon) * np.cos(np.radians(s.lat.values))[:, None], s.lat.values[:, None] - t.lat) * 111.2
    s["cell"] = km.argmin(1)
    return s[km.min(1) <= 4][["cell"]]
r = pd.read_csv(sys.argv[5]); r = r.join(to_cell(r), on="site", how="inner"); r["zone"] = zone[r.cell]
COVER = {"sand": "Sand and shell", "bare_rock": "Bare rock", "crusts": "Crusts", "turf": "Fine turf", "coralline_turf": "Coralline turf", "red_algae": "Red algae", "sargassum": "Invasive Sargassum", "other_brown": "Other brown algae", "kelp_holdfast": "Kelp holdfasts", "animals": "Attached animals"}
V = list(COVER) + ["understory_100m2", "giant_kelp_100m2"]
out["cover_names"], out["cover"] = COVER, []
print("\n3. reef cover at sites surveyed in 2004-2013 and since 2019 (share of points)")
for zn in (MAIN, "Southern California islands"):
    x = r[r.zone == zn]; a, b2 = (x[m_].groupby(["campus", "site"])[V].mean() for m_ in (x.year.between(2004, SPLIT - 1), x.year >= LATE)); k = a.index.intersection(b2.index); dif = b2.loc[k] - a.loc[k]
    for v in V:
        bs = [dif[v].values[rng.integers(0, len(k), len(k))].mean() for _ in range(BOOT)]
        out["cover"].append({"zone": zn, "what": v, "sites": len(k), "before": r3(a.loc[k, v].mean()), "after": r3(b2.loc[k, v].mean()), "ci": ci(bs), "share_up": r3((dif[v] > 0).mean())})
        if zn == MAIN or v == "coralline_turf": print(f"  {zn[20:]:9s} {v:18s} {a.loc[k, v].mean():7.3f} then {b2.loc[k, v].mean():7.3f}, change {ci(bs)}, up at {(dif[v] > 0).mean():.0%} of {len(k)} sites")
out["turf_teams"] = []
for team, x in r[r.zone == MAIN].groupby("campus"):
    a, b2 = (x[m_].groupby("site").coralline_turf.mean() for m_ in (x.year.between(2004, SPLIT - 1), x.year >= LATE)); k = a.index.intersection(b2.index)
    if len(k): out["turf_teams"].append({"team": team, "sites": len(k), "before": r3(a[k].mean()), "after": r3(b2[k].mean()), "up": int((b2[k] > a[k]).sum())}); print("  coralline turf, same sites, team", out["turf_teams"][-1])
c = r[r.zone == MAIN].groupby(["cell", "year"])[V].mean().reset_index(); col = {y: i for i, y in enumerate(t.years)}
c["state"] = [state[a, col[y]] for a, y in zip(c.cell, c.year)]; c["long"] = [dur[a, col[y]] >= 4 for a, y in zip(c.cell, c.year)]
c["next"] = [state[a, col[y + 1]] if y < last else -1 for a, y in zip(c.cell, c.year)]
now = c[c.year >= LATE]; q = c[(c.year >= SPLIT) & (c.state == 1) & (c.next >= 0)]
out["reef_state"] = {"up_n": int((now.state == 0).sum()), "long_n": int(now.long.sum()), "stretches": int(c.cell.nunique()), "san_diego": int((t.lat[c.cell.unique()] < 33.2).sum()), "back_n": int((q.next == 0).sum()), "stayed_n": int((q.next == 1).sum()),
                     "up": {v: r3(now[now.state == 0][v].mean()) for v in V}, "long": {v: r3(now[now.long][v].mean()) for v in V}, "back": {v: r3(q[q.next == 0][v].mean()) for v in V}, "stayed": {v: r3(q[q.next == 1][v].mean()) for v in V}}
def gap(frame, f): 
    parts = {a: x for a, x in frame.groupby("cell")}
    return ci([f(pd.concat([parts[a] for a in rng.choice(list(parts), len(parts))])) for _ in range(BOOT)])
for v in ("coralline_turf", "sand", "understory_100m2", "sargassum"):
    out["reef_state"][f"{v}_long_gap"] = gap(now, lambda x: x[x.long][v].mean() - x[x.state == 0][v].mean()); out["reef_state"][f"{v}_next_gap"] = gap(q, lambda x: x[x.next == 1][v].mean() - x[x.next == 0][v].mean())
    print(f"  since 2019 {v:18s} up {out['reef_state']['up'][v]:.3f}, low 4+ years {out['reef_state']['long'][v]:.3f}, gap {out['reef_state'][v + '_long_gap']} | before coming back {out['reef_state']['back'][v]:.3f}, before staying low {out['reef_state']['stayed'][v]:.3f}, gap {out['reef_state'][v + '_next_gap']}")
print(f"  {out['reef_state']['stretches']} mainland stretches surveyed, {out['reef_state']['san_diego']} in San Diego County; {out['reef_state']['back_n']} returns and {out['reef_state']['stayed_n']} stays")
out["turf_yearly"] = [{"team": k, "rows": [{"year": int(y), "v": r3(x.mean()), "n": int(len(x))} for y, x in v.groupby("year").coralline_turf if len(x) >= 5]} for k, v in r[(r.zone == MAIN) & (r.year >= 2004)].groupby("campus")]

# ---- 4. the satellite against divers: same site, same stipes
dv = pd.read_csv(sys.argv[4]); dv = dv[dv.source == "statewide"]; dv = dv.join(to_cell(dv), on="site", how="inner"); dv = dv[zone[dv.cell] == MAIN]
loc = dv.groupby("site")[["lat", "lon"]].mean(); near = dict(zip(loc.index, cKDTree(xy).query_ball_point(np.c_[loc.lon * 111.2 * np.cos(np.radians(loc.lat)), loc.lat * 111.2], 1.0)))
rows = []
for x in dv.itertuples():
    i = [k for k in near[x.site] if use[k]]
    if i and np.isfinite(ann[i, x.year - 1984]).any(): rows.append((x.site, x.year, x.giant_kelp_stipes + x.bull_kelp, np.nansum(ann[i, x.year - 1984]) / good[i].sum()))
q = pd.DataFrame(rows, columns=["site", "year", "stipes", "sat"]); q["era"] = np.digitize(q.year, [SPLIT, LATE]); q = q[q.site.isin(q.groupby("site").era.nunique()[lambda v: v >= 2].index)]
def shift(q):
    f = pd.DataFrame({"y": np.sqrt(q.sat.clip(0, 3)), "s": np.sqrt(q.stipes), "mid": (q.era == 1) * 1., "late": (q.era == 2) * 1.}); f = f - f.groupby(q.gid).transform("mean")
    return np.linalg.lstsq(f[["s", "mid", "late"]].values, f.y.values, rcond=None)[0]
parts = [x for _, x in q.groupby("site")]; est = shift(q.assign(gid=q.site))
bs = np.array([shift(pd.concat([parts[i].assign(gid=k) for k, i in enumerate(rng.integers(0, len(parts), len(parts)))], ignore_index=True)) for _ in range(BOOT)])
typical = float(np.sqrt(q.sat.clip(0, 3)).mean())
out["satellite"] = {"sites": len(parts), "n": int(len(q)), "late": r3(est[2]), "late_ci": ci(bs[:, 2]), "typical": r3(typical), "slope": r3(est[0]), "slope_ci": ci(bs[:, 0])}
print(f"\n4. satellite canopy (square root of the share of a good year, typically {typical:.2f}) at the same site and stipe count, since 2019 against before 2014: {est[2]:+.3f} {ci(bs[:, 2])}; slope on stipes {est[0]:.2f} {ci(bs[:, 0])}; {len(parts)} sites, {len(q)} surveys")
with open(sys.argv[8], "w") as f:
    json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
print(f"\nwrote {sys.argv[8]}")
