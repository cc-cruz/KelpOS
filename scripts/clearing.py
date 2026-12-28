"""Did clearing urchins bring back the shallow kelp off Palos Verdes? The tests and pass marks are in
plans/urchin_clearing_test.md, written before this was run. Pixel labels come from clearing_map.py.

Section 4 was added after seeing the first three.

usage: clearing.py CLEARING_PIXELS.csv KELP.nc DEPTH_DIR PLANTS_DEPTH.csv PLANTS.csv OUT.json
"""
import os, sys, json, warnings
from itertools import combinations
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, netCDF4 as nc
from low_state import r3
from depth_map import DepthMap

warnings.simplefilter("ignore"); BASE, CLEAN, LATE = (2008, 2012), (2014, 2015), (2019, 2025); EARLY = ["Honeymoon Cove", "Underwater Arch Cove"]; RESERVE = ["Point Vicente", "Long Point", "Abalone Cove"]
t = pd.read_csv(sys.argv[1], keep_default_na=False, na_values=[""]); t["reef"] = t.reef.fillna(""); t["group"] = t.group.fillna("")
d = nc.Dataset(sys.argv[2]); d.set_auto_maskandscale(False); year, quarter = d["year"][:], d["quarter"][:]; years = np.arange(1984, 2026); la, lo = d["latitude"][:], d["longitude"][:]
def read(ids):
    ids = np.asarray(ids); o = np.argsort(ids); v = np.empty((len(year), len(ids)), np.float32); lo_, hi = ids.min(), ids.max() + 1; v[:] = d["area"][:, lo_:hi][:, ids - lo_]; v[(v < 0) | (v > 900)] = np.nan; return v / 900
def peaks(v):
    """Yearly peak of the average cover over the pixels seen; a quarter needs half of them, a year needs three quarters."""
    m = np.where(np.isfinite(v).mean(1) >= .5, np.nanmean(v, axis=1), np.nan); return np.array([np.nanmax(m[year == y]) if np.isfinite(m[year == y]).sum() >= 3 else np.nan for y in years])
def avg(p, w): return np.nanmean(p[(years >= w[0]) & (years <= w[1])])

u = t[(t.group != "") & t.depth.between(2, 10) & (t.reef != "Resort Point")]; area = read(u.pixel); reefs = []
for (g, r), x in u.groupby(["group", "reef"]):
    if len(x) < 10: continue
    p = peaks(area[:, u.index.get_indexer(x.index)]); reefs.append({"reef": r, "group": g, "pixels": len(x), "depth": r3(x.depth.mean()), "p": p, "before": avg(p, BASE), "clean": avg(p, CLEAN), "late": avg(p, LATE)})
print("reef, group, pixels, depth | cover 2008-12, 2013, 2014-15, 2016-18, 2019-25")
for r in sorted(reefs, key=lambda r: (r["group"], r["reef"])): print(f"  {r['reef']:24s}{r['group']:8s}{r['pixels']:4d} px {r['depth']:4.1f} m | {r['before']:6.1%} {avg(r['p'], (2013, 2013)):6.1%} {r['clean']:6.1%} {avg(r['p'], (2016, 2018)):6.1%} {r['late']:6.1%}")
def shuffle(rows, treated, key):
    v = np.array([r[key] - r["before"] for r in rows]); on = np.array([r["reef"] in treated and r["group"] == "cleared" for r in rows]); real = v[on].mean() - v[~on].mean(); n = on.sum()
    every = [v[list(c)].mean() - np.delete(v, list(c)).mean() for c in combinations(range(len(v)), n)]; return real, float(np.mean(np.array(every) >= real - 1e-12)), len(every), v[on], v[~on]
never = [r for r in reefs if r["group"] == "barren"]; done = [r for r in reefs if r["group"] == "cleared"]; out = {}
def test(name, rows, treated, key):
    real, p, n, a, b = shuffle(rows, treated, key); row = {"name": name, "cleared": len(a), "never": len(b), "cleared_change": r3(a.mean()), "never_change": r3(b.mean()), "difference": r3(real), "p": r3(p), "ways": n, "beats_all": bool(a.min() > b.max())}
    print(f"  {name:52s} cleared {len(a)} reefs {a.mean():+.1%} {np.round(a * 100, 1)} | never {len(b)} reefs {b.mean():+.1%} {np.round(b * 100, 1)} | difference {real:+.1%}, p {p:.3f} of {n} ways, every cleared reef beats every other: {row['beats_all']}"); return row
first = [r for r in done if r["reef"] in EARLY] + never
print("\nTEST 1"); out["test1"] = test("2014-15, two coves done by January 2015", first, EARLY, "clean")
print("TEST 2"); names = [r["reef"] for r in done]; out["test2"] = test("2019-25, all cleared reefs", done + never, names, "late")
print("without the reserve"); nr = [r for r in never if r["reef"] not in RESERVE]; out["no_reserve"] = [test("2014-15", [r for r in done if r["reef"] in EARLY] + nr, EARLY, "clean"), test("2019-25", done + nr, names, "late")]

# matched depths: each cleared pixel against never-cleared pixels within 1.5 m of its depth
def change(w): return np.array([np.nanmean([np.nanmax(area[year == y, i]) if np.isfinite(area[year == y, i]).sum() >= 3 else np.nan for y in range(w[0], w[1] + 1)]) for i in range(area.shape[1])])
b0 = change(BASE); out["matched"] = []
for nm, w, keep in (("2014-15, two coves", CLEAN, EARLY), ("2019-25, all cleared", LATE, names)):
    c = change(w) - b0; a = np.where((u.group == "cleared") & u.reef.isin(keep))[0]; n = np.where(u.group == "barren")[0]; dz = np.abs(u.depth.values[a][:, None] - u.depth.values[n]) <= 1.5
    ref = np.array([np.nanmean(c[n[m]]) if m.sum() >= 5 else np.nan for m in dz]); x = {"name": nm, "pixels": int(np.isfinite(ref).sum()), "cleared": r3(np.nanmean(c[a][np.isfinite(ref)])), "never": r3(np.nanmean(ref))}; out["matched"].append(x); print("matched depth, pixel peaks", x)

# how big a difference could these reefs show? the same sums on windows that end before clearing
def placebo(rows, treated, gap, length):
    v = []
    for a in range(1984, 2013 - gap - length + 1):
        w0, w1 = (a, a + 4), (a + 4 + gap, a + 3 + gap + length)
        if w1[1] > 2012: break
        x = np.array([avg(r["p"], w1) - avg(r["p"], w0) for r in rows]); on = np.array([r["reef"] in treated and r["group"] == "cleared" for r in rows]); v.append(x[on].mean() - x[~on].mean())
    return np.array(v)
out["placebo"] = {}
for nm, v, real in (("test1", placebo(first, EARLY, 2, 2), out["test1"]["difference"]), ("test2", placebo(done + never, names, 7, 7), out["test2"]["difference"])):
    out["placebo"][nm] = {"windows": len(v), "sd": r3(v.std()), "least": r3(v.min()), "most": r3(v.max())}; print(f"{nm}: same sums before 2013, {len(v)} windows: {v.min():+.1%} to {v.max():+.1%}, spread {v.std():.1%}; real {real:+.1%}")

# ---- 3. the arithmetic
box = np.where((la > 33.68) & (la < 33.85) & (lo > -118.47) & (lo < -118.2))[0]; z = DepthMap(sys.argv[3]).at(la[box], lo[box]); sh = (z >= 2) & (z < 8); box, z = box[sh], z[sh]; v = read(box)
ha = lambda m, w: float(avg(np.array([np.nanmax(q) if np.isfinite(q).sum() >= 3 else np.nan for q in (lambda s: [s[year == y] for y in years])(np.where(np.isfinite(v[:, m]).mean(1) >= .5, np.nanmean(v[:, m], axis=1), np.nan))]), w) * m.sum() * .09)
lab = t.set_index("pixel").reindex(box); dist = lab.to_cleared_m.fillna(9999).values; km = lambda a, b: np.hypot((la[box] - a) * 110922, (lo[box] - b) * 111320 * np.cos(np.radians(33.74)))
far = np.minimum(km(33.713, -118.315), km(33.704, -118.291)); sets = {"On cleared blocks": (lab.group == "cleared").values, "Within 60 m of them": dist <= 60, "Within 150 m, plus White Point and Point Fermin": (dist <= 150) | (far <= 300)}
print("\nTEST 3: shallow canopy (2 to 8 m) off Palos Verdes, 2004-13 and 2019-25"); allm = np.ones(len(box), bool); o, n = ha(allm, (2004, 2013)), ha(allm, LATE); out["sum"] = {"before": r3(o), "after": r3(n), "pixels": len(box), "parts": []}; print(f"  all {len(box)} pixels: {o:.1f} -> {n:.1f} ha, gain {n - o:+.1f}")
for nm, m in sets.items():
    a, b = ha(m, (2004, 2013)), ha(m, LATE); c, e = ha(~m, (2004, 2013)), ha(~m, LATE); out["sum"]["parts"].append({"name": nm, "pixels": int(m.sum()), "before": r3(a), "after": r3(b), "rest_before": r3(c), "rest_after": r3(e), "share": r3((b - a) / (b - a + e - c))}); print(f"  {nm:50s}{m.sum():5d} px {a:.1f} -> {b:.1f} ha | the rest {c:.1f} -> {e:.1f} ha | share of the gain {(b - a) / (b - a + e - c):.0%}")
# ---- 4. the 2015 urchin die-off instead: added afterwards
p = t[t.depth.between(2, 8) & (t.to_cleared_m >= 30)].copy(); p["kind"] = np.where(p.barren >= .5, "barren", np.where(p.barren <= .05, "other", "")); p = p[p.kind != ""]
mid = p[(p.kind == "barren") & p.reef.isin([r["reef"] for r in never])].groupby("reef")[["lat", "lon"]].mean(); far = np.hypot((p.lat.values[:, None] - mid.lat.values) * 110922, (p.lon.values[:, None] - mid.lon.values) * 92500); p["place"] = np.where(far.min(1) <= 600, mid.index[far.argmin(1)], "")
W = {"before": (2004, 2013), "clean": CLEAN, "mid": (2016, 2018), "late": LATE}; out["dieoff"] = {"bands": [], "places": []}
print("\n4. never-cleared reef: 2010 barrens against reef beside them that was not barren")
for a, b in ((2, 5), (5, 8)):
    for k in ("barren", "other"):
        x = p[(p.depth >= a) & (p.depth < b) & (p.kind == k)]; pk = peaks(read(x.pixel)); row = {"from": a, "to": b, "kind": k, "pixels": len(x), **{w: r3(avg(pk, v)) for w, v in W.items()}}; out["dieoff"]["bands"].append(row); print("  ", row)
for pl, x in p[p.place != ""].groupby("place"):
    c = {k: peaks(read(x[x.kind == k].pixel)) for k in ("barren", "other") if (x.kind == k).sum() >= 8}
    if len(c) == 2: g = {k: avg(v, LATE) - avg(v, W["before"]) for k, v in c.items()}; out["dieoff"]["places"].append({"reef": pl, "barren": r3(g["barren"]), "other": r3(g["other"]), "pixels": [int((x.kind == k).sum()) for k in ("barren", "other")]}); print("  ", out["dieoff"]["places"][-1])
P = pd.read_csv(sys.argv[4]); P = P.join(pd.read_csv(sys.argv[5]).groupby("site")[["lat", "lon"]].mean(), on="site"); P = P[P.lat.between(33.68, 33.82) & P.lon.between(-118.45, -118.2) & (P.band == "under 8")]
NEAR = ["UNDERWATER_ARCH", "HAWTHORNE_REEF", "RESORT_POINT"]; out["divers"] = {"near": NEAR, "rows": []}      # within 400 m of a cleared reef
for y, x in P[P.year >= 2010].groupby("year"):
    w = x.site.isin(NEAR); out["divers"]["rows"].append({"year": int(y), **{k: {"sites": int(v.site.nunique()), "urchins": r3(v.urchins.mean()), "full": r3(v.full.mean())} for k, v in (("near", x[w]), ("other", x[~w])) if len(v)}})
q = P[~P.site.isin(NEAR)]; old, new = q[q.year.between(2010, 2014)].groupby("site").urchins.mean(), q[q.year.between(2015, 2025)].groupby("site").urchins.mean(); k = old.index.intersection(new.index)
out["divers"]["crash"] = {"sites": len(k), "before": r3(old[k].mean()), "after": r3(new[k].mean())}; print("   shallow urchins per m2 at sites away from cleared reefs, 2010-14 and 2015-25:", out["divers"]["crash"])
out["reefs"] = [{**{k: r[k] for k in ("reef", "group", "pixels", "depth")}, "before": r3(r["before"]), "clean": r3(r["clean"]), "late": r3(r["late"]), "years": [r3(v) if np.isfinite(v) else None for v in r["p"]]} for r in reefs]; out["years"] = [int(y) for y in years]
with open(sys.argv[-1], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
