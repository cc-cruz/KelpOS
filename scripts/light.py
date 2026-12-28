"""Did the water get darker where the deep kelp vanished? The tests and pass marks are in plans/light_test.md, written before the
clarity data was downloaded. Section 4, when the deep kelp crashed, was added after seeing the results.

Kd at 490 nm (per metre, higher is darker) comes from three satellite records of Southern California: ESA CCI v6 (main), MODIS Aqua
and VIIRS. Light at depth z is exp(-Kd z) of the light at the surface.

usage: light.py CELLS.nc RESILIENCE.json KELP.nc DEPTH_DIR LIGHT_DIR PLANTS_DEPTH.csv PLANTS.csv OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, netCDF4 as nc
from scipy.stats import spearmanr, rankdata
from kelp_table import load
from low_state import r3
from depth_map import DepthMap

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); BOOT = 4000; OLD, MID, NEW = (2004, 2013), (2014, 2018), (2019, 2025)
t = load(sys.argv[1])
with open(sys.argv[2]) as f: island = np.array(json.load(f)["cells"]["island"]).astype(bool)
main = np.where((t.region == 1) & ~island)[0]; AREA = {"South": main[t.lat[main] < 33.85], "North": main[t.lat[main] >= 33.95], "Palos Verdes to Dana Point": main[(t.lat[main] >= 33.2) & (t.lat[main] < 33.85)], "San Diego County": main[t.lat[main] < 33.2]}
years = np.arange(1997, 2027); K1 = lambda k: .0864 + .884 * k - .00137 / k                       # Kd of all plant-useful light, Morel et al. 2007

def record(name, var):
    d = nc.Dataset(f"{sys.argv[5]}/{name}.nc"); x = np.ma.filled(d[var][:].astype(float), np.nan).squeeze(); x[(x <= .01) | (x > 5)] = np.nan
    when = nc.num2date(d["time"][:], d["time"].units); la, lo = np.meshgrid(d["latitude"][:], d["longitude"][:], indexing="ij"); g = np.full((len(years), 12, *la.shape), np.nan)
    for q, w in enumerate(when):
        if w.year >= years[0]: g[w.year - years[0], w.month - 1] = x[q]
    return {"g": K1(g), "lat": la, "lon": lo, "seen": np.isfinite(x).mean(0), "have": np.isfinite(x).any((1, 2)).sum()}
R = {n: record(n, v) for n, v in (("cci", "kd_490"), ("modis", "Kd_490"), ("viirs", "kd_490"))}

def km(r, i): return np.hypot((r["lon"] - t.lon[i]) * np.cos(np.radians(t.lat[i])), r["lat"] - t.lat[i]) * 111.2
def series(r, ids, lo=0, hi=10):
    """log Kd by year and month over the pixels near these stretches, each pixel counted once"""
    far = np.min([km(r, i) for i in ids], 0); w = (far >= lo) & (far < hi) & (r["seen"] >= .5); v = np.log(r["g"][:, :, w]); return np.where(np.isfinite(v).mean(2) >= .3, np.nanmean(v, 2), np.nan), int(w.sum())
def span(w): return (years >= w[0]) & (years <= w[1])
def anomaly(m, months=range(12), base=OLD):
    """yearly mean departure from the same calendar month's average in the base years; a year needs half its months"""
    m = m[:, list(months)]; a = m - np.nanmean(m[span(base)], 0); return np.where(np.isfinite(a).sum(1) >= len(list(months)) / 2, np.nanmean(a, 1), np.nan)
def ratio(a, new, old=OLD):
    o, n = (a[span(w)][np.isfinite(a[span(w)])] for w in (old, new)); f = lambda p, q: np.exp(p.mean(-1) - q.mean(-1)); b = f(rng.choice(n, (BOOT, len(n))), rng.choice(o, (BOOT, len(o)))); return float(f(n, o)), [r3(v) for v in np.percentile(b, [2.5, 97.5])], len(n)
def show(name, a, new, old=OLD): x, c, n = ratio(a, new, old); print(f"  {name:62s} x{x:.3f} {c} ({n} years)"); return {"name": name, "x": r3(x), "ci": c, "years": n}

out = {"tests": {}, "checks": [], "areas": []}; C = R["cci"]; A = {n: anomaly(series(C, ids)[0]) for n, ids in AREA.items()}
print("pixels used", {n: series(C, ids)[1] for n, ids in AREA.items()}); print("middle Kd of plant-useful light in 2004-13:", {n: r3(float(np.exp(np.nanmean(series(C, ids)[0][span(OLD)])))) for n, ids in AREA.items()})
out["level"] = {n: r3(float(np.exp(np.nanmean(series(C, ids)[0][span(OLD)])))) for n, ids in AREA.items()}
print("\nTEST 1: darkness in 2019-25 over 2004-13 (above 1 is darker)"); out["tests"]["south"] = show("South, main record", A["South"], NEW); out["tests"]["north"] = show("North, main record", A["North"], NEW); out["tests"]["gap"] = show("South over north", A["South"] - A["North"], NEW)
for n in ("Palos Verdes to Dana Point", "San Diego County"): out["areas"].append(show(n, A[n], NEW))
print("\nchecks"); ck = lambda *a: out["checks"].append(show(*a)); ck("South, 2014-18 instead", A["South"], MID); ck("South, 2020-22 (the reported blooms)", A["South"], (2020, 2022)); ck("South, spring only (February to June)", anomaly(series(C, AREA["South"])[0], range(1, 6)), NEW)
ck("South, 40 to 80 km offshore", anomaly(series(C, AREA["South"], 40, 80)[0]), NEW); ck("South, nearest 5 km only", anomaly(series(C, AREA["South"], 0, 5)[0]), NEW)
for nm in ("modis",): ck("South, MODIS alone", anomaly(series(R[nm], AREA["South"])[0]), NEW); ck("North, MODIS alone", anomaly(series(R[nm], AREA["North"])[0]), NEW)
v = {n: anomaly(series(R["viirs"], AREA[n])[0], base=(2012, 2018)) for n in ("South", "North")}; ck("South, VIIRS alone, against 2012-18", v["South"], NEW, (2012, 2018)); ck("South, main record, against 2012-18", A["South"], NEW, (2012, 2018)); ck("South, MODIS alone, against 2012-18", anomaly(series(R["modis"], AREA["South"])[0]), NEW, (2012, 2018))

# ---- 2. is it enough
k0 = out["level"]["South"]; r = out["tests"]["south"]["x"]; out["enough"] = {"needed": 1.25, "ratio": r, "depth": [{"was": z, "now": r3(z / r), "now_range": [r3(z / out["tests"]["south"]["ci"][1]), r3(z / out["tests"]["south"]["ci"][0])], "light_was": r3(float(np.exp(-k0 * z))), "light_now": r3(float(np.exp(-k0 * r * z)))} for z in (14, 17, 21)]}
print("\nTEST 2: light found at one depth in 2004-13 is now found at"); [print("  ", d) for d in out["enough"]["depth"]]

# ---- 3. dark years and deep canopy
d = nc.Dataset(sys.argv[3]); d.set_auto_maskandscale(False); la, lo, yr = d["latitude"][:], d["longitude"][:], d["year"][:]; cover = {}
box = np.where((la > 32.5) & (la < 33.85) & (lo > -118.47) & (lo < -117.05) & ~((la < 33.65) & (lo < -118)))[0]   # the last part leaves out Catalina and San Clemente islands
z = DepthMap(sys.argv[4]).at(la[box], lo[box]); v = d["area"][:, box.min():box.max() + 1][:, box - box.min()].astype(np.float32); v[(v < 0) | (v > 900)] = np.nan
cy = np.arange(1998, 2026)
for n, a, b in (("shallow", 2, 8), ("middle", 8, 14), ("deep", 14, 30)):
    w = (z >= a) & (z < b); m = np.nanmean(v[:, w], 1) / 900; m[np.isfinite(v[:, w]).mean(1) < .5] = np.nan; cover[n] = np.array([np.nanmax(m[yr == y]) for y in cy])
gap = np.log((cover["deep"] + .005) / (cover["middle"] + .005)); deep = np.log(cover["deep"] + .005); dark = A["South"]
def shifted(x, y):
    s = spearmanr(x, y)[0]; other = [spearmanr(np.roll(x, k), y)[0] for k in range(1, len(x))]; return float(s), float((1 + sum(o <= s for o in other)) / len(x))
print("\nTEST 3: deep canopy against middle canopy, and darkness the year before, 1998-2025"); out["yearly_link"] = []
for nm, y, lag in (("Deep over middle, darkness the year before", gap, 1), ("Deep over middle, same year", gap, 0), ("Deep canopy alone, darkness the year before", deep, 1)):
    x = np.array([dark[years == q - lag][0] for q in cy]); ok = np.isfinite(x) & np.isfinite(y); s, p = shifted(x[ok], y[ok]); dx, dy = np.diff(x), np.diff(y); g = np.isfinite(dx) & np.isfinite(dy); c, pc = shifted(dx[g], dy[g]); early = ok & (cy < 2019); e = spearmanr(x[early], y[early])[0]
    out["yearly_link"].append({"name": nm, "n": int(ok.sum()), "r": r3(s), "p": r3(p), "change_r": r3(c), "change_p": r3(pc), "before_2019": r3(float(e))}); print("  ", out["yearly_link"][-1])
out["yearly"] = [{"year": int(y), **{k: (r3(float(np.exp(a[i]))) if np.isfinite(a[i]) else None) for k, a in (("south", A["South"]), ("north", A["North"]), ("modis", anomaly(series(R["modis"], AREA["South"])[0])))}} for i, y in enumerate(years) if 1998 <= y <= 2025]
out["canopy"] = [{"year": int(y), **{k: r3(float(c[i])) for k, c in cover.items()}} for i, y in enumerate(cy)]
print("\nyear, south, north, MODIS south (1 is the 2004-13 average) | cover deep, middle"); [print("  ", a["year"], a["south"], a["north"], a["modis"], "|", c["deep"], c["middle"]) for a, c in zip(out["yearly"], out["canopy"])]
# ---- 4. when did the deep kelp crash? added afterwards
import pandas as pd
ay = np.arange(1984, 2026); out["crash"] = {"years": ay.tolist()}; zone = lambda n, w: ((la[box] < 33.2) if n == "sd" else (la[box] >= 33.2)) & (z >= 14) & (z < 30)
for n in ("sd", "pv"): w = zone(n, 0); m = np.where(np.isfinite(v[:, w]).mean(1) >= .5, np.nanmean(v[:, w], 1), np.nan); out["crash"][n] = [r3(float(np.nanmax(m[yr == y]) * w.sum() * .09 / 900)) for y in ay]
w = zone("sd", 0); out["crash"]["sd_2026_so_far"] = r3(float(np.nanmax(np.nanmean(v[:, w], 1)[yr == 2026]) * w.sum() * .09 / 900))
q = pd.read_csv(sys.argv[6]); q = q.join(pd.read_csv(sys.argv[7]).groupby("site")[["lat", "lon"]].mean(), on="site"); q = q[(q.band == "over 14") & q.lat.between(32.4, 33.85) & (q.lon > -118.47) & ~((q.lat < 33.65) & (q.lon < -118))]
q["area"] = np.where(q.lat < 33.2, "San Diego County", np.where(q.lat < 33.68, "Orange County", "Palos Verdes")); s = q[q.year.between(2013, 2017)]; out["crash"]["deep_surveys_2013_17"] = {n: int((s.area == n).sum()) for n in ("San Diego County", "Orange County", "Palos Verdes")}
sd = dict(zip(ay.tolist(), out["crash"]["sd"])); g = lambda a, b: r3(float(np.mean([sd[y] for y in range(a, b + 1)]))); out["crash"]["means"] = {"1994-97": g(1994, 1997), "2004-13": g(2004, 2013), "2014-15": g(2014, 2015), "2016-18": g(2016, 2018), "2019-25": g(2019, 2025)}; print("\n4. San Diego deep canopy, ha", out["crash"]["means"], "| deep dive surveys 2013-17", out["crash"]["deep_surveys_2013_17"]); print("   after 1998:", [sd[y] for y in range(1998, 2005)], "after 2016:", [sd[y] for y in range(2016, 2026)])
with open(sys.argv[8], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
