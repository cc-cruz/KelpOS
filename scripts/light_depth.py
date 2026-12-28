"""Was it darker, or warmer, below the surface by the Point Loma kelp bed? Part 2 of plans/light_test.md, written before the city's
files were downloaded.

The City of San Diego lowers instruments at fixed stations. XMS is the percent of light that crosses 25 cm of water, turned here into
beam attenuation, -ln(XMS / 100) / 0.25 (per metre, higher is murkier). Readings are kept at set depths.

usage: light_depth.py CITY_DIR OUT.json
"""
import os, sys, json, glob, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from low_state import r3

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); BOOT = 4000; OLD, MID, NEW = (2004, 2013), (2014, 2018), (2019, 2024)
KELP = ["A1", "A6", "A7", "C4", "C5", "C6", "C7", "C8"]
x = pd.concat([pd.read_csv(f, usecols=["station", "depth_m", "date_sample", "parameter", "value"], low_memory=False) for f in sorted(glob.glob(sys.argv[1] + "/water_quality_2*.csv"))])
x = x[x.parameter.isin(["XMS", "TEMP"])]; x["value"] = pd.to_numeric(x.value, errors="coerce"); w = pd.to_datetime(x.date_sample, errors="coerce", format="mixed"); x["year"], x["month"], x["depth"] = w.dt.year, w.dt.month, x.depth_m.round()
n0 = len(x); x = x[((x.parameter == "XMS") & x.value.between(5, 92)) | ((x.parameter == "TEMP") & x.value.between(7, 27))]; print(f"dropped {n0 - len(x)} of {n0} readings outside the possible range")
where = pd.read_csv(sys.argv[1] + "/reference_stations_water_quality.csv").set_index("station"); print(where.reindex(KELP).T.to_string())
q = x.groupby(["parameter", "station", "depth", "year", "month", "date_sample"]).value.mean().unstack("parameter").dropna().reset_index(); q["beam"] = -np.log(q.XMS / 100) / .25; q["log"] = np.log(q.beam)
k = q[q.station.isin(KELP)]; print("\nprofiles a year at the kelp stations:", k.groupby("year").apply(lambda v: v.drop_duplicates(["station", "date_sample"]).shape[0]).to_dict()); print("readings by station and depth:\n", k.groupby(["station", "depth"]).size().unstack().fillna(0).astype(int).to_string())

def yearly(v, col):
    """mean departure from the same station, depth and calendar month in 2004-13, by year; every station-depth-month counts once"""
    m = v.groupby(["station", "depth", "month", "year"])[col].mean(); b = m[m.index.get_level_values("year").isin(range(OLD[0], OLD[1] + 1))].groupby(["station", "depth", "month"]).mean(); a = (m - b).dropna(); n = a.groupby("year").size(); return a.groupby("year").mean()[n >= .3 * n.median()]
def span(a, w): return a[(a.index >= w[0]) & (a.index <= w[1])].values
def compare(name, v, col="log", new=NEW, old=OLD, ratio=True):
    a = yearly(v, col); o, n = span(a, old), span(a, new); f = (lambda p, r: np.exp(p.mean(-1) - r.mean(-1))) if ratio else (lambda p, r: p.mean(-1) - r.mean(-1)); b = f(rng.choice(n, (BOOT, len(n))), rng.choice(o, (BOOT, len(o)))); row = {"name": name, "x": r3(float(f(n, o))), "ci": [r3(v) for v in np.percentile(b, [2.5, 97.5])], "years": len(n)}; print(f"  {name:58s} {'x' if ratio else ''}{row['x']:.3f} {row['ci']}  ({len(n)} years)"); return row
bed = k[k.depth.between(1, 18)]; low = k[((k.station.isin(["A1", "A6", "A7", "C7", "C8"])) & k.depth.between(12, 18)) | (k.station.isin(["C4", "C5", "C6"]) & (k.depth == 9))]; far = q[~q.station.isin(KELP) & q.depth.between(55, 100)]
out = {"murk": [], "temp": [], "cold": []}
print("\nTEST 4: murkiness against 2004-13, same station, depth and month"); out["test4"] = compare("Top to bottom, 2019-24", bed)
for nm, v, w in (("Near the bottom, 2019-24", low, NEW), ("Near the bottom, 2020-22", low, (2020, 2022)), ("Near the bottom, 2014-18", low, MID), ("Top 3 m, 2019-24", k[k.depth <= 3], NEW), ("Near the bottom, February to June, 2019-24", low[low.month.between(2, 6)], NEW), ("Deep water offshore (55 to 100 m), instrument check", far, NEW)): out["murk"].append(compare(nm, v, new=w))
print("\nTHE RIVAL: temperature, degrees C against 2004-13")
for nm, v, w in (("Near the bottom, 2019-24", low, NEW), ("Near the bottom, 2014-18", low, MID), ("Top 3 m, 2019-24", k[k.depth <= 3], NEW), ("Top 3 m, 2014-18", k[k.depth <= 3], MID), ("Deep water offshore (55 to 100 m), 2019-24", far, NEW)): out["temp"].append(compare(nm, v, "TEMP", w, ratio=False))
deep = k[k.station.isin(["A1", "A6", "A7", "C7", "C8"]) & k.depth.between(12, 18)].copy()
print("\nshare of readings colder than 14.5 C, where nitrate starts")
for dp in (12, 18):
    v = deep[deep.depth == dp].copy()
    for cut in (14.5,):
        v["cold"] = (v.TEMP < cut).astype(float); lev = v[v.year.between(*OLD)].groupby("month").cold.mean().mean(); row = {"depth": dp, "old": r3(lev), **{nm: r3(v[v.year.between(*w)].groupby("month").cold.mean().mean()) for nm, w in (("mid", MID), ("new", NEW))}, "diff": compare(f"{dp} m, change in the share that is cold, 2019-24", v, "cold", NEW, ratio=False), "diff_mid": compare(f"{dp} m, change in the share that is cold, 2014-18", v, "cold", MID, ratio=False)}; out["cold"].append(row); print("     ", {a: row[a] for a in ("old", "mid", "new")})
yb, yt = yearly(low, "log"), yearly(low, "TEMP"); out["yearly"] = [{"year": int(y), "murk": r3(float(np.exp(yb[y]))), "temp": r3(float(yt.get(y, np.nan)))} for y in yb.index if 2000 <= y <= 2024]; print("\nyear: murkiness near the bottom (1 is 2004-13), temperature against 2004-13"); print("  ", " | ".join(f"{r['year']} x{r['murk']:.2f} {r['temp']:+.1f}" for r in out["yearly"]))
with open(sys.argv[2], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
