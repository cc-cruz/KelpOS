"""Why did San Diego's deep kelp come back after 1998 and not after 2016? The tests and pass marks are in plans/recovery_test.md,
written before the wave data and the city's 1990s water data were downloaded.

A rule learned on 1985-2013, without 1998-2002, gives this year's deep canopy from last year's. It is run forward freely from each
crash to see what recovery was to be expected, first on its own and then with each possible cause added. The section marked
"added afterwards" was written after seeing those results.

usage: recovery.py KELP.nc DEPTH_DIR PIER.zip WAVES.nc CITY_DIR CITY_1990S_DIR LIGHT.json OUT.json
"""
import os, sys, json, io, glob, zipfile, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, netCDF4 as nc
from scipy.spatial import cKDTree
from low_state import r3
from depth_map import DepthMap

warnings.simplefilter("ignore"); RUNS, EPS = 4000, .005; YEARS = np.arange(1984, 2026); FIT = np.array([y for y in range(1985, 2014) if not 1998 <= y <= 2002])
wy = lambda i: np.where(i.month >= 10, i.year + 1, i.year)                                           # October to September

# ---- canopy
d = nc.Dataset(sys.argv[1]); d.set_auto_maskandscale(False); la, lo, yr = d["latitude"][:], d["longitude"][:], d["year"][:]
box = np.where((la > 32.45) & (la < 34.6) & (lo > -120.6) & (lo < -117.05) & ~((la < 33.65) & (lo < -118)) & ~((la < 34.15) & (lo < -119.25)))[0]   # mainland only
z = DepthMap(sys.argv[2]).at(la[box], lo[box]); v = d["area"][:, box.min():box.max() + 1][:, box - box.min()].astype(np.float32); v[(v < 0) | (v > 900)] = np.nan; la, lo = la[box], lo[box]
xy = np.c_[lo * np.cos(np.radians(33)) * 111.2, la * 111.2]; cell = np.floor(la / .05).astype(int) * 10000 + np.floor(-lo / .05).astype(int)
peak = np.array([np.nanmax(v[yr == y], 0) for y in YEARS]) / 900                                    # best quarter of each pixel, for kelp nearby

def stretches(south, north, shallow, deep):
    use = (la >= south) & (la < north) & (z >= shallow) & (z < deep); C, N, A, L = [], [], [], []
    for c in np.unique(cell[use]):
        w = use & (cell == c)
        if w.sum() < 20: continue
        m = np.nanmean(v[:, w], 1) / 900; m[np.isfinite(v[:, w]).mean(1) < .5] = np.nan; C.append([np.nanmax(m[yr == y]) if np.isfinite(m[yr == y]).any() else np.nan for y in YEARS]); N.append(w.sum())
        near = [np.array(q) for q in cKDTree(xy).query_ball_point(xy[w][:: max(1, w.sum() // 60)], 1.0)]; A.append(np.nanmean([np.nansum(peak[:, q], 1) * .09 for q in near], 0)); L.append(la[w].mean())
    return {"cover": np.array(C).T, "n": np.array(N), "near": np.array(A).T, "lat": np.array(L)}

# ---- the possible causes, by year
t = zipfile.ZipFile(sys.argv[3]).read("LaJolla_TEMP_1916-202606.csv").decode("latin-1").splitlines(); p = pd.read_csv(io.StringIO("\n".join(t[next(i for i, l in enumerate(t) if l.startswith("YEAR")):]))).iloc[:, :9]
p["date"] = pd.to_datetime(dict(year=p.YEAR, month=p.MONTH, day=p.DAY), errors="coerce"); p["top"] = pd.to_numeric(p.SURF_TEMP_C, errors="coerce").where(p.SURF_FLAG == 0); p["low"] = pd.to_numeric(p.BOT_TEMP_C, errors="coerce").where(p.BOT_FLAG == 0); p = p.dropna(subset=["date"]).drop_duplicates("date").set_index("date")["1982":]
def share(s, test, months):
    """share of days passing the test, each month counting the same, for years with every month at least a third sampled"""
    s = s[s.index.month.isin(months)].dropna(); g = test(s).astype(float).groupby([wy(s.index) if 10 in months and len(months) > 6 else s.index.year, s.index.month]); m = g.mean().where(g.size() >= 10).unstack(); return m.mean(1).where(m.notna().sum(1) >= len(months) - 1)
cold = share(p.low, lambda s: s < 14.5, list(range(1, 13))); hot = share(p.top, lambda s: s >= 23, [6, 7, 8, 9, 10]) * 153; hot.index = hot.index + 1
w = nc.Dataset(sys.argv[4]); s = pd.DataFrame({"h": np.ma.filled(w["WVHT"][:].astype(float), np.nan), "t": np.ma.filled(w["DPD"][:].astype(float), np.nan)}, index=pd.to_datetime(np.array(w["time"][:]), unit="s")).sort_index(); s["power"] = .49 * s.h ** 2 * s.t
day = s.power.resample("1D").agg(["mean", "count"]); day = day["mean"].where(day["count"] >= 12); day = day[day.index.month.isin([10, 11, 12, 1, 2, 3, 4])]; g = day.groupby(wy(day.index)); waves = g.max().where(g.apply(lambda q: q.notna().sum()) >= 127)
CAUSE = {"cold": ("Cold, rich water", cold, 1), "hot": ("Surface heat the summer before", hot, -1), "waves": ("Storm waves", np.log(waves), -1)}
T = pd.DataFrame({k: c[1].reindex(YEARS) for k, c in CAUSE.items()}); print("missing years:", {k: T.index[T[k].isna()].tolist() for k in T})

# ---- the rule
def design(S, causes, rows):
    """rows are year positions; returns X per year and stretch, with a level for each stretch"""
    Y = np.log(S["cover"] + EPS); k = len(S["n"]); X = [np.broadcast_to(np.eye(k), (len(rows), k, k)), Y[rows - 1][..., None]]
    for c in causes:
        x = np.log(S["near"] + .1)[rows - 1] if c == "near" else np.repeat(T[c].values[rows][:, None], k, 1); X.append(x[..., None])
    return np.concatenate(X, 2), Y[rows]
def fit(S, causes, years):
    X, Y = design(S, causes, years - YEARS[0]); ok = np.isfinite(X).all(2) & np.isfinite(Y); b = np.linalg.lstsq(X[ok], Y[ok], rcond=None)[0]; e = Y - X @ b; return b, e[ok.all(1)]
def skill(S, causes, years):
    """error in left-out years against the plain rule, on the same years; below 1 is better"""
    years = np.array([y for y in years if np.isfinite(design(S, causes, np.array([y - YEARS[0]]))[0]).all()]); out = []
    for c in ([], causes):
        err = []
        for y in years:
            b, _ = fit(S, c, years[years != y]); X, Y = design(S, c, np.array([y - YEARS[0]])); err.append(np.nanmean((Y - X @ b) ** 2))
        out.append(np.array(err))
    return float(out[1].sum() / out[0].sum())
def run(S, causes, start, first, last, seed=0):
    """free runs from what was seen in the start year; canopy in ha, run x year"""
    rng = np.random.default_rng(seed); b, e = fit(S, causes, FIT); usual = np.nanmean(design(S, causes, FIT - YEARS[0])[0], (0, 1)); k = len(S["n"]); ha = S["n"] * .09; y = np.repeat(np.log(S["cover"][start - YEARS[0]] + EPS)[None], RUNS, 0); out = []
    for q in range(start + 1, last + 1):
        x = design(S, causes, np.array([q - YEARS[0]]))[0][0]; x = np.where(np.isfinite(x), x, usual); y = np.clip(b[:k] + b[k] * y + x[:, k + 1:] @ b[k + 1:] + e[rng.integers(len(e), size=RUNS)], np.log(EPS), np.log(1 + EPS)); out.append(((np.exp(y) - EPS) * ha).sum(1))
    return np.array(out).T[:, first - start - 1:]
def judge(S, causes, start, first, last):
    r = run(S, causes, start, first, last); m = r.mean(1); seen = np.nansum((S["cover"] * S["n"] * .09)[first - YEARS[0]:last - YEARS[0] + 1], 1).mean(); lo_, mid, hi = np.percentile(m, [5, 50, 95]); return {"seen": r3(float(seen)), "mid": r3(float(mid)), "range": [r3(float(lo_)), r3(float(hi))], "below": r3(float((m <= seen).mean())), "years": [[r3(float(a)) for a in np.percentile(r[:, j], [5, 50, 95])] for j in range(r.shape[1])]}
EVENTS = {"1988": (1988, 1989, 1992), "1993": (1993, 1994, 1997), "1998": (1998, 1999, 2002), "2016": (2016, 2017, 2025)}

def test(S, label, loud=True):
    say = print if loud else (lambda *a: None); base = {k: judge(S, [], *e) for k, e in EVENTS.items()}; b, e = fit(S, [], FIT); say(f"\n== {label}: {len(S['n'])} stretches, {S['n'].sum() * .09:.0f} ha of reef; last year's canopy carries over {b[len(S['n'])]:.2f}; {len(e)} years fitted")
    say("TEST 1, the plain rule run forward from each crash (ha, mean of the years after)"); [say(f"   from {k}: seen {r['seen']:.1f}, expected {r['mid']:.1f}, 90% range {r['range']}, {r['below']:.1%} of runs as low") for k, r in base.items()]
    say("TEST 2, causes added"); rows = []
    for nm, cs in (("Cold, rich water", ["cold"]), ("Surface heat the summer before", ["hot"]), ("Storm waves", ["waves"]), ("Kelp within 1 km", ["near"]), ("All four", ["cold", "hot", "waves", "near"])):
        b, _ = fit(S, cs, FIT); k = len(S["n"]); sign = {"cold": 1, "hot": -1, "waves": -1, "near": 1}; sd = {c: T[c].loc[FIT].std() if c != "near" else np.nanstd(np.log(S["near"] + .1)) for c in cs}; eff = {c: r3(float(b[k + 1 + j] * sd[c])) for j, c in enumerate(cs)}; s_ = skill(S, cs, FIT); a, c98 = judge(S, cs, *EVENTS["2016"]), judge(S, cs, *EVENTS["1998"])
        half = np.log(max(a["mid"], .01)) <= (np.log(base["2016"]["mid"]) + np.log(max(base["2016"]["seen"], .01))) / 2; one = all(eff[c] * sign[c] > 0 for c in cs) and s_ < 1; two = a["range"][0] <= a["seen"] <= a["range"][1] and half; three = c98["range"][0] <= c98["seen"] <= c98["range"][1]
        rows.append({"name": nm, "causes": cs, "effect": eff, "skill": r3(s_), "after2016": a, "after1998": c98, "learned": bool(one), "explains": bool(two), "keeps1998": bool(three)}); say(f"   {nm:32s} effect per sd {eff}, error x{s_:.3f} | after 2016: expected {a['mid']:.1f} {a['range']}, seen {a['seen']:.1f} ({a['below']:.1%} as low) | after 1998: expected {c98['mid']:.1f} {c98['range']}, seen {c98['seen']:.1f} | 1 {one} 2 {two} 3 {three}")
    return {"label": label, "stretches": len(S["n"]), "ha": r3(float(S["n"].sum() * .09)), "events": base, "causes": rows}
if __name__ == "__main__":
    SD = stretches(32.45, 33.2, 14, 30); out = {"main": test(SD, "San Diego County, deeper than 14 m"), "checks": [test(stretches(32.45, 33.2, 8, 14), "San Diego County, 8 to 14 m"), test(stretches(32.45, 33.85, 14, 30), "Palos Verdes to San Diego, deeper than 14 m")]}
    out["seen"] = [{"year": int(y), "ha": r3(float(a))} for y, a in zip(YEARS, np.nansum(SD["cover"] * SD["n"] * .09, 1))]

    # ---- added afterwards
    north = stretches(33.95, 34.6, 14, 30); a = {"restart": judge(SD, [], 2020, 2021, 2025), "restart_all": judge(SD, ["cold", "hot", "waves", "near"], 2020, 2021, 2025), "north": judge(north, [], *EVENTS["2016"]), "north1998": judge(north, [], *EVENTS["1998"])}
    b, _ = fit(SD, [], FIT); X, Y = design(SD, [], np.arange(1, len(YEARS))); miss = np.nanmean(Y - X @ b, 1); a["miss"] = [[int(y), r3(float(np.exp(m)))] for y, m in zip(YEARS[1:], miss)]; tot = np.nansum(SD["cover"] * SD["n"] * .09, 1); nine = [tot[i:i + 9].mean() for i in range(len(YEARS) - 17)]; a["worst_nine"] = {"from": int(YEARS[int(np.argmin(nine))]), "ha": r3(float(min(nine)))}
    a["alike"] = [{"year": int(y), "before": r3(float(tot[y - 1 - YEARS[0]])), "after": r3(float(tot[y - YEARS[0]])), "cold": r3(float(T.cold[y] * 365)), "hot": r3(float(T.hot[y])), "waves": r3(float(np.exp(T.waves[y])))} for y in YEARS[1:] if T.cold[y] * 365 >= 30 and T.hot[y] < 27 and tot[y - 1 - YEARS[0]] < 30]; out["after"] = a
    print("\nADDED AFTERWARDS"); [print("  ", k, {i: a[k][i] for i in ("seen", "mid", "range", "below")}) for k in ("restart", "restart_all", "north", "north1998")]; print("   regrowth against the rule by year:", a["miss"]); print("   worst nine years before 2016:", a["worst_nine"]); [print("  ", q) for q in a["alike"]]

    # ---- side by side
    c = pd.concat([pd.read_csv(f, usecols=["station", "depth_m", "date_sample", "parameter", "value"], low_memory=False) for f in sorted(glob.glob(sys.argv[5] + "/water_quality_2*.csv")) + glob.glob(sys.argv[6] + "/*.csv")]); c = c[(c.parameter == "TEMP") & c.station.isin(["A1", "A6", "A7", "C7", "C8"]) & c.depth_m.round().eq(18)]; c["value"] = pd.to_numeric(c.value, errors="coerce"); c = c[c.value.between(7, 27)]; q = pd.DatetimeIndex(pd.to_datetime(c.date_sample, errors="coerce", format="mixed")); m = pd.DataFrame({"y": wy(q), "m": q.month, "v": c.value.values, "c": (c.value < 14.5).values.astype(float)}).groupby(["y", "m"]).mean(); n = m.v.groupby("y").size(); bed, bedcold = (m[k].groupby("y").mean()[n >= 10] for k in ("v", "c"))
    with open(sys.argv[7]) as f: dark = pd.Series({r["year"]: r["south"] for r in json.load(f)["yearly"]})
    near = pd.Series((SD["near"] * SD["n"]).sum(1) / SD["n"].sum(), YEARS + 1); side = {"cold": ("Days under 14.5 °C, 5 m down at Scripps Pier", cold * 365, "days"), "bedcold": ("Readings under 14.5 °C, 18 m down at Point Loma", bedcold * 100, "%"), "bed": ("Temperature 18 m down at Point Loma", bed, "°C"), "hot": ("Days at 23 °C or more at the pier surface, the summer before", hot, "days"), "waves": ("Strongest day of waves, October to April", waves, "kW/m"), "near": ("Kelp within 1 km of the deep reef, the year before", near, "ha"), "dark": ("Surface darkness against 2004-13", dark, "x")}; out["side"] = []
    print("\nSIDE BY SIDE, mean of the years (lowest to highest)")
    for k, (nm, x, unit) in side.items():
        f = lambda a, b: x[(x.index >= a) & (x.index <= b)].dropna(); row = {"key": k, "name": nm, "unit": unit, **{w: {"mean": r3(float(f(*e).mean())), "low": r3(float(f(*e).min())), "high": r3(float(f(*e).max())), "n": len(f(*e))} for w, e in (("usual", (1985, 2013)), ("after1998", (1999, 2002)), ("after2016", (2017, 2020)), ("late", (2021, 2025)))}, "yearly": [[int(y), r3(float(a))] for y, a in x.items() if 1985 <= y <= 2026 and np.isfinite(a)]}; out["side"].append(row); print(f"   {nm:62s} " + " | ".join(f"{w} {row[w]['mean']} ({row[w]['low']}-{row[w]['high']}, n{row[w]['n']})" for w in ("usual", "after1998", "after2016", "late")))
    with open(sys.argv[8], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
