"""Does the Landsat canopy record show the loss of deep kelp that divers see on the Southern California mainland?

The test, its bands, its pass mark and one change to it are in plans/deep_canopy_test.md, written before this was run. The
planned number passes, but it adds up all stretches, and most deep canopy is off San Diego while most shallow canopy is
farther north. So it partly compares places. The second half compares depths only within the same stretch, and by area. That
half was added after seeing the first.

usage: deep_canopy.py KELP.nc CELLS.nc RESILIENCE.json DEPTH_DIR PLANTS.csv OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, netCDF4 as nc
from kelp_table import load
from low_state import r3
from depth_map import DepthMap

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); BOOT, LEAST = 2000, 20
BANDS = ["under 8", "8 to 14", "over 14"]; EDGE = [2, 8, 14, 30]
t = load(sys.argv[2])
with open(sys.argv[3]) as f: island = np.array(json.load(f)["cells"]["island"]).astype(bool)
zone = np.where(t.region != 1, "", np.where(island, "islands", "mainland"))
d = nc.Dataset(sys.argv[1]); d.set_auto_maskandscale(False)
la, lo, year, quarter = d["latitude"][:], d["longitude"][:], d["year"][:], d["quarter"][:]
key = {(int(np.floor(a / .05 + 1e-6)), int(np.floor(o / .05 + 1e-6))): i for i, (a, o) in enumerate(zip(t.lat, t.lon))}
cell = np.array([key.get((i, j), -1) for i, j in zip(np.floor(la / .05).astype(int), np.floor(lo / .05).astype(int))])
near = np.where((cell >= 0) & (zone[np.maximum(cell, 0)] != ""))[0]
print("pixels found per stretch against the table:", r3(np.corrcoef(np.bincount(cell[near], minlength=len(t.lat))[zone != ""], t.npx[zone != ""])[0, 1]), "| total", len(near), int(t.npx[zone != ""].sum()))
z = DepthMap(sys.argv[4]).at(la[near], lo[near]); band = np.digitize(z, EDGE) - 1; ok = np.isfinite(z) & (z >= EDGE[0]) & (z < EDGE[-1])
out = {"bands": BANDS, "pixels": {}, "step0": {}}
for zn in ("mainland", "islands"):
    m = zone[cell[near]] == zn; out["pixels"][zn] = {"all": int(m.sum()), "used": int((m & ok).sum()), "shallower": r3((z[m] < 2).mean()), "deeper": r3((z[m] >= 30).mean()), "middle": r3(np.nanmedian(z[m])), "by_band": [int((m & ok & (band == b)).sum()) for b in range(3)]}; print(zn, out["pixels"][zn])

# mean canopy per stretch, band and quarter over the pixels seen
near, band, c = near[ok], band[ok], cell[near][ok]; g = c * 3 + band; G = len(t.lat) * 3; T = len(year)
tot, seen, size = np.zeros((G, T)), np.zeros((G, T)), np.bincount(g, minlength=G); fill = getattr(d["area"], "_FillValue", None)
for a in range(0, len(la), 4096):
    w = np.where((near >= a) & (near < a + 4096))[0]
    if not len(w): continue
    v = d["area"][:, a:a + 4096][:, near[w] - a].astype(float); v[(v < 0) | (v == fill) | (v > 900)] = np.nan
    good = np.isfinite(v)
    for q in range(T): tot[:, q] += np.bincount(g[w], np.where(good[q], v[q], 0), G); seen[:, q] += np.bincount(g[w], good[q], G)
mean = np.where(seen >= .5 * size[:, None], tot / np.maximum(seen, 1), np.nan) / 900          # share of the pixels covered
years = np.arange(1984, 2026); peak = np.stack([np.where(np.isfinite(mean[:, year == y]).sum(1) >= 3, np.nanmax(mean[:, year == y], axis=1), np.nan) for y in years], 1)
area = peak * size[:, None] * .09                                                                # hectares
P = area.reshape(-1, 3, len(years)); N = size.reshape(-1, 3); use = (N[:, 0] >= LEAST) & (N[:, 2] >= LEAST)

AREAS = [("San Diego County", -99, 33.2), ("Los Angeles and Orange", 33.2, 33.95), ("Santa Monica and north", 33.95, 99)]   # as in young.py
FINE = [2, 5, 8, 11, 14, 17, 30]

def fit(o, n, it=300):
    """n = o x (a change for each stretch) x (a change for each depth band shared by all stretches), Poisson. First band is 1."""
    b = np.ones(3)
    for _ in range(it):
        a = n.sum(1) / np.maximum((o * b).sum(1), 1e-9); b = n.sum(0) / np.maximum((o * a[:, None]).sum(0), 1e-9); b = b / b[0]
    return b
def within(ids, new, old, name):
    o, n, k = parts(ids, new, old); x = fit(o, n); bs = []
    for _ in range(1000): w = rng.integers(0, len(k), len(k)); bs.append(fit(o[w], n[w], 120))
    q = np.nanpercentile(np.array(bs), [2.5, 97.5], axis=0); row = {"name": name, "stretches": len(k), "mid": r3(x[1]), "mid_ci": [r3(v) for v in q[:, 1]], "deep": r3(x[2]), "deep_ci": [r3(v) for v in q[:, 2]]}
    print(f"  {name:44s}{len(k):3d} stretches | against under 8 m in the same stretch: 8 to 14 x{x[1]:.2f} {row['mid_ci']}, over 14 x{x[2]:.2f} {row['deep_ci']}"); return row
def cover(ids):
    """Share of pixels covered at the yearly peak, by finer depth."""
    inn = np.isin(c, ids); F = len(FINE) - 1; fb = np.digitize(z[ok], FINE) - 1; tt, ss = np.zeros((F, T)), np.zeros((F, T))
    for a in range(0, len(la), 4096):
        w = np.where((near >= a) & (near < a + 4096) & inn)[0]
        if not len(w): continue
        v = d["area"][:, a:a + 4096][:, near[w] - a].astype(float); v[(v < 0) | (v > 900)] = np.nan; good = np.isfinite(v)
        for q in range(T): tt[:, q] += np.bincount(fb[w], np.where(good[q], v[q], 0), F); ss[:, q] += np.bincount(fb[w], good[q], F)
    m = tt / np.maximum(ss, 1) / 900; pk = np.stack([np.nanmax(m[:, year == y], 1) for y in years], 1); n = np.bincount(fb[inn], minlength=F)
    return [{"from": FINE[b], "to": FINE[b + 1], "pixels": int(n[b]), "before": r3(pk[b][span(2004, 2013)].mean()), "mid": r3(pk[b][span(2014, 2018)].mean()), "after": r3(pk[b][span(2019, 2025)].mean())} for b in range(F)]
def span(a, b): return (years >= a) & (years <= b)
def parts(ids, new, old):
    o, n = np.nanmean(P[ids][:, :, span(*old)], 2), np.nanmean(P[ids][:, :, span(*new)], 2); good = np.isfinite(o).all(1) & np.isfinite(n).all(1); return o[good], n[good], ids[good]
def result(ids, new, old, name):
    o, n, k = parts(ids, new, old); f = lambda i: n[i].sum(0) / o[i].sum(0); x = f(np.arange(len(k))); bs = np.array([f(rng.integers(0, len(k), len(k))) for _ in range(BOOT)]); q = lambda v: [r3(a) for a in np.percentile(v, [2.5, 97.5])]
    rr = (n[:, 2] / o[:, 2]) / (n[:, 0] / o[:, 0]); row = {"name": name, "stretches": len(k), "before_ha": [r3(v) for v in o.sum(0)], "after_ha": [r3(v) for v in n.sum(0)], "x": [r3(v) for v in x], "ci": [q(bs[:, b]) for b in range(3)], "deep_vs_shallow": r3(x[2] / x[0]), "dvs_ci": q(bs[:, 2] / bs[:, 0]), "mid_vs_shallow": r3(x[1] / x[0]), "mvs_ci": q(bs[:, 1] / bs[:, 0]), "deeper_worse": int((rr < 1).sum()), "comparable": int(np.isfinite(rr).sum())}
    print(f"  {name:44s}{len(k):3d} stretches | " + " | ".join(f"{b} {o.sum(0)[i]:.0f} -> {n.sum(0)[i]:.0f} ha x{x[i]:.2f} {row['ci'][i]}" for i, b in enumerate(BANDS)) + f" | deep/shallow {row['deep_vs_shallow']:.2f} {row['dvs_ci']} | worse in the deep at {row['deeper_worse']} of {row['comparable']}"); return row
main, isl = np.where(use & (zone == "mainland"))[0], np.where(use & (zone == "islands"))[0]
OLD = (2004, 2013); print("\nMAIN TEST"); out["main"] = result(main, (2019, 2025), OLD, "Mainland, 2019-25 against 2004-13")
print("\nsupporting checks"); s = pd.read_csv(sys.argv[5]).groupby("site")[["lat", "lon"]].mean(); km = np.hypot((t.lon[:, None] - s.lon.values) * np.cos(np.radians(t.lat))[:, None], t.lat[:, None] - s.lat.values).min(1) * 111.2
out["checks"] = {"undived": result(main[km[main] > 4], (2019, 2025), OLD, "1. Never dived (no site within 4 km)"), "dived": result(main[km[main] <= 4], (2019, 2025), OLD, "   Dived"), "mid": result(main, (2014, 2018), OLD, "2. Mainland, 2014-18"), "islands": result(isl, (2019, 2025), OLD, "3. Islands (not counted, map too coarse)")}
out["windows"] = [result(main, (a, a + 6), (a - 10, a - 1), f"4. {a}-{a + 6} against {a - 10}-{a - 1}") for a in range(1994, 2020)]
out["yearly"] = [{"year": int(y), "ha": [r3(np.nansum(P[main][:, b, i])) for b in range(3)], "share": [r3(np.nansum(P[main][:, b, i]) / (N[main][:, b][np.isfinite(P[main][:, b, i])].sum() * .09)) for b in range(3)]} for i, y in enumerate(years)]
print("\nby area, as planned"); pick = {nm: main[(t.lat[main] >= a) & (t.lat[main] < b)] for nm, a, b in AREAS}
out["areas"] = [result(m, (2019, 2025), OLD, nm) for nm, m in pick.items()]
print("\nwithin the same stretch (added afterwards)"); out["within"] = [within(m, (2019, 2025), OLD, nm) for nm, m in [("Mainland", main), *pick.items(), ("Channel Islands", isl)]] + [within(main, (2014, 2018), OLD, "Mainland, 2014-18"), within(main, (2019, 2025), (1984, 2013), "Mainland against 1984-2013")]
pv = (t.lat[main] > 33.68) & (t.lat[main] < 33.85) & (t.lon[main] < -118.2) & (t.lon[main] > -118.5); la_oc = (t.lat[main] >= 33.2) & (t.lat[main] < 33.95)
print("\nPalos Verdes, where divers have cleared urchins since 2013"); out["pv"] = {"only": result(main[pv], (2019, 2025), OLD, "Palos Verdes"), "without": result(main[la_oc & ~pv], (2019, 2025), OLD, "Los Angeles and Orange without it"), "within": within(main[la_oc & ~pv], (2019, 2025), OLD, "Los Angeles and Orange without it")}
for i in main[la_oc]: o, n, _ = parts(np.array([i]), (2019, 2025), OLD); print(f"    {t.lat[i]:.2f}, {t.lon[i]:.2f}  " + "  ".join(f"{b} {x:.1f} -> {y:.1f}" for b, x, y in zip(BANDS, o.sum(0), n.sum(0))))
out["other_baselines"] = [result(main, (2019, 2025), o, f"2019-25 against {o[0]}-{o[1]}") for o in ((1984, 1993), (1984, 2013))]
out["fine"] = {nm: cover(m) for nm, m in pick.items()}
for nm, rows in out["fine"].items(): print(nm, " | ".join(f"{r['from']}-{r['to']} m {r['before']:.1%} -> {r['after']:.1%} ({r['pixels']} px)" for r in rows))
with open(sys.argv[6], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
print(f"\nwrote {sys.argv[6]}")
