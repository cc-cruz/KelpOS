"""Did stuck reefs run out of time, or were they different from the start? Pass marks are in plans/stuck_reefs_test.md.

usage: stuck.py DIVERS.csv REEF.csv PLANTS.csv OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import rankdata
from low_state import states, r3

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); out = {}; Q = [100 * .05 / 6, 100 - 100 * .05 / 6]; YEARS = np.arange(1999, 2026)
v = pd.read_csv(sys.argv[1], low_memory=False); v = v[v.source == "statewide"]; r = pd.read_csv(sys.argv[2]); p = pd.read_csv(sys.argv[3])
v = v.merge(r[["campus", "site", "year", "bare_rock", "crusts", "sand", "understory_100m2", "coralline_turf", "turf", "red_algae"]], on=["campus", "site", "year"], how="left").merge(p[["campus", "site", "year", "young"]], on=["campus", "site", "year"], how="left")
v["kelp"] = v.giant_kelp * 100; v["U"] = np.log(v.urchins + .1); v["B"] = (v.bare_rock + v.crusts) / (1 - v["sand"]).clip(lower=.05); v["L"] = np.log(v.understory_100m2 + 1); v["Y"] = np.log(v.young + .5)
MEAS = {"U": "Urchins", "B": "Bare ground", "L": "Low kelps"}
w = {k: v.pivot_table(index="site", columns="year", values=k).reindex(columns=YEARS) for k in ("kelp", "U", "B", "L", "Y")}; lat = v.groupby("site").lat.mean()
keep = w["kelp"].index[w["kelp"].notna().sum(1) >= 8]; good = pd.Series(np.nanpercentile(w["kelp"].loc[keep], 95, 1), keep); keep = keep[good >= 2]; good = good[keep]; w = {k: a.reindex(keep) for k, a in w.items()}; lat = lat[keep]; north = (lat >= 34.45).values; block = np.floor(lat.values * 2)
st, dur, seen = states(w["kelp"].values / good.values[:, None]); F = []
for c in range(len(keep)):
    for j in range(1, len(YEARS)):
        if st[c, j] == 1 and dur[c, j] == 1 and seen[c, j] and YEARS[j] >= 2014:
            n = 1
            while j + n < len(YEARS) and st[c, j + n] == 1: n += 1
            kind = 1 if n >= 4 else 0 if j + n < len(YEARS) and st[c, j + n] == 0 else -1; F.append({"c": c, "site": keep[c], "fell": int(YEARS[j]), "n": n, "kind": kind, "north": int(north[c]), "block": block[c], "left": w["kelp"].values[c, j] / good.values[c], **{k: w[k].values[c, j] for k in "UBLY"}, **{k + "0": w[k].values[c, j - 1] for k in "UBLY"}})
F = pd.DataFrame(F); K = F[F.kind >= 0].reset_index(drop=True); out["falls"] = {"stuck": int((K.kind == 1).sum()), "back": int((K.kind == 0).sum()), "sites": len(keep)}; print(out["falls"])

# ---- A. worse while it stays low?
lab = np.full(st.shape, "other", object)
for f in F[F.kind == 1].itertuples():
    for k in range(1, f.n + 1): lab[f.c, f.fell - YEARS[0] + k - 1] = "first" if k == 1 else "two_three" if k <= 3 else "late"
T = pd.DataFrame({"c": np.repeat(np.arange(len(keep)), len(YEARS)), "year": np.tile(YEARS, len(keep)), "lab": lab.ravel(), "st": st.ravel(), **{k: w[k].values.ravel() for k in "UBLY"}}); T["north"], T["block"] = north[T.c], block[T.c]; T = T[(T.st >= 0) & (T.year >= 2008)]; stuck_sites = set(F[F.kind == 1].c)
def worse(q, k, control=True):
    """site averages and region-by-year averages removed; years four and later minus the first low year"""
    q = q[np.isfinite(q[k])]
    if not control: a = q[q.lab.isin(["first", "late"])].groupby(["id", "lab"])[k].mean().unstack(); return float((a["late"] - a["first"]).mean())
    s, i = np.unique(q.id, return_inverse=True); g, h = np.unique(q.year * 10 + q.north, return_inverse=True); X = np.zeros((len(q), len(s) + len(g) + 3)); a = np.arange(len(q)); X[a, i] = 1; X[a, len(s) + h] = 1
    for m, nm in enumerate(("first", "two_three", "late")): X[:, -3 + m] = q.lab == nm
    b = np.linalg.lstsq(X.T @ X + 1e-6 * np.eye(X.shape[1]), X.T @ q[k].values, rcond=None)[0]; return np.array([b[-1] - b[-3], b[-2] - b[-3], b[-3]])
def boot(q, f, n=1000):
    ix = {b: np.where(q.block.values == b)[0] for b in np.unique(q.block)}; ks = list(ix); V = []
    for _ in range(n):
        pk = rng.integers(len(ks), size=len(ks)); z = q.iloc[np.concatenate([ix[ks[i]] for i in pk])].copy(); z["id"] = z.c.values + 1000 * np.concatenate([np.full(len(ix[ks[i]]), m) for m, i in enumerate(pk)]); V.append(f(z))
    return np.array(V, float)
T["id"] = T.c; out["worse"] = []; print("\nA. WORSE WHILE IT STAYS LOW? years four and later against the first low year, 98.3% intervals")
def show(k, x): return x if k == "B" else float(np.exp(x))
for k, nm in MEAS.items():
    for reg, q in (("All", T), ("South", T[~T.north]), ("North", T[T.north])):
        e = worse(q, k); B = boot(q, lambda z: worse(z, k), 1000 if reg == "All" else 400)[:, 0]; lo, hi = np.nanpercentile(B, Q); sd = np.nanstd(B); x = {"measure": nm, "where": reg, "change": r3(show(k, e[0])), "ci": [r3(show(k, lo)), r3(show(k, hi))], "raw": r3(show(k, worse(q, k, False))), "at_fall": r3(show(k, e[2])), "could_see": r3(show(k, 2.394 * sd + .84 * sd)), "n": int((q.lab == "late").sum())}; out["worse"].append(x); print("  ", x)
mark = {"Urchins": 2, "Bare ground": .1, "Low kelps": 2}; none = {"Urchins": 1, "Bare ground": 0, "Low kelps": 1}; out["A"] = [x["measure"] for x in out["worse"] if x["where"] == "All" and x["change"] >= mark[x["measure"]] and x["ci"][0] > none[x["measure"]]]; print("   clock supported by:", out["A"] or "none")

# ---- B. different from the start?
def auc(x, y, g):
    """chance that the stuck reef of a same-region pair has the higher value"""
    num = den = 0
    for z in np.unique(g): m = (g == z) & np.isfinite(x); a, b = x[m & (y == 1)], x[m & (y == 0)]; rk = rankdata(np.r_[a, b]); num += rk[:len(a)].sum() - len(a) * (len(a) + 1) / 2; den += len(a) * len(b)
    return num / den
def perm(x, y, g, n=10000):
    s = auc(x, y, g); hit = 0
    for _ in range(n):
        z = y.copy()
        for u in np.unique(g): m = np.where(g == u)[0]; z[m] = z[rng.permutation(m)]
        hit += abs(auc(x, z, g) - .5) >= abs(s - .5) - 1e-12
    return s, (hit + 1) / (n + 1)
y, g = K.kind.values, K.north.values; out["start"] = []; print("\nB. DIFFERENT FROM THE START? chance the stuck reef of a same-region pair is higher")
for nm, k in (("Kelp left in the fall year", "left"), ("Urchins", "U"), ("Bare ground", "B"), ("Low kelps", "L"), ("Urchins, year before", "U0"), ("Bare ground, year before", "B0"), ("Low kelps, year before", "L0"), ("Young kelp, fall year", "Y")):
    s, pv = perm(K[k].values.astype(float), y, g); med = {f"{a}_{b}": r3(show("B" if k in ("B", "B0", "left") else "U", float(np.nanmedian(K[k][(K.north == i) & (K.kind == j)])))) for a, i in (("south", 0), ("north", 1)) for b, j in (("stuck", 1), ("back", 0))}; B = boot(K.assign(c=K.c), lambda z: auc(z[k].values.astype(float), z.kind.values, z.north.values), 1000); x = {"measure": nm, "pick": r3(s), "ci": [r3(u) for u in np.nanpercentile(B, Q)], "p": r3(pv), "south": r3(auc(K[k].values[g == 0].astype(float), y[g == 0], g[g == 0])), "north": r3(auc(K[k].values[g == 1].astype(float), y[g == 1], g[g == 1])), **med}; out["start"].append(x); print("  ", x)
left = abs(out["start"][0]["pick"] - .5); out["B"] = [x["measure"] for x in out["start"][1:4] if abs(x["pick"] - .5) >= .2 and x["p"] < .017 and abs(x["pick"] - .5) > left]; print("   two kinds supported by:", out["B"] or "none")
null = [auc(rng.normal(size=len(y)), y, g) for _ in range(4000)]; out["could_see"] = r3(.5 + (2.394 + .84) * float(np.std(null))); print("   smallest pick rate we had a fair chance of seeing:", out["could_see"]); print("\nVERDICT  A:", out["A"], " B:", out["B"])
with open(sys.argv[4], "w") as fh: json.dump(out, fh, separators=(",", ":"), default=lambda o: o.item())
