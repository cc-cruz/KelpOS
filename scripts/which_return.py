"""Which fallen reefs will come back? Rank the stretches that are low at the end of a year by their chance of returning, using nothing later.
Pass marks are in plans/which_return_test.md.

usage: which_return.py pick  CELLS.nc PICK.json             compare models on origins up to 2013; everything after 2019 is cut off
       which_return.py score CELLS.nc PICK.json OUT.json    score the winner on 2020-25
       which_return.py forecast CELLS.nc CALLS.csv OUT.json dated predictions for the stretches low at the end of 2025
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from kelp_table import load, REGIONS
from low_state import states, r3, UP

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); NAMES = [r[0] for r in REGIONS]
t = load(sys.argv[2]); Y0 = int(t.years[0])
if sys.argv[1] == "pick": q = t.year <= 2019; t.year, t.quarter, t.train_t = t.year[q], t.quarter[q], t.train_t[q]; t.z, t.anom, t.sst = t.z[:, q], t.anom[:, q], t.sst[:, q]; t.peak = t.peak[:, t.years <= 2019]; t.years = t.years[t.years <= 2019]
C, N = t.peak.shape; st, dur, seen = states(t.peak); km = np.hypot((t.lon[:, None] - t.lon[None]) * np.cos(np.radians(t.lat))[:, None], t.lat[:, None] - t.lat[None]) * 111.2
near = ((km < 25) & (km > 0)) * t.npx[None]; summer = t.sst[:, t.train_t & (t.quarter == 3)].mean(1); cool = summer - np.polyval(np.polyfit(t.lat, summer, 3), t.lat); P0 = np.where(np.isfinite(t.peak), t.peak, 0); has = np.isfinite(t.peak)
SHORT = ["log_k", "log_peak", "low_share", "near_canopy", "r1", "r2", "r3", "r4"]
LONG = SHORT + ["last_quarter", "best_in_spell", "mean5", "returns", "past_spell", "near_low", "region_canopy", "log_ha", "lat", "summer", "cool", "temp1", "temp2"]


def clues(o):
    """what is known at the end of year o about every stretch that is low then"""
    j = o - Y0; c = np.where(st[:, j] == 1)[0]; k = dur[c, j]; s = st[:, :j + 1]; y1, y2 = t.year == o, t.year == o - 1; low = s == 1
    ends = [((s[i, :-1] == 1) & (s[i, 1:] == 0)).sum() for i in c]; spell = [dur[i, :j][(s[i, :-1] == 1) & (s[i, 1:] == 0)].mean() if e else np.nan for i, e in zip(c, ends)]; nw = near[c]; nl = lambda v, m: (nw * m[None]) @ np.where(m, v, 0) / np.maximum((nw * m[None]).sum(1), 1e-9)
    z4 = t.z[:, y1 & (t.quarter == 4)][:, 0]; rc = np.array([np.nanmean(t.peak[t.region == r, j]) for r in range(5)])
    d = pd.DataFrame({"cell": c, "origin": o, "k": k, "region": t.region[c], "block": np.floor(t.lat[c]), "log_k": np.log(k), "peak": t.peak[c, j], "log_peak": np.log(t.peak[c, j] + .005), "low_share": low[c].sum(1) / np.maximum((s[c] >= 0).sum(1), 1), "near_canopy": nl(t.peak[:, j], has[:, j]),
        "last_quarter": np.log(z4[c] + .005), "best_in_spell": [np.log(np.nanmax(t.peak[i, j - n + 1:j + 1]) + .005) for i, n in zip(c, k)], "mean5": [np.nanmean(t.peak[i, max(0, j - 4):j + 1]) for i in c], "returns": ends, "past_spell": spell, "near_low": nl((st[:, j] == 1) * 1.0, st[:, j] >= 0), "region_canopy": rc[t.region[c]],
        "log_ha": np.log(t.npx[c] * .09), "lat": t.lat[c], "summer": summer[c], "cool": cool[c], "temp1": t.anom[c][:, y1].mean(1), "temp2": t.anom[c][:, y2].mean(1), **{f"r{r}": (t.region[c] == r) * 1.0 for r in range(1, 5)}}); return d
def outcome(d, h):
    """did canopy pass the line at least once in the next h years; unknown unless most of those years were seen"""
    j = d.origin.values - Y0; f = np.array([t.peak[c, a + 1:a + h + 1] for c, a in zip(d.cell, j)]); back = np.nanmax(np.where(np.isfinite(f), f, -1), 1) >= UP; return np.where(back | (np.isfinite(f).sum(1) >= h * 2 / 3), back * 1.0, np.nan)
ALL = {o: clues(o) for o in range(1988, min(int(t.years[-1]), 2025) + 1)}
def prep(x, ref, cols): m = ref[cols].median(); r = ref[cols].fillna(m); return ((x[cols].fillna(m) - r.mean()) / r.std().replace(0, 1)).clip(-4, 4).values
def learn(kind, cols, now, h):
    """train on outcomes known by the end of year `now`, then return a scorer"""
    if kind == "yearly":
        T = pd.concat([ALL[o] for o in range(1988, now)]); y = outcome(T, 1); T, y = T[np.isfinite(y)], y[np.isfinite(y)]; m = LogisticRegression(C=.3, max_iter=3000).fit(prep(T, T, cols), y)
        def f(x):
            stay = np.ones(len(x))
            for a in range(h): stay *= 1 - m.predict_proba(prep(x.assign(log_k=np.log(x.k + a)), T, cols))[:, 1]
            return 1 - stay
        return f
    T = pd.concat([ALL[o] for o in range(1988, now - h + 1)]); y = outcome(T, h); T, y = T[np.isfinite(y)], y[np.isfinite(y)]
    if kind == "line": m = LogisticRegression(C=.3, max_iter=3000).fit(prep(T, T, cols), y); return lambda x: m.predict_proba(prep(x, T, cols))[:, 1]
    ms = [HistGradientBoostingClassifier(max_iter=120, learning_rate=.05, max_leaf_nodes=8, min_samples_leaf=30, l2_regularization=5, random_state=s, max_features=.5).fit(T[cols], y) for s in range(5)]; return lambda x: np.mean([m.predict_proba(x[cols])[:, 1] for m in ms], 0)
def auc(s, y): r = rankdata(s); n = y.sum(); return float((r[y == 1].sum() - n * (n + 1) / 2) / (n * (len(y) - n))) if 0 < n < len(y) else np.nan
def guesses(d, now):
    """simple guesses, each higher when a return is likelier; rates use only years up to `now`"""
    T = pd.concat([ALL[o] for o in range(1988, now)]); T["y"] = outcome(T, 1); T = T[np.isfinite(T.y)]; b = lambda x: np.where(x.k == 1, 0, np.where(x.k <= 3, 1, 2)); g = T.groupby("region").y.agg(["sum", "size"]); rr = (g["sum"] + 5 * T.y.mean()) / (g["size"] + 5); T["b"] = b(T); h = T.groupby(["region", "b"]).y.agg(["sum", "size"]); n = T[T.origin >= now - 5].groupby("region").y.agg(["sum", "size"]); rn = (n["sum"] + 5 * T.y.mean()) / (n["size"] + 5)
    cell = lambda r, q: (h["sum"].get((r, q), 0) + 5 * rr.get(r, T.y.mean())) / (h["size"].get((r, q), 0) + 5)
    return {"Years low": -d.k.values.astype(float), "Canopy last year": d.peak.values, "Region": d.region.map(rr).fillna(T.y.mean()).values, "Region, last five years": d.region.map(rn).fillna(T.y.mean()).values, "Region and years low": np.array([cell(r, q) for r, q in zip(d.region, b(d))]), "Share of past not low": -d.low_share.values}

KINDS = [(k, n) for k in ("line", "trees", "yearly") for n in ("short", "long")]; SETS = {"short": SHORT, "long": LONG}
if sys.argv[1] == "pick":
    R = []
    for now in range(1999, 2014):
        d = ALL[now]; y = outcome(d, 6); ok = np.isfinite(y); row = {"origin": now, "n": int(ok.sum()), "back": int(np.nansum(y))}
        for k, n in KINDS: row[f"{k}/{n}"] = auc(learn(k, SETS[n], now, 6)(d)[ok], y[ok])
        for nm, g in guesses(d, now).items(): row[nm] = auc(g[ok], y[ok])
        R.append(row)
    R = pd.DataFrame(R); print(R.round(2).to_string(index=False)); m = R.drop(columns=["origin", "n", "back"]).mean().sort_values(ascending=False); print("\naverage ranking score\n", m.round(3).to_string()); best = m[[f"{k}/{n}" for k, n in KINDS]].idxmax(); print("\nWINNER", best, "| last year in memory:", int(t.years[-1]))
    with open(sys.argv[3], "w") as f: json.dump({"winner": best, "scores": {k: r3(v) for k, v in m.items()}, "origins": [1999, 2013]}, f)
    sys.exit()

if sys.argv[1] == "forecast":
    # dated predictions from the end of 2025 with the model that looked best in hindsight; 2026 so far is used only to set aside reefs already back
    d = ALL[2025]; t19 = ALL[2019]; y19 = outcome(t19, 6); s19 = learn("yearly", LONG, 2019, 6)(t19); d["chance_2028"], d["chance_2031"] = learn("yearly", LONG, 2025, 3)(d), learn("yearly", LONG, 2025, 6)(d); z26 = t.z[:, t.year == 2026]; d["best_2026"] = np.nanmax(np.where(np.isfinite(z26), z26, -1), 1)[d.cell]; d["already_back"] = d.best_2026 >= UP
    live = d[~d.already_back].copy(); live["rank"] = live.chance_2028.rank(ascending=False, method="first").astype(int); q = len(live) / 4; live["group"] = np.where(live["rank"] <= q, "likeliest quarter", np.where(live["rank"] > 3 * q, "least likely quarter", "middle half")); live["guess_share_of_past_healthy"] = 1 - live.low_share; live["guess_canopy_2025"] = live.peak; live["region_name"] = [NAMES[r] for r in live.region]; live["lon"] = t.lon[live.cell]
    live.sort_values("rank")[["rank", "group", "lat", "lon", "region_name", "k", "chance_2028", "chance_2031", "guess_share_of_past_healthy", "guess_canopy_2025"]].rename(columns={"region_name": "region", "k": "years_low"}).round(4).to_csv(sys.argv[3], index=False)
    ok = np.isfinite(y19); o = {"low_end_2025": len(d), "already_back_2026": int(d.already_back.sum()), "called": len(live), "by_region": {r: {"called": int((live.region_name == r).sum()), "likeliest": int(((live.region_name == r) & (live.group == "likeliest quarter")).sum()), "least": int(((live.region_name == r) & (live.group == "least likely quarter")).sum())} for r in NAMES}, "groups": {g: {"n": len(x), "chance_2028": r3(x.chance_2028.mean()), "chance_2031": r3(x.chance_2031.mean()), "years_low": float(x.k.median()), "down_3_or_less": int((x.k <= 3).sum())} for g, x in live.groupby("group")}, "in_2019_it_said": r3(s19[ok].mean()), "in_2019_saw": r3(y19[ok].mean()), "agrees_with_guess": r3(float(np.corrcoef(rankdata(live.chance_2028), rankdata(1 - live.low_share))[0, 1])), "total_tracked": C}
    qs = np.argsort(-s19[ok]); m = len(qs) // 4; o["in_2019_quarters"] = {"likeliest": [int(y19[ok][qs[:m]].sum()), m], "least": [int(y19[ok][qs[-m:]].sum()), m]}; print(json.dumps(o, indent=1)); json.dump(o, open(sys.argv[4], "w")); sys.exit()
pick = json.load(open(sys.argv[3])); kind, n = pick["winner"].split("/"); out = {"pick": pick}
def boot(d, f, B=2000):
    ix = {b: np.where(d.block.values == b)[0] for b in np.unique(d.block)}; ks = list(ix); v = [f(np.concatenate([ix[ks[i]] for i in rng.integers(len(ks), size=len(ks))])) for _ in range(B)]; return [r3(u) for u in np.nanpercentile(v, [2.5, 97.5])]
def contest(now, h, label):
    d = ALL[now]; y = outcome(d, h); ok = np.isfinite(y); s = learn(kind, SETS[n], now, h)(d); G = guesses(d, now); res = {"name": label, "origin": now, "ahead": h}
    for grp, m in (("all", ok), ("fresh", ok & (d.k.values <= 3)), ("old", ok & (d.k.values > 3))):
        x, yy, ss = d[m], y[m], s[m]; gs = {k: auc(v[m], yy) for k, v in G.items()}; b = max(gs, key=lambda k: gs[k]); bb = G[b][m]; a = auc(ss, yy); q = max(1, round(len(yy) / 4)); lst = lambda v: int((yy[np.argsort(v, kind="stable")[:q]] == 0).sum())
        res[grp] = {"n": len(yy), "back": int(yy.sum()), "model": r3(a), "ci": boot(x, lambda i: auc(ss[i], yy[i])), "guesses": {k: r3(v) for k, v in gs.items()}, "best": b, "gap": r3(a - gs[b]), "gap_ci": boot(x, lambda i: auc(ss[i], yy[i]) - auc(bb[i], yy[i])), "list": q, "stayed_model": lst(ss), "stayed_guess": lst(bb)}
    return res, d, y, s, G
main, d, y, s, G = contest(2019, 6, "From 2019 to 2025"); out["main"] = main
for g in ("all", "fresh", "old"): print(g, main[g])
out["pass1"] = bool(main["all"]["gap"] >= .05 and main["all"]["gap_ci"][0] > 0); out["pass2"] = bool(main["fresh"]["model"] >= .7 and main["fresh"]["ci"][0] > .5 and main["fresh"]["gap"] > 0)
out["later"] = [contest(o, 3, f"From {o} to {o + 3}")[0] for o in (2020, 2021, 2022)]
for r in out["later"]: print(r["name"], {g: {k: r[g][k] for k in ("n", "back", "model", "best", "gap", "gap_ci")} for g in ("all", "fresh")})
out["lucky"] = bool(sum(r["all"]["gap"] < 0 for r in out["later"]) >= 2); out["pass"] = bool(out["pass1"] and out["pass2"] and not out["lucky"]); print("\nVERDICT", {k: out[k] for k in ("pass1", "pass2", "lucky", "pass")})
# ---- added after scoring, to explain the result and not to rescue it
ok = np.isfinite(y); fr = ok & (d.k.values <= 3); out["hindsight"] = [{"name": f"{k}/{m}", "all": r3(auc(v[ok], y[ok])), "fresh": r3(auc(v[fr], y[fr]))} for k, m in KINDS for v in [learn(k, SETS[m], 2019, 6)(d)]]; print("\nall six candidates on 2020-25:", out["hindsight"])
T = pd.concat([ALL[o] for o in range(1988, 2014)]); yy = outcome(T, 6); kk = np.where(T.k == 1, "1", np.where(T.k <= 3, "2-3", "4+")); k9 = np.where(d.k == 1, "1", np.where(d.k <= 3, "2-3", "4+")); out["shift"] = {"learned_back": r3(float(np.nanmean(yy))), "test_back": r3(float(np.nanmean(y))), "learned": {b: r3(float(np.nanmean(yy[kk == b]))) for b in ("1", "2-3", "4+")}, "test": {b: r3(float(np.nanmean(y[k9 == b]))) for b in ("1", "2-3", "4+")}, "model_said": {b: r3(float(s[k9 == b].mean())) for b in ("1", "2-3", "4+")}}; print("back within six years, in training and in the test:", out["shift"])
print("sanity, the winner on its own training years:", r3(auc(learn(kind, SETS[n], 2019, 6)(T[np.isfinite(yy)]), yy[np.isfinite(yy)]))); w19 = ALL[2019].assign(y=y, s=s); print(w19.groupby("region").agg(n=("y", "size"), back=("y", "mean"), model=("s", "mean")).round(2).to_string())
out["calls"] = [{"cell": int(c), "lat": r3(a), "region": NAMES[r], "k": int(k), "chance": r3(v), "back": None if np.isnan(w) else int(w)} for c, a, r, k, v, w in zip(d.cell, d.lat, d.region, d.k, s, y)]
with open(sys.argv[4], "w") as f: json.dump(out, f, separators=(",", ":"))
