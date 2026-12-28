"""Is there a rescue window: do low stretches come back for about three years and then lock in? Tests and pass marks are in
plans/window_test.md, written before any of them was run.

The model: the log odds that a low stretch comes back in a year = calendar year + region + the stretch's own fixed leaning + (optionally) a
clock. The leaning is normal with a spread learned from the data and is averaged over, so a stretch that keeps failing is recognised as a
hard case and not as evidence of a clock.

usage: window.py CELLS.nc DIVERS.csv OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, logsumexp
from kelp_table import load, REGIONS
from low_state import states, table, at_risk, r3

warnings.simplefilter("ignore"); rng = np.random.default_rng(0); NAMES = [r[0] for r in REGIONS]; SIMS, BOOT = 4000, 300
Z, W = np.polynomial.hermite_e.hermegauss(21); W = np.log(W / W.sum())
t = load(sys.argv[1]); Y = t.years; g = at_risk(table(t)[0], "back"); st, dur, seen0 = states(t.peak); i = (g.cell.values, g.year.values - Y[0] - 1)
g["k"], g["seen0"] = dur[i], seen0[i]; g["fell"] = g.year - g.k; g = g[g.seen0].reset_index(drop=True); new = g[g.fell >= 2014]; out = {}


def design(x, years, clock=None):
    """calendar years (held toward their average), regions (the first is the yardstick), then the clock"""
    cols = [np.ones(len(x))] + [(x.year.values == y) * 1.0 for y in years] + [(x.region.values == r) * 1.0 for r in range(1, 5)]
    return np.column_stack(cols + ([clock] if clock is not None else []))
def fit(X, y, cell, held, fixed=None):
    """marginal likelihood over each stretch's own leaning; `held` marks the columns pulled toward zero (ridge, sd 1.5)"""
    u, c = np.unique(cell, return_inverse=True); n = X.shape[1]; pen = np.where(held, 1 / 1.5 ** 2, 1e-4)
    def f(v):
        b, s = v[:n], np.exp(v[n]) if fixed is None else fixed; e = (X @ b)[:, None] + s * Z; p = expit(e); ll = np.zeros((len(u), len(Z))); np.add.at(ll, c, np.where(y[:, None] == 1, -np.logaddexp(0, -e), -np.logaddexp(0, e)))
        a = ll + W; m = logsumexp(a, 1); w = np.exp(a - m[:, None])[c]; r = (y[:, None] - p) * w; gb = X.T @ r.sum(1) - pen * b; gs = (r * Z).sum() * s; val = m.sum() - .5 * (pen * b * b).sum()
        if fixed is None: val -= .5 * (v[n] / 1.5) ** 2; return -val, -np.r_[gb, gs - v[n] / 1.5 ** 2]
        return -val, -gb
    r = minimize(f, np.r_[np.zeros(n), 0.] if fixed is None else np.zeros(n), jac=True, method="L-BFGS-B", options={"maxiter": 500}); r.grad = f; return r
years = np.arange(2015, 2026); held = lambda k=0: np.r_[False, np.ones(len(years), bool), np.zeros(4 + k, bool)]
blocks = {}
def resample(x, f, n):
    ix = {b: np.where(x.block.values == b)[0] for b in np.unique(x.block)}; ks = list(ix); v = []
    for _ in range(n):
        pick = rng.integers(len(ks), size=len(ks)); q = x.iloc[np.concatenate([ix[ks[j]] for j in pick])].copy(); q["cell"] = q.cell.values + 1000 * np.concatenate([np.full(len(ix[ks[j]]), m) for m, j in enumerate(pick)])
        try: v.append(f(q))
        except Exception: v.append(np.nan)
    v = np.array(v, float); return [r3(u) for u in np.nanpercentile(v, [2.5, 97.5])], int(np.isnan(v).sum())

# ---- the raw picture
out["raw"] = []; print("RAW, share back each year by years already low")
for nm, a, b in (("Fell before 2014", 1984, 2013), ("Fell 2014-16", 2014, 2016), ("Fell since 2019", 2019, 2025)):
    q = g[g.fell.between(a, b)]; rows = [{"k": k, "n": int(len(z)), "back": int(z.y.sum()), "rate": r3(z.y.mean())} for k in range(1, 9) for z in [q[q.k == k] if k < 8 else q[q.k >= 8]] if len(z) >= 10]; out["raw"].append({"name": nm, "rows": rows}); print("  ", nm, " ".join(f"{r['k']}:{r['back']}/{r['n']}={r['rate']:.0%}" for r in rows))

# ---- 1. same years, newer wave
def matched(x):
    num = den = 0
    for _, s in x.groupby(["year", "region"]):
        l, e = s[s.k >= 4], s[s.k <= 3]
        if len(l) and len(e): num += l.y.sum() * len(e) / len(s); den += e.y.sum() * len(l) / len(s)
    return num / den if den else np.nan
w = g[(g.fell >= 2019) & (g.year >= 2023)]; ci, bad = resample(w, matched, 2000); l, e = w[w.k >= 4], w[w.k <= 3]
out["same_years"] = {"ratio": r3(matched(w)), "ci": ci, "late": [int(l.y.sum()), len(l)], "early": [int(e.y.sum()), len(e)], "by_year": [{"year": int(y), "early": [int(q[q.k <= 3].y.sum()), int((q.k <= 3).sum())], "late": [int(q[q.k >= 4].y.sum()), int((q.k >= 4).sum())]} for y, q in w.groupby("year")], "failed_draws": bad}
out["pass1"] = bool(out["same_years"]["ratio"] <= .5 and ci[1] < 1); print("\n1. SAME YEARS", out["same_years"], "PASS" if out["pass1"] else "FAIL")

# ---- 2. easy reefs leave first
def no_clock(x, label):
    early, late = x[x.k <= 3], x[x.k >= 4]; X, y, c = design(early, years), early.y.values.astype(float), early.cell.values; grid = np.array([.01, .25, .5, .75, 1, 1.25, 1.5, 2, 2.5, 3, 4]); F = [fit(X, y, c, held(), s) for s in grid]; ll = -np.array([r.fun for r in F]); wt = np.exp(ll - ll.max()); wt /= wt.sum()
    spells = late.drop_duplicates(["cell", "fell"])[["cell", "fell", "region"]]; hist = {k: v for k, v in early.groupby("cell")}; sim = np.zeros((SIMS, 2)); end = late.groupby(["cell", "fell"]).year.max(); st_known = {(a, b) for a, b in zip(late.cell, late.year)}; pick = rng.choice(len(grid), SIMS, p=wt); seen = float(late.y.mean()); bygrid = {}
    for gi in np.unique(pick):
        m = np.where(pick == gi)[0]; s = grid[gi]; b = F[gi].x; p = expit((X @ b)[:, None] + s * Z); H = X.T @ (X * (p * (1 - p)).mean(1)[:, None]) + np.diag(np.where(held(), 1 / 1.5 ** 2, 1e-4)); B = rng.multivariate_normal(b, np.linalg.inv(H), len(m)); risk, back = np.zeros(len(m)), np.zeros(len(m))
        for cell, sp in spells.groupby("cell"):
            lw = np.tile(W, (len(m), 1))
            if cell in hist: h = hist[cell]; e = (B @ design(h, years).T)[:, :, None] + s * Z; lw = lw + np.where(h.y.values[None, :, None] == 1, -np.logaddexp(0, -e), -np.logaddexp(0, e)).sum(1)
            q = np.exp(lw - logsumexp(lw, 1)[:, None]); u = Z[(q.cumsum(1) > rng.random((len(m), 1))).argmax(1)]
            for _, r in sp.iterrows():
                alive = np.ones(len(m), bool); reg = np.zeros(4)
                if r.region > 0: reg[int(r.region) - 1] = 1
                for yr in range(int(r.fell) + 4, 2026):
                    if np.isnan(t.peak[int(cell), yr - Y[0]]): break
                    x1 = np.r_[1., (years == yr) * 1., reg]; pr = expit(B @ x1 + s * u); hit = alive & (rng.random(len(m)) < pr); risk += alive; back += hit; alive &= ~hit
        sim[m, 0], sim[m, 1] = risk, back; bygrid[str(s)] = [r3(float(wt[gi])), r3(float(np.median(back / risk)))]
    v = sim[:, 1] / sim[:, 0]; lo, mid, hi = np.percentile(v, [2.5, 50, 97.5]); return {"name": label, "early_rate": r3(float(early.y.mean())), "seen": r3(seen), "n": len(late), "back": int(late.y.sum()), "middle": r3(mid), "range": [r3(lo), r3(hi)], "share_as_low": r3(float((v <= seen).mean())), "by_spread": bygrid}
out["no_clock"] = [no_clock(new, "All falls since 2014"), no_clock(g[g.fell >= 2019], "Falls since 2019")]; print("\n2. EASY REEFS LEAVE FIRST (no clock)"); [print("  ", r) for r in out["no_clock"]]
out["pass2"] = bool(all(r["seen"] < r["range"][0] for r in out["no_clock"])); print("   ", "PASS" if out["pass2"] else "FAIL")

# ---- 3. the clock
def clock(x, after=3, yrs=years, h=held): r = fit(design(x, yrs, (x.k.values > after) * 1.0), x.y.values.astype(float), x.cell.values, h(1)); return r
r = clock(new); n = len(years) + 5; ci, bad = resample(new, lambda q: np.exp(clock(q).x[n]), BOOT); newer = g[g.fell >= 2017]; r2 = clock(newer); ci2, _ = resample(newer, lambda q: np.exp(clock(q).x[n]), BOOT)
out["clock"] = {"odds": r3(float(np.exp(r.x[n]))), "ci": ci, "spread": r3(float(np.exp(r.x[-1]))), "n": len(new), "failed_draws": bad, "newer": {"odds": r3(float(np.exp(r2.x[n]))), "ci": ci2, "n": len(newer)}}; out["pass3"] = bool(out["clock"]["odds"] <= .5 and ci[1] < 1); print("\n3. THE CLOCK, odds of coming back from year four", out["clock"], "PASS" if out["pass3"] else "FAIL")

# ---- 4. deadline or fade
yy = new.y.values.astype(float); base = fit(design(new, years), yy, new.cell.values, held()).fun; out["shape"] = [{"name": f"Switch after year {a}", "after": a, "gain": r3(2 * (base - clock(new, a).fun) - 2)} for a in range(1, 9)]
fade = fit(design(new, years, np.log(new.k.values)), yy, new.cell.values, held(1)); out["fade"] = {"gain": r3(2 * (base - fade.fun) - 2), "per_doubling": r3(float(np.exp(fade.x[n] * np.log(2))))}; best = max(out["shape"], key=lambda s: s["gain"]); out["deadline"] = bool(best["after"] in (3, 4) and best["gain"] - out["fade"]["gain"] >= 2); print("\n4. SHAPE (AIC gain over no clock)", [(s["after"], s["gain"]) for s in out["shape"]], "| fade", out["fade"], "| deadline", out["deadline"])

# ---- 5. before 2014
old = g[g.year < 2014]; oy = np.arange(1985, 2014); oh = lambda k=0: np.r_[False, np.ones(len(oy), bool), np.zeros(4 + k, bool)]; ro = clock(old, 3, oy, oh); ci, _ = resample(old, lambda q: np.exp(clock(q, 3, oy, oh).x[len(oy) + 5]), BOOT); out["before_2014"] = {"odds": r3(float(np.exp(ro.x[len(oy) + 5]))), "ci": ci, "n": len(old), "early": r3(float(old[old.k <= 3].y.mean())), "late": r3(float(old[old.k >= 4].y.mean()))}; print("\n5. BEFORE 2014", out["before_2014"])

# ---- 6. divers
v = pd.read_csv(sys.argv[2], low_memory=False); v = v[v.source != "reef_check"].assign(giant_kelp=lambda x: x.giant_kelp * 100); m = v.pivot_table(index="site", columns="year", values="giant_kelp").reindex(columns=range(1999, 2026)); m = m[(m.notna().sum(1) >= 8)]; good = np.nanpercentile(m.values, 95, 1); m, good = m[good >= 2], good[good >= 2]; s, d, f = states(m.values / good[:, None]); lat = v.groupby("site").lat.mean().reindex(m.index).values
D = pd.DataFrame([(c, 1999 + j, d[c, j - 1], int(s[c, j] == 0), lat[c] >= 34.45) for c in range(len(m)) for j in range(1, s.shape[1]) if s[c, j] >= 0 and s[c, j - 1] == 1 and f[c, j - 1]], columns=["site", "year", "k", "y", "north"]); D = D[D.year - D.k >= 2014]; out["divers"] = []
for nm, q in (("All sites", D), ("South of Point Conception", D[~D.north]), ("North of it", D[D.north])): a, b = q[q.k <= 3], q[q.k >= 4]; out["divers"].append({"name": nm, "early": [int(a.y.sum()), len(a)], "late": [int(b.y.sum()), len(b)], "sites_late": int(b.site.nunique())})
print("\n6. DIVERS since 2014, returns / site-years in years 1-3 and from year 4:", out["divers"]); print("\nVERDICT", {k: out[k] for k in ("pass1", "pass2", "pass3", "deadline")})

# ---- added after seeing the results above
print("\nADDED AFTERWARDS")
def switch(x, extra=None, after=3, place=None, ci=True):
    """odds ratio for the switch with extra columns, or one-degree blocks in place of regions, in the model"""
    def f(q):
        X = design(q, years, (q.k.values > after) * 1.0); h = held(1)
        if place: bl = np.unique(x.block0); X = np.column_stack([X] + [(q.block0.values == b) * 1.0 for b in bl]); h = np.r_[h, np.ones(len(bl), bool)]
        for c in extra or []: X = np.column_stack([X, (q[c] - x[c].mean()) / x[c].std()]); h = np.r_[h, False]
        return float(np.exp(fit(X, q.y.values.astype(float), q.cell.values, h).x[n]))
    return {"odds": r3(f(x)), "ci": resample(x, f, 150)[0] if ci else None, "n": len(x), "late": [int(x[x.k > after].y.sum()), int((x.k > after).sum())]}
new = new.assign(block0=new.block, bare=np.log(new.peak_before + .005), near=np.log(new.neighbours_canopy.fillna(new.neighbours_canopy.median()) + .02), past=new.low_before); wave2 = new[new.fell >= 2019]
out["controls"] = []
for nm, x, kw in (("Compared within 1 degree blocks", new, {"place": True}), ("Equally bare the year before", new, {"extra": ["bare"]}), ("Equally bare, same canopy nearby", new, {"extra": ["bare", "near"]}), ("Same temperature too", new, {"extra": ["bare", "near", "temp_vs_normal", "temp_vs_normal_prior"]}), ("First fall since 2014 only", new[new.fell == new.groupby("cell").fell.transform("min")], {}), ("Falls since 2019, equally bare", wave2, {"extra": ["bare"]})): out["controls"].append({"name": nm, **switch(x, **kw)}); print("  ", out["controls"][-1])
print("   how bare: last year's canopy, share of a good year, by years low:", new.groupby(new.k.clip(upper=6)).peak_before.median().round(4).to_dict()); out["bare_bins"] = []
for lo, hi, nm in ((-1, .0005, "No canopy at all"), (.0005, .02, "Under 2%"), (.02, .1, "2 to 10%"), (.1, .25, "10 to 25%")):
    for lab, x in (("all", new), ("since 2019", wave2)): q = x[(x.peak_before > lo) & (x.peak_before <= hi)]; e, l = q[q.k <= 3], q[q.k >= 4]; out["bare_bins"].append({"name": nm, "wave": lab, "early": [int(e.y.sum()), len(e)], "late": [int(l.y.sum()), len(l)]}); print("     ", nm, lab, f"years 1-3 {e.y.sum()}/{len(e)}={e.y.mean():.0%}, year 4+ {l.y.sum()}/{len(l)}={l.y.mean():.0%}")
out["regions"] = [{"region": m_, "early": [int(q[q.k <= 3].y.sum()), int((q.k <= 3).sum())], "late": [int(q[q.k >= 4].y.sum()), int((q.k >= 4).sum())]} for r_, m_ in enumerate(NAMES) for q in [new[new.region == r_]]]; print("   by region", out["regions"])
print("   year fell x calendar year, returns/at risk"); print(new.groupby(["fell", "year"]).y.agg(lambda z: f"{int(z.sum())}/{len(z)}").unstack().fillna("").to_string())
out["old_waves"] = []
for a_ in range(1985, 2008): q = g[g.fell.between(a_, a_ + 2) & (g.k <= 10)]; e, l = q[q.k <= 3], q[q.k >= 4]; out["old_waves"].append({"from": a_, "early": r3(e.y.mean()), "late": r3(l.y.mean()), "n": [len(e), len(l)], "ratio": r3(l.y.mean() / e.y.mean())})
print("   every 3-year wave of falls before 2014, year 4-10 over years 1-3:", [(o["from"], o["ratio"], o["n"][1]) for o in out["old_waves"]]); now = {}
for nm, a_, b_ in (("2014-16", 2014, 2016), ("2019-21", 2019, 2021)): q = g[g.fell.between(a_, b_)]; now[nm] = r3(q[q.k.between(4, 10)].y.mean() / q[q.k <= 3].y.mean())
out["new_waves"] = now; print("   the two new waves:", now)
# deadline or fade in the newer wave alone
y2 = wave2.y.values.astype(float); b0 = fit(design(wave2, years), y2, wave2.cell.values, held()).fun; out["shape_newer"] = {"switch": [r3(2 * (b0 - clock(wave2, a_).fun) - 2) for a_ in range(1, 6)], "fade": r3(2 * (b0 - fit(design(wave2, years, np.log(wave2.k.values)), y2, wave2.cell.values, held(1)).fun) - 2)}; print("   newer wave alone, AIC gain of a switch after year 1..5 and of a fade:", out["shape_newer"])
# other ways of drawing the lines
d0 = {}; out["lines"] = []
for lo_, up_, su in ((.05, .20, False), (.15, .35, False), (.10, .25, True), (.05, .05, False)):
    gg = at_risk(table(t, lo_, up_, su)[0], "back"); s_, u_, f_ = states(t.peak, lo_, up_, su); j = (gg.cell.values, gg.year.values - Y[0] - 1); gg["k"], gg["seen0"] = u_[j], f_[j]; gg["fell"] = gg.year - gg.k; gg = gg[gg.seen0 & (gg.fell >= 2014)].reset_index(drop=True); b_ = fit(design(gg, years), gg.y.values.astype(float), gg.cell.values, held()).fun; sh = [r3(2 * (b_ - clock(gg, a_).fun) - 2) for a_ in range(1, 7)]; fd = r3(2 * (b_ - fit(design(gg, years, np.log(gg.k.values)), gg.y.values.astype(float), gg.cell.values, held(1)).fun) - 2); z = gg[gg.fell >= 2019]
    out["lines"].append({"low": lo_, "up": up_, "sustain": su, "odds": r3(float(np.exp(clock(gg).x[n]))), "by_year": [r3(float(gg[gg.k == k_].y.mean())) for k_ in range(1, 7)], "best": 1 + int(np.argmax(sh)), "gain": sh, "fade": fd, "newer": [r3(float(z[z.k <= 3].y.mean())), r3(float(z[z.k >= 4].y.mean()))]}); print("  ", out["lines"][-1])
d4 = D.groupby(D.k.clip(upper=6)).y.agg(["sum", "size"]); print("   divers by years low:", {int(k_): f"{int(r_['sum'])}/{int(r_['size'])}" for k_, r_ in d4.iterrows()})

# ---- the hardest version of "easy reefs leave first": any mix of kinds of reef, including ones that can never come back
NODE = np.r_[-12, np.arange(-5, 4.1, .75)]
def mix(X, y, group, held, start=None):
    """as fit(), but the leaning can follow any distribution at all: free weights on a grid of chances"""
    u, c = np.unique(group, return_inverse=True); n = X.shape[1]; K = len(NODE); pen = np.where(held, 1 / 1.5 ** 2, 1e-2); pen[0] = 1e6
    def f(v):
        b, q = v[:n], v[n:]; lw = q - logsumexp(q); e = (X @ b)[:, None] + NODE; p = expit(e); ll = np.zeros((len(u), K)); np.add.at(ll, c, np.where(y[:, None] == 1, -np.logaddexp(0, -e), -np.logaddexp(0, e)))
        a = ll + lw; m = logsumexp(a, 1); w = np.exp(a - m[:, None]); r = (y[:, None] - p) * w[c]; return -(m.sum() - .5 * (pen * b * b).sum() - .0005 * (q * q).sum()), -np.r_[X.T @ r.sum(1) - pen * b, w.sum(0) - len(u) * np.exp(lw) - .001 * q]
    best = None
    for v0 in ([start] if start is not None else [np.zeros(n + K), np.r_[np.zeros(n), -.1 * (NODE + 1) ** 2 / 2], np.r_[np.zeros(n), np.where((NODE < -10) | (abs(NODE) < 1), 1., -2.)]]):
        r = minimize(f, v0, jac=True, method="L-BFGS-B", options={"maxiter": 800}); best = r if best is None or r.fun < best.fun else best
    return best
def two_kinds(x, unit, label, runs=200):
    """odds for a clock once any mix of kinds is allowed, and the rates the mix gives with no clock, each year judged on what was known before it"""
    grp = lambda q: q.cell.values if unit == "stretch" else q.cell.values * 10000 + q.fell.values
    y, group = x.y.values.astype(float), grp(x); X0, X1 = design(x, years), design(x, years, (x.k.values > 3) * 1.0); f0, f1 = mix(X0, y, group, held()), mix(X1, y, group, held(1)); nn = X0.shape[1]; w = np.exp(f0.x[nn:] - logsumexp(f0.x[nn:]))
    u, c = np.unique(group, return_inverse=True); lp = np.tile(np.log(w), (len(u), 1)); pr = np.zeros(len(x)); e = (X0 @ f0.x[:nn])[:, None] + NODE
    for i_ in np.argsort(x.year.values, kind="stable"): pr[i_] = (np.exp(lp[c[i_]] - logsumexp(lp[c[i_]])) * expit(e[i_])).sum(); lp[c[i_]] += -np.logaddexp(0, -e[i_]) if y[i_] else -np.logaddexp(0, e[i_])
    ci, bad = resample(x, lambda q: np.exp(mix(design(q, years, (q.k.values > 3) * 1.0), q.y.values.astype(float), grp(q), held(1), f1.x).x[nn]), runs); k = np.minimum(x.k.values, 8); ks = [j for j in range(1, 9) if (k == j).any()]
    return {"name": label, "unit": unit, "never": r3(float(w[NODE < -4].sum())), "odds": r3(float(np.exp(f1.x[nn]))), "ci": ci, "failed_draws": bad, "gain": r3(2 * (f0.fun - f1.fun)), "seen": [r3(float(y[k == j].mean())) for j in ks], "no_clock": [r3(float(pr[k == j].mean())) for j in ks], "late": [r3(float(y[k > 3].mean())), r3(float(pr[k > 3].mean()))]}
print("\nANY MIX OF KINDS OF REEF"); out["kinds"] = [two_kinds(x, unit, nm) for nm, x in (("All falls since 2014", new), ("Falls since 2019", wave2)) for unit in ("stretch", "fall")]
for r in out["kinds"]: print("  ", r)
out["pass2b"] = bool(all(r["ci"][1] < 1 for r in out["kinds"])); print("   2b", "PASS" if out["pass2b"] else "FAIL")
q = new.assign(late=new.k >= 4).groupby(["year", "late"]).y.agg(["sum", "size"]).unstack(fill_value=0); out["each_year"] = [{"year": int(yr), "early": [int(r[("sum", False)]), int(r[("size", False)])], "late": [int(r[("sum", True)]), int(r[("size", True)])]} for yr, r in q.iterrows() if r[("size", True)] > 0]; print("   each year:", out["each_year"])
with open(sys.argv[3], "w") as fh: json.dump(out, fh, separators=(",", ":"), default=lambda o: o.item())
