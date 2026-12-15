"""Why stretches stay low: what sends a stretch of coast into a low state, and what brings it back.

Each stretch is in one of two states each year. It goes LOW when its yearly peak canopy drops under LOW (10% of its
good year) and comes back UP only when the peak reaches UP (25%), so a stretch hovering near one line does not flip
every year. A year with no usable peak is unknown and breaks the run. The last calendar year is left out of the
analysis when its final quarter is not in yet, because its peak would be biased low.

The script measures
  1. the yearly rate of going low and of coming back, by era and region,
  2. how long low spells last, by when they began,
  3. whether the chance of coming back falls the longer a stretch has been low,
  4. whether a rule fitted on years before 2014 accounts for what happened after, given the conditions that really
     occurred (temperature, canopy around the stretch, its own history, the place), and what goes with each move,
  5. whether the answers survive other ways of drawing the lines.

usage: low_state.py CELLS.nc OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
from kelp_table import load, REGIONS, SPLIT

warnings.simplefilter("ignore", RuntimeWarning)
LOW, UP, NEAR_KM, BOOT = 0.10, 0.25, 25, 300
TEMP = ["temp_vs_normal", "warmest_quarter", "coolest_quarter", "heatwave_days", "spring_vs_normal", "temp_vs_normal_prior"]
AROUND = ["neighbours_canopy", "region_canopy"]
PLACE = ["lat", "summer_usual", "cool_for_latitude", "log_ha"]
SETS = {"back": {"Temperature": TEMP, "Canopy around it": AROUND, "Its own history": ["years_low", "peak_before", "low_before"], "The place": PLACE},
        "low": {"Temperature": TEMP, "Canopy around it": AROUND, "Its own history": ["peak_before", "low_before"], "The place": PLACE}}
# a shorter list for reading effects one at a time: the full temperature list is too tangled together for that
EFFECTS = {"temp_vs_normal": "Warmer than normal in the year leading in", "temp_vs_normal_prior": "Warmer than normal the year before that",
           "summer_usual": "A warmer place (usual summer temperature)", "neighbours_canopy": "More canopy within 25 km last year",
           "years_low": "More years already spent low", "peak_before": "More canopy on the stretch last year",
           "low_before": "More of its past spent low", "log_ha": "A bigger bed", "after_2014": "Year is 2014 or later"}
NAMES = [r[0] for r in REGIONS]
era = lambda y: np.where(np.asarray(y) < SPLIT, "before", "after")
r3 = lambda v: None if v is None or not np.isfinite(v) else round(float(v), 3)


def states(peak, low=LOW, up=UP, sustain=False):
    """-1 unknown, 0 up, 1 low; years spent low so far; whether the start of the low spell was seen.
    With sustain, a return that lasts a single year before the stretch is low again does not count as a return."""
    C, Y = peak.shape
    state = np.full((C, Y), -1)
    for c in range(C):
        prev = -1
        for j in range(Y):
            p = peak[c, j]
            prev = -1 if not np.isfinite(p) else ((0 if p >= up else 1) if prev == 1 else (1 if p < low else 0))
            state[c, j] = prev
    if sustain:
        blip = (state[:, 1:-1] == 0) & (state[:, :-2] == 1) & (state[:, 2:] == 1)
        state[:, 1:-1][blip] = 1
    dur, seen_start = np.zeros((C, Y), int), np.zeros((C, Y), bool)
    for c in range(C):
        d, seen, prev = 0, False, -1
        for j in range(Y):
            s = state[c, j]
            if s == 1:
                d, seen = (d + 1, seen) if prev == 1 else (1, prev == 0)
            else:
                d = 0
            dur[c, j], seen_start[c, j], prev = d, seen and s == 1, s
    return state, dur, seen_start


def table(t, low=LOW, up=UP, sustain=False):
    """One row per stretch and year, with the state before and after and the conditions leading into the year."""
    C, Y = t.peak.shape
    last = t.years[-1] if (t.year == t.years[-1]).sum() == 4 else t.years[-1] - 1
    state, dur, seen_start = states(t.peak, low, up, sustain)
    ha = t.npx * 0.09
    km = np.hypot((t.lon[:, None] - t.lon[None, :]) * np.cos(np.radians(t.lat))[:, None], t.lat[:, None] - t.lat[None, :]) * 111.2
    near = ((km < NEAR_KM) & (km > 0)) * ha[None, :]
    has = np.isfinite(t.peak)
    near_level = (near @ np.where(has, t.peak, 0)) / np.maximum(near @ has, 1e-9)            # canopy of neighbours, weighted by bed size
    near_level[(near @ has) == 0] = np.nan
    region_level = np.stack([np.nanmean(np.where(t.region[:, None] == r, t.peak, np.nan), axis=0) for r in range(len(REGIONS))])[t.region]
    summer = t.sst[:, t.train_t & (t.quarter == 3)].mean(1)
    cool_for_lat = summer - np.polyval(np.polyfit(t.lat, summer, 3), t.lat)
    low_before = np.cumsum(state == 1, axis=1) / np.maximum(np.cumsum(state >= 0, axis=1), 1)   # share of known years spent low, to date
    rows = []
    for j in range(1, Y):
        y = t.years[j]
        lead = ((t.year == y - 1) & (t.quarter == 4)) | ((t.year == y) & (t.quarter <= 3))       # the four quarters leading into the peak
        prior = ((t.year == y - 2) & (t.quarter == 4)) | ((t.year == y - 1) & (t.quarter <= 3))
        if lead.sum() < 4 or prior.sum() < 4 or y > last:
            continue
        rows.append(pd.DataFrame({
            "cell": np.arange(C), "year": y, "region": t.region, "block": np.floor(t.lat).astype(int),
            "before": state[:, j - 1], "after": state[:, j], "years_low": np.minimum(dur[:, j - 1], 10), "start_seen": seen_start[:, j - 1],
            "peak_before": t.peak[:, j - 1],
            "temp_vs_normal": t.anom[:, lead].mean(1), "warmest_quarter": t.sst[:, lead].max(1), "coolest_quarter": t.sst[:, lead].min(1),
            "heatwave_days": t.mhw[:, lead].sum(1), "spring_vs_normal": t.anom[:, (t.year == y) & (t.quarter == 2)].mean(1),
            "temp_vs_normal_prior": t.anom[:, prior].mean(1),
            "neighbours_canopy": near_level[:, j - 1], "region_canopy": region_level[:, j - 1], "low_before": low_before[:, j - 1],
            "lat": t.lat, "summer_usual": summer, "cool_for_latitude": cool_for_lat, "log_ha": np.log(ha)}))
    d = pd.concat(rows, ignore_index=True)
    return d[(d.before >= 0) & (d.after >= 0)].reset_index(drop=True), state, dur, seen_start, last


def prep(g, cols, ref):
    X, R = g[cols].astype(float), ref[cols].astype(float)
    med = R.median()
    return ((X.fillna(med) - R.fillna(med).mean()) / R.std().replace(0, 1)).values


def logit(train, cols):
    return LogisticRegression(C=1.0, max_iter=3000).fit(prep(train, cols, train), train.y)


def at_risk(d, key):
    g = d[d.before == (1 if key == "back" else 0)].copy()
    g["y"] = (g.after != g.before).astype(int)
    return g


def expected(g, cols, first=None):
    """Fit on years before SPLIT (from `first` on), then the mean predicted rate for SPLIT on, with the observed rate."""
    tr, te = g[(g.year < SPLIT) & (g.year >= (first or 0))], g[g.year >= SPLIT]
    return float(logit(tr, cols).predict_proba(prep(te, cols, tr))[:, 1].mean()), float(te.y.mean()), float(tr.y.mean())


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    t = load(sys.argv[1])
    d, state, dur, seen_start, last = table(t)
    years = np.arange(d.year.min(), last + 1)
    blocks = np.sort(d.block.unique())
    out = {"low": LOW, "up": UP, "years": years.tolist(), "last": int(last), "split": SPLIT, "rates": {}}
    print(f"years {years[0]}-{last}: {len(d)} stretch-years with a known state before and after; low the year before {(d.before == 1).sum()}, up {(d.before == 0).sum()}")

    # ---- 1. yearly rates of going low and coming back
    print("\n1. share of up stretches that went low, and of low stretches that came back, per year")
    for label, m in [("All regions", np.ones(len(d), bool))] + [(n, (d.region == i).values) for i, n in enumerate(NAMES)]:
        g = d[m]
        up, lo = g[g.before == 0], g[g.before == 1]
        rate = lambda x, col, least=8: x.groupby("year")[col].agg(lambda v: v.mean() if len(v) >= least else np.nan).reindex(years)
        eras = {e: {"went_low": r3(up[era(up.year) == e].after.mean()), "came_back": r3(1 - lo[era(lo.year) == e].after.mean()),
                    "n_up": int((era(up.year) == e).sum()), "n_low": int((era(lo.year) == e).sum())} for e in ("before", "after")}
        out["rates"][label] = {"low_share": [r3(v) for v in rate(g, "after", 1)], "went_low": [r3(v) for v in rate(up, "after")],
                               "came_back": [r3(1 - v) for v in rate(lo, "after")], "eras": eras}
        print(f"  {label:24s} went low {eras['before']['went_low']:6.1%} -> {eras['after']['went_low']:6.1%}   came back {eras['before']['came_back']:6.1%} -> {eras['after']['came_back']:6.1%}"
              f"   (stretch-years low: {eras['before']['n_low']}, {eras['after']['n_low']})")

    # ---- 2. how long low spells last, for spells whose start was seen
    spells = []
    Y = int(np.where(t.years == last)[0][0]) + 1
    for c in range(state.shape[0]):
        j = 0
        while j < Y:
            if state[c, j] == 1 and dur[c, j] == 1 and seen_start[c, j]:
                k = j
                while k + 1 < Y and state[c, k + 1] == 1:
                    k += 1
                spells.append((c, t.years[j], k - j + 1, k + 1 < Y and state[c, k + 1] == 0, t.region[c]))   # ended = came back
                j = k + 1
            else:
                j += 1
    sp = pd.DataFrame(spells, columns=["cell", "start", "years", "ended", "region"])

    def survival(g, upto=12):
        """Kaplan-Meier: share of spells still low after k years, allowing for spells that have not ended yet."""
        s, curve = 1.0, [1.0]
        for k in range(1, upto + 1):
            n = (g.years >= k).sum()
            if n < 10:
                break
            s *= 1 - ((g.years == k) & g.ended).sum() / n
            curve.append(round(float(s), 3))
        return curve

    print("\n2. low spells whose start was seen: share still low after k years")
    out["spells"] = []
    for label, a, b in [("1986–1996", 1986, 1996), ("1997–98 El Niño", 1997, 1998), ("1999–2013", 1999, 2013), ("2014–16 heatwave", 2014, 2016), ("2017–2022", 2017, 2022)]:
        g = sp[sp.start.between(a, b)]
        cur = survival(g)
        out["spells"].append({"began": label, "after_split": a >= SPLIT, "n": int(len(g)), "still_low": cur})
        print(f"  began {label:18s} n={len(g):4d}  " + " ".join(f"{k}y:{v:.0%}" for k, v in enumerate(cur) if k in (1, 2, 3, 5, 8, 10)))
    out["spells_by_region"] = []
    for n, rm in [("All regions", np.ones(len(sp), bool))] + [(n, (sp.region == i).values) for i, n in enumerate(NAMES)]:
        for label, m in (("before", sp.start < SPLIT), ("after", sp.start >= SPLIT)):
            cur = survival(sp[m & rm])
            out["spells_by_region"].append({"region": n, "began": label, "n": int((m & rm).sum()), "still_low": cur})
            print(f"  {n:24s} began {label:7s} n={(m & rm).sum():4d}  " + " ".join(f"{k}y:{v:.0%}" for k, v in enumerate(cur) if k in (1, 2, 3, 5, 8)))

    # ---- 3. does the chance of coming back fall with time spent low
    print("\n3. chance of coming back next year, by years already low (spells whose start was seen)")
    lo = d[(d.before == 1) & d.start_seen].assign(k=lambda x: np.minimum(x.years_low, 6))
    out["by_years_low"] = []
    for e in ("before", "after"):
        g = lo[era(lo.year) == e].groupby("k").after.agg(back=lambda v: 1 - v.mean(), n="size")
        out["by_years_low"].append({"era": e, "years_low": g.index.tolist(), "came_back": [r3(v) for v in g.back], "n": [int(v) for v in g.n]})
        print(f"  {e:7s} " + "  ".join(f"{k}{'+' if k == 6 else ''}y: {v.back:.0%} (n={int(v.n)})" for k, v in g.iterrows()))

    # ---- 4. does the rule from before 2014 still hold, and what goes with each move
    for key, title in (("back", "coming back"), ("low", "going low")):
        g = at_risk(d, key)
        cols = sum(SETS[key].values(), [])
        tr, te = g[g.year < SPLIT], g[g.year >= SPLIT].copy()
        idx = {b: np.where(g.block.values == b)[0] for b in blocks}
        res = {"n_before": int(len(tr)), "n_after": int(len(te)), "rate_before": r3(tr.y.mean()), "rate_after": r3(te.y.mean()), "transfer": []}
        print(f"\n4. {title}: {len(tr)} stretch-years at risk before {SPLIT} (rate {tr.y.mean():.1%}), {len(te)} in {SPLIT}-{last} (rate {te.y.mean():.1%})")
        print(f"   rule fitted on years before {SPLIT}, applied to {SPLIT}-{last} with the conditions that really occurred:")
        for label, use in list(SETS[key].items()) + [("Everything", cols)]:
            p = logit(tr, use).predict_proba(prep(te, use, tr))[:, 1]
            trees = HistGradientBoostingClassifier(max_iter=200, learning_rate=0.05, max_leaf_nodes=8, min_samples_leaf=40, random_state=0).fit(tr[use].astype(float), tr.y)
            pt = trees.predict_proba(te[use].astype(float))[:, 1]
            boots = []
            for _ in range(BOOT):
                gg = g.iloc[np.concatenate([idx[b] for b in rng.choice(blocks, len(blocks))])]
                e_, o_, _ = expected(gg, use)
                boots.append((e_, e_ / max(o_, 1e-9)))
            ci = np.percentile(boots, [2.5, 97.5], axis=0)
            row = {"set": label, "expected": r3(p.mean()), "expected_ci": [r3(ci[0, 0]), r3(ci[1, 0])], "expected_trees": r3(pt.mean()),
                   "ratio": r3(p.mean() / te.y.mean()), "ratio_ci": [r3(ci[0, 1]), r3(ci[1, 1])], "auc": r3(roc_auc_score(te.y, p)), "auc_trees": r3(roc_auc_score(te.y, pt))}
            res["transfer"].append(row)
            print(f"     {label:18s} expected {p.mean():6.1%} {row['expected_ci']} (boosted trees {pt.mean():6.1%})  observed {te.y.mean():6.1%}"
                  f"  expected/observed {row['ratio']:.2f} {row['ratio_ci']}  AUC {row['auc']:.2f} (trees {row['auc_trees']:.2f})")
        full = logit(tr, cols)
        te["p"] = full.predict_proba(prep(te, cols, tr))[:, 1]
        res["by_region"] = [{"region": n, "n": int((te.region == i).sum()), "expected": r3(te[te.region == i].p.mean()), "observed": r3(te[te.region == i].y.mean())} for i, n in enumerate(NAMES)]
        exp_year = lambda x: [r3(v) for v in x.groupby("year").p.agg(lambda v: v.mean() if len(v) >= 8 else np.nan).reindex(years)]
        res["expected_by_year"] = {"All regions": exp_year(te), **{n: exp_year(te[te.region == i]) for i, n in enumerate(NAMES)}}
        print("     by region: " + "; ".join(f"{r['region']} expected {r['expected']:.0%} observed {r['observed']:.0%}" for r in res["by_region"]))
        print("     by year (expected/observed): " + " ".join(f"{y}:{x.p.mean():.0%}/{x.y.mean():.0%}" for y, x in te.groupby("year")))
        if key == "back":
            byk = te.assign(k=np.minimum(te.years_low, 6)).groupby("k").agg(expected=("p", "mean"), observed=("y", "mean"), n=("y", "size"))
            res["expected_by_years_low"] = {"years_low": byk.index.tolist(), "expected": [r3(v) for v in byk.expected], "observed": [r3(v) for v in byk.observed], "n": [int(v) for v in byk.n]}
            print("     by years already low (expected/observed): " + "  ".join(f"{k}{'+' if k == 6 else ''}y: {v.expected:.0%}/{v.observed:.0%} (n={int(v.n)})" for k, v in byk.iterrows()))
            for a, b in ((SPLIT, 2018), (2019, last)):
                x = te[te.year.between(a, b)]
                res[f"period_{a}"] = {"from": int(a), "to": int(b), "expected": r3(x.p.mean()), "observed": r3(x.y.mean()), "n": int(len(x))}
                print(f"     {a}-{b}: expected {x.p.mean():.1%}, observed {x.y.mean():.1%} (n={len(x)})")

        # what if: reset one group of conditions to what the stretch usually saw before 2014
        usual = d[d.year < SPLIT].groupby("cell")[TEMP + AROUND].mean()
        asof = d[d.year == SPLIT - 1].set_index("cell").low_before
        swap = lambda x, group: x.assign(**{c: usual.loc[x.cell, c].values for c in group})
        rate = lambda x: r3(full.predict_proba(prep(x, cols, tr))[:, 1].mean())
        res["what_if"] = [{"change": "The conditions that really occurred", "rate": rate(te)},
                          {"change": "Ordinary temperatures instead", "rate": rate(swap(te, TEMP))},
                          {"change": "Ordinary canopy around it instead", "rate": rate(swap(te, AROUND))}]
        if key == "back":
            fresh = te.assign(years_low=1, low_before=asof.reindex(te.cell).fillna(te.low_before.mean()).values)
            res["what_if"] += [{"change": "First year low instead of many", "rate": rate(fresh)}, {"change": "All three at once", "rate": rate(swap(fresh, TEMP + AROUND))}]
        else:
            res["what_if"].append({"change": "Both at once", "rate": rate(swap(te, TEMP + AROUND))})
        print("     what if, under the pre-2014 rule: " + "; ".join(f"{w['change']} {w['rate']:.1%}" for w in res["what_if"]) + f"   (observed {te.y.mean():.1%}, before {SPLIT} {tr.y.mean():.1%})")

        # what goes with it: all years, region and era alongside, odds per one standard deviation
        extra = [f"region_{i}" for i in range(1, len(NAMES))]
        g2 = g.assign(after_2014=(g.year >= SPLIT).astype(float), **{f"region_{i}": (g.region == i).astype(float) for i in range(1, len(NAMES))})
        ecols = [c for c in EFFECTS if c in g2.columns and (key == "back" or c != "years_low")] + extra
        coef = logit(g2, ecols).coef_[0]
        boots = []
        for _ in range(BOOT):
            gg = g2.iloc[np.concatenate([idx[b] for b in rng.choice(blocks, len(blocks))])]
            boots.append(logit(gg, ecols).coef_[0])
        lo_ci, hi_ci = np.percentile(boots, [2.5, 97.5], axis=0)
        res["effects"] = []
        print(f"   odds of {title} for one standard deviation more of each condition (all years; region alongside):")
        for c_, b_, l_, h_ in zip(ecols, coef, lo_ci, hi_ci):
            if c_ in EFFECTS:
                k = 1 / g2.after_2014.std() if c_ == "after_2014" else 1          # the era is reported as after against before
                res["effects"].append({"condition": EFFECTS[c_], "odds": r3(np.exp(b_ * k)), "ci": [r3(np.exp(l_ * k)), r3(np.exp(h_ * k))]})
                print(f"     {EFFECTS[c_]:44s} x{np.exp(b_ * k):5.2f}  ({np.exp(l_ * k):.2f} to {np.exp(h_ * k):.2f})")
        out[key] = res

    # ---- where things stand in the last full year
    j = int(np.where(t.years == last)[0][0])
    now = np.where(state[:, j] == 1, dur[:, j], np.where(state[:, j] == 0, 0, -1))
    out["cells"] = {"years_low": [int(v) for v in now]}
    out["now"] = [{"region": n, "known": int((now[m] >= 0).sum()), "up": int((now[m] == 0).sum()), "low_1_3": int(((now[m] >= 1) & (now[m] <= 3)).sum()), "low_4_plus": int((now[m] >= 4).sum())}
                  for n, m in [("All regions", np.ones(len(now), bool))] + [(n, t.region == i) for i, n in enumerate(NAMES)]]
    print(f"\nin {last}: " + "; ".join(f"{r['region']}: {r['up']} up, {r['low_1_3']} low 1-3 years, {r['low_4_plus']} low 4+ years" for r in out["now"]))

    # ---- 5. other ways of drawing the lines
    print("\n5. the headline numbers under other definitions (rate before -> after; pre-2014 rule's expected rate with everything)")
    out["checks"] = []
    variants = [("Main: low under 10%, back at 25%", dict(), None), ("Low under 5%, back at 20%", dict(low=0.05, up=0.20), None),
                ("Low under 15%, back at 35%", dict(low=0.15, up=0.35), None), ("One line at 10%, no gap", dict(low=0.10, up=0.10), None),
                ("A return must last two years", dict(sustain=True), None), ("Rule fitted on 1999–2013 only (two satellites, as now)", dict(), 1999)]
    for label, kw, first in variants:
        dv = table(t, **kw)[0]
        row = {"definition": label}
        for key in ("back", "low"):
            g = at_risk(dv, key)
            e_, o_, b_ = expected(g, sum(SETS[key].values(), []), first)
            if first:
                b_ = float(g[(g.year >= first) & (g.year < SPLIT)].y.mean())
            row[key] = {"before": r3(b_), "after": r3(o_), "expected": r3(e_)}
        out["checks"].append(row)
        print(f"  {label:54s} came back {row['back']['before']:.1%} -> {row['back']['after']:.1%} (expected {row['back']['expected']:.1%})"
              f"   went low {row['low']['before']:.1%} -> {row['low']['after']:.1%} (expected {row['low']['expected']:.1%})")

    with open(sys.argv[2], "w") as f:
        json.dump(out, f, separators=(",", ":"))
    print(f"\nwrote {sys.argv[2]}")
