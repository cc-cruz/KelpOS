"""Test the urchin idea: are the stretches that stay low the ones with many urchins, and does that explain why
coming back got rare after 2014?

Dive sites are matched to the nearest stretch of coast within MATCH_KM. A stretch's urchin density in a year is the
mean over its sites surveyed that summer (purple plus red urchins per square metre). The survey in summer t-1 is set
against whether the stretch, low in year t-1, came back in year t, so the urchin count always comes first.

usage: urchins.py CELLS.nc DIVERS.csv MPA_CELLS.csv RESILIENCE.json OUT.json
"""
import os, sys, json, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from kelp_table import load, REGIONS, SPLIT
from low_state import table, at_risk, prep, logit, SETS, r3

warnings.simplefilter("ignore")
MATCH_KM, BOOT = 4.0, 500
BINS = (("under 1", 0, 1), ("1 to 5", 1, 5), ("5 to 15", 5, 15), ("15 or more", 15, 1e9))
NAMES = [r[0] for r in REGIONS]
rng = np.random.default_rng(0)

t = load(sys.argv[1])
d, state, dur, seen_start, last = table(t)
last = int(last)
dv = pd.read_csv(sys.argv[2])
mpa = pd.read_csv(sys.argv[3])
with open(sys.argv[4]) as f:
    island = np.array(json.load(f)["cells"]["island"]).astype(bool)          # the hand-drawn island boxes from the resilience step
j = {y: k for k, y in enumerate(t.years)}
blocks = np.sort(d.block.unique())


def rows_by_block(g):
    return {b: np.where(g.block.values == b)[0] for b in blocks if (g.block.values == b).any()}


def resample(g, idx):
    return g.iloc[np.concatenate([idx[b] for b in rng.choice(list(idx), len(idx))])]


def by_stretch(g, f, n=BOOT):
    """Interval for f(rows) from resampling whole stretches."""
    cells, parts = g.cell.unique(), {c: x for c, x in g.groupby("cell")}
    return ci([f(pd.concat([parts[c] for c in rng.choice(cells, len(cells))])) for _ in range(n)])


def ci(vals):
    vals = [v for v in vals if v is not None and np.isfinite(v)]
    return [r3(np.percentile(vals, 2.5)), r3(np.percentile(vals, 97.5))] if len(vals) > 20 else None


# ---- match dive sites to stretches
site = dv.groupby(["source", "site"])[["lat", "lon"]].mean().reset_index()
km = np.hypot((site.lon.values[:, None] - t.lon[None, :]) * np.cos(np.radians(site.lat.values))[:, None], site.lat.values[:, None] - t.lat[None, :]) * 111.2
site["cell"], site["km"] = km.argmin(1), km.min(1)
all_sites = len(site)
site = site[site.km <= MATCH_KM]
dv = dv.merge(site[["source", "site", "cell"]], on=["source", "site"])
dv["region"] = t.region[dv.cell]
cy = dv.groupby(["cell", "year"]).agg(urchins=("urchins", "mean"), purple=("purple", "mean"), red=("red", "mean"), sunflower_star=("sunflower_star", "mean"),
                                       lobster=("lobster", "mean"), stipes=("giant_kelp_stipes", "mean"), bull=("bull_kelp", "mean"), sites=("site", "nunique")).reset_index()
cy["region"], cy["block"] = t.region[cy.cell], np.floor(t.lat[cy.cell]).astype(int)
cy["state"] = [state[c, j[y]] for c, y in zip(cy.cell, cy.year)]
cy["years_low"] = [dur[c, j[y]] for c, y in zip(cy.cell, cy.year)]
cy["peak"] = [t.peak[c, j[y]] for c, y in zip(cy.cell, cy.year)]
out = {"match_km": MATCH_KM, "sites": int(len(site)), "sites_all": all_sites, "stretches": int(site.cell.nunique()), "stretch_years": int(len(cy)),
       "first": int(cy.year.min()), "last": int(cy.year.max()),
       "cover": [{"region": n, "with": int((t.region[site.cell.unique()] == i).sum()), "of": int((t.region == i).sum())} for i, n in enumerate(NAMES)]}
print(f"dive sites within {MATCH_KM:g} km of a stretch: {len(site)} of {all_sites}, on {site.cell.nunique()} stretches; {len(cy)} stretch-years with a survey, {cy.year.min()}-{cy.year.max()}")
print("  stretches with dive sites: " + ", ".join(f"{c['region']} {c['with']} of {c['of']}" for c in out["cover"]))

# ---- 0. do the divers and the satellite agree about kelp?
k = cy[cy.stipes.notna() & np.isfinite(cy.peak)].assign(kelp=lambda x: x.stipes + x.bull)
within = k.groupby("cell").filter(lambda g: len(g) >= 6).groupby("cell").apply(lambda g: spearmanr(g.kelp, g.peak)[0] if g.kelp.nunique() > 1 and g.peak.nunique() > 1 else np.nan)
out["agree"] = {"n": int(len(k)), "rho": r3(spearmanr(k.kelp, k.peak)[0]), "within_median": r3(within.median()), "within_n": int(within.notna().sum()), "within_positive": r3((within > 0).mean())}
print(f"\n0. kelp counted by divers against canopy seen from space, same stretch and year: rank correlation {out['agree']['rho']:.2f} over {len(k)} stretch-years; "
      f"within a stretch over time, median {out['agree']['within_median']:.2f} across {out['agree']['within_n']} stretches ({out['agree']['within_positive']:.0%} positive)")

# ---- 1. how urchins and their predators changed
print("\n1. median urchins per square metre on surveyed stretches (purple + red); sunflower stars per 100 m2")
out["periods"], out["yearly"] = [], {}
for i, n in enumerate(NAMES):
    g = cy[cy.region == i]
    rows = [{"year": int(y), "n": int(len(x)), "median": r3(x.urchins.median()), "q25": r3(x.urchins.quantile(.25)), "q75": r3(x.urchins.quantile(.75)),
             "stars": r3(x.sunflower_star.mean() * 100), "low": r3((x.state == 1).mean())} for y, x in g.groupby("year") if len(x) >= 8]
    if len(rows) >= 8:
        out["yearly"][n] = rows
    for a, b in ((2004, 2013), (2014, 2018), (2019, 2025)):
        x = g[g.year.between(a, b)]
        if len(x) >= 10:
            row = {"region": n, "from": a, "to": b, "n": int(len(x)), "stretches": int(x.cell.nunique()), "urchins_median": r3(x.urchins.median()), "purple_median": r3(x.purple.median()),
                   "share_over_5": r3((x.urchins >= 5).mean()), "stars_per_100m2": r3(x.sunflower_star.mean() * 100), "lobster_per_100m2": r3(x.lobster.mean() * 100)}
            out["periods"].append(row)
            print(f"  {n:22s} {a}-{b}: {row['urchins_median']:6.2f} urchins (purple {row['purple_median']:5.2f}), {row['share_over_5']:4.0%} of surveys at 5+ per m2, stars {row['stars_per_100m2']:5.2f}, lobster {row['lobster_per_100m2']:5.2f}   ({row['stretches']} stretches, {row['n']} stretch-years)")

# ---- 2. urchins against the state of the stretch that same year
cy["group"] = np.where(cy.state == 0, "up", np.where(cy.years_low >= 4, "low 4+ years", np.where(cy.state == 1, "low 1-3 years", "unknown")))
print("\n2. urchins on stretches by their state that year")
out["by_state"] = []
for where_, m0 in [("All surveyed", np.ones(len(cy), bool))] + [(n, cy.region == i) for i, n in enumerate(NAMES)]:
    for label, m in (("2004-2013", cy.year.between(2004, 2013)), ("2014-2025", cy.year.between(2014, 2025))):
        for grp in ("up", "low 1-3 years", "low 4+ years"):
            g = cy[m0 & m & (cy.group == grp)]
            if len(g) >= 8:
                row = {"region": where_, "years": label, "state": grp, "n": int(len(g)), "median": r3(g.urchins.median()), "q25": r3(g.urchins.quantile(.25)), "q75": r3(g.urchins.quantile(.75)),
                       "share_over_5": r3((g.urchins >= 5).mean()), "share_under_1": r3((g.urchins < 1).mean())}
                out["by_state"].append(row)
                print(f"  {where_:22s} {label} {grp:14s} n={row['n']:4d}  median {row['median']:6.2f} per m2 (middle half {row['q25']:.2f} to {row['q75']:.2f}), {row['share_over_5']:4.0%} at 5+, {row['share_under_1']:4.0%} under 1")

# ---- 3. does last summer's urchin count go with coming back, and does it explain the drop after 2014
prev = cy.assign(year=cy.year + 1)[["cell", "year", "urchins", "purple", "sunflower_star", "lobster"]]
for key, title in (("back", "coming back"), ("low", "going low")):
    risk = at_risk(d, key)
    cols_all = sum(SETS[key].values(), [])
    train = risk[risk.year < SPLIT]
    risk["old_rule"] = logit(train, cols_all).predict_proba(prep(risk, cols_all, train))[:, 1]       # the rule fitted on the whole coast before 2014
    g = risk.merge(prev, on=["cell", "year"], how="inner")
    g["log_urchins"] = np.log1p(g.urchins)
    g = g.assign(after_2014=(g.year >= SPLIT).astype(float), central=(g.region == 2).astype(float), north=(g.region >= 3).astype(float))
    post = g[g.year >= SPLIT]
    res = {"n": int(len(g)), "events": int(g.y.sum()), "n_before": int((g.year < SPLIT).sum()), "n_after": int(len(post)), "bins": [], "old_rule": [], "regions": []}
    print(f"\n3. {title}: {len(g)} stretch-years at risk with a survey the summer before ({res['n_before']} before {SPLIT}, {res['n_after']} after); rate {g.y.mean():.1%}")
    ix_post = rows_by_block(post)
    for label, lo_, hi_ in BINS:
        cut = lambda x: x[(x.urchins >= lo_) & (x.urchins < hi_)]
        for e, x in (("before", cut(g[g.year < SPLIT])), ("after", cut(post)), ("all", cut(g))):
            res["bins"].append({"urchins": label, "era": e, "n": int(len(x)), "rate": r3(x.y.mean()) if len(x) >= 8 else None})
        x = cut(post)
        boots = [(lambda b: (b.y.mean(), b.old_rule.mean()) if len(b) else (np.nan, np.nan))(cut(resample(post, ix_post))) for _ in range(BOOT)]
        res["old_rule"].append({"urchins": label, "n": int(len(x)), "stretches": int(x.cell.nunique()), "observed": r3(x.y.mean()), "expected": r3(x.old_rule.mean()), "observed_ci": ci([b[0] for b in boots]),
                                "ratio": r3(x.y.mean() / x.old_rule.mean()), "ratio_ci": ci([b[0] / b[1] for b in boots if b[1] > 0])})
        b = res["bins"][-3:]
        f = lambda r: f"{r['rate']:.0%} of {r['n']}" if r["rate"] is not None else f"n={r['n']}"
        o = res["old_rule"][-1]
        print(f"   urchins {label:10s} per m2: before {SPLIT} {f(b[0]):11s} after {f(b[1]):11s} | after {SPLIT}: observed {o['observed']:.1%} {o['observed_ci']}, old rule expects {o['expected']:.1%}, observed/expected {o['ratio']:.2f} {o['ratio_ci']}")
    for i, n in enumerate(NAMES):
        for label, m in (("under 5", post.urchins < 5), ("5 or more", post.urchins >= 5)):
            x = post[(post.region == i) & m]
            if len(x) >= 8:
                res["regions"].append({"region": n, "urchins": label, "n": int(len(x)), "stretches": int(x.cell.nunique()), "observed": r3(x.y.mean()), "expected": r3(x.old_rule.mean())})
                print(f"   after {SPLIT}, {n:22s} urchins {label:9s}: observed {x.y.mean():5.1%}, old rule expects {x.old_rule.mean():5.1%}  ({len(x)} stretch-years, {x.cell.nunique()} stretches)")

    # the same rows with and without urchins in the model: odds per standard deviation; the era as after against before
    base = [c for c in ("temp_vs_normal", "temp_vs_normal_prior", "summer_usual", "neighbours_canopy", "years_low", "peak_before", "low_before", "log_ha") if key == "back" or c != "years_low"]
    def fit(data, cols):
        return {c: b / data[c].std() if c == "after_2014" else b for c, b in zip(cols, logit(data, cols).coef_[0])}
    def odds(data, cols, want):
        est, boots, ix = fit(data, cols), [], rows_by_block(data)
        for _ in range(BOOT):
            gg = resample(data, ix)
            if gg.y.nunique() == 2 and all(gg[c].nunique() > 1 for c in cols):
                boots.append(fit(gg, cols))
        return {c: {"odds": r3(np.exp(est[c])), "ci": ci([np.exp(b[c]) for b in boots])} for c in want}
    place = ["central", "north"]
    without = odds(g, base + place + ["after_2014"], ["after_2014"])
    with_u = odds(g, base + place + ["after_2014", "log_urchins"], ["after_2014", "log_urchins"])
    alone = odds(g, place + ["log_urchins"], ["log_urchins"])
    res.update(era_without_urchins=without["after_2014"], era_with_urchins=with_u["after_2014"], urchins_adjusted=with_u["log_urchins"], urchins_alone=alone["log_urchins"], urchin_sd=r3(g.log_urchins.std()))
    print(f"   odds of {title} for one standard deviation more urchins (log scale): x{alone['log_urchins']['odds']:.2f} {alone['log_urchins']['ci']} with region only; x{with_u['log_urchins']['odds']:.2f} {with_u['log_urchins']['ci']} with temperature, history and place allowed for")
    print(f"   the unexplained change after {SPLIT} on these rows: x{without['after_2014']['odds']:.2f} {without['after_2014']['ci']} without urchins; x{with_u['after_2014']['odds']:.2f} {with_u['after_2014']['ci']} with urchins")
    res["within"] = []
    for i in (1, 2):
        x = post[post.region == i]
        if x.y.sum() >= 8:
            o = odds(x, ["years_low", "peak_before", "log_urchins"] if key == "back" else ["peak_before", "log_urchins"], ["log_urchins"])["log_urchins"]
            res["within"].append({"region": NAMES[i], "n": int(len(x)), **o})
            print(f"   inside {NAMES[i]} after {SPLIT}: x{o['odds']:.2f} {o['ci']} per standard deviation more urchins, own history allowed for ({len(x)} stretch-years)")
    # what the after-2014 rows would look like with urchins as they were on the same stretch before 2014
    if key == "back":
        was = cy[cy.year.between(2004, 2013)].groupby("cell").urchins.median()
        x = post[post.cell.isin(was.index)]
        cols = base + place + ["log_urchins"]
        m = logit(post, cols)
        swap = x.assign(log_urchins=np.log1p(np.minimum(x.urchins, x.cell.map(was))))
        res["swap"] = {"n": int(len(x)), "observed": r3(x.y.mean()), "fitted": r3(m.predict_proba(prep(x, cols, post))[:, 1].mean()), "old_urchins": r3(m.predict_proba(prep(swap, cols, post))[:, 1].mean()),
                       "old_rule": r3(x.old_rule.mean())}
        print(f"   what-if on {len(x)} after-{SPLIT} rows whose stretch was also surveyed before: observed {x.y.mean():.1%}; with urchins no higher than the stretch's 2004-2013 level {res['swap']['old_urchins']:.1%}; old rule expects {x.old_rule.mean():.1%}")
    pre = g[g.year < SPLIT]
    res["calibration"] = {"n": int(len(pre)), "observed": r3(pre.y.mean()), "expected": r3(pre.old_rule.mean())}
    res["all_after"] = {"n": int((risk.year >= SPLIT).sum()), "observed": r3(risk[risk.year >= SPLIT].y.mean()), "expected": r3(risk[risk.year >= SPLIT].old_rule.mean())}
    res["surveyed_after"] = {"n": int(len(post)), "observed": r3(post.y.mean()), "expected": r3(post.old_rule.mean())}
    ratio = lambda x: x.y.mean() / x.old_rule.mean() if len(x) else np.nan
    res["split5"] = [{"urchins": label, "n": int(len(x)), "events": int(x.y.sum()), "stretches": int(x.cell.nunique()), "observed": r3(x.y.mean()), "expected": r3(x.old_rule.mean()), "ratio": r3(ratio(x)),
                      "ratio_ci": by_stretch(post, lambda b, f=f: ratio(f(b))), "observed_ci": by_stretch(post, lambda b, f=f: f(b).y.mean())}
                     for label, f in (("5 or more", lambda b: b[b.urchins >= 5]), ("under 5", lambda b: b[b.urchins < 5])) for x in [f(post)]]
    missing = lambda x: x.old_rule.sum() - x.y.sum()
    if key == "back":
        res["missing"] = {"all": r3(missing(post)), "dense": r3(missing(post[post.urchins >= 5])), "share": r3(missing(post[post.urchins >= 5]) / missing(post)),
                          "share_ci": by_stretch(post, lambda b: missing(b[b.urchins >= 5]) / missing(b)), "rows_dense": r3((post.urchins >= 5).mean())}
        res["gap"] = [{"where": NAMES[i], "difference": r3(x[x.urchins >= 5].y.mean() - x[x.urchins < 5].y.mean()),
                       "ci": by_stretch(x, lambda b: b[b.urchins >= 5].y.mean() - b[b.urchins < 5].y.mean())} for i in (1, 2) for x in [post[post.region == i]]]
        print(f"   before {SPLIT} on surveyed rows the old rule is close: observed {pre.y.mean():.1%}, expected {pre.old_rule.mean():.1%} ({len(pre)} rows)")
        for r in res["split5"]:
            print(f"   after {SPLIT}, urchins {r['urchins']:9s}: came back {r['observed']:.1%} ({r['events']} of {r['n']}), old rule {r['expected']:.1%}, observed/expected {r['ratio']:.2f} {r['ratio_ci']}")
        print(f"   returns missing against the old rule: {res['missing']['all']:.0f}, of which {res['missing']['share']:.0%} {res['missing']['share_ci']} on stretch-years with 5+ urchins per m2 ({res['missing']['rows_dense']:.0%} of the rows)")
        for r in res["gap"]:
            print(f"   {r['where']}: return rate at 5+ urchins minus under 5 = {r['difference']:+.3f} {r['ci']}")
        back_all, back_post = risk.assign(island=island[risk.cell]), post.assign(island=island[post.cell])
    out[key] = res

# ---- 3b. the same test with the matching and the sources changed
print("\n3b. coming back after 2014 at 5+ urchins per m2 against under 5, other ways of matching")
out["checks"] = []
def joined(sub, km_max):
    s2 = sub.groupby(["source", "site"])[["lat", "lon"]].mean().reset_index()
    kk = np.hypot((s2.lon.values[:, None] - t.lon[None, :]) * np.cos(np.radians(s2.lat.values))[:, None], s2.lat.values[:, None] - t.lat[None, :]) * 111.2
    s2["cell"] = kk.argmin(1)
    x = sub.merge(s2[kk.min(1) <= km_max][["source", "site", "cell"]], on=["source", "site"]).groupby(["cell", "year"]).urchins.mean().reset_index()
    x = back_all.merge(x.assign(year=x.year + 1), on=["cell", "year"])
    return x[x.year >= SPLIT]
raw = pd.read_csv(sys.argv[2])
for label, sub, km_max, line in (("Sites within 4 km, both surveys (main)", raw, 4.0, 5), ("Sites within 2 km", raw, 2.0, 5), ("Sites within 6 km", raw, 6.0, 5), ("Statewide monitoring only", raw[raw.source == "statewide"], 4.0, 5),
                                 ("Reef Check only", raw[raw.source == "reef_check"], 4.0, 5), ("Line drawn at 2 urchins per m2", raw, 4.0, 2), ("Line drawn at 10 urchins per m2", raw, 4.0, 10)):
    x = joined(sub, km_max); hi, lo_ = x[x.urchins >= line], x[x.urchins < line]
    out["checks"].append({"check": label, "dense": r3(hi.y.mean()), "dense_n": int(len(hi)), "sparse": r3(lo_.y.mean()), "sparse_n": int(len(lo_)), "expected": r3(x.old_rule.mean())})
    print(f"   {label:40s} dense {hi.y.mean():5.1%} of {len(hi):3d}   sparse {lo_.y.mean():5.1%} of {len(lo_):3d}   old rule {x.old_rule.mean():.1%}")

# ---- 3c. the whole coast by zone: where the missing returns are, and what the divers found there
print("\n3c. zones")
reg = t.region
ZONES = [("Northern California", reg == 3), ("Central California", reg == 2), ("Southern California islands", (reg == 1) & island), ("Southern California mainland", (reg == 1) & ~island),
         ("Baja California", reg == 0), ("Oregon and Washington", reg == 4)]
post_all = back_all[back_all.year >= SPLIT]
total_missing = post_all.old_rule.sum() - post_all.y.sum()
final = j[last]
out["zones"] = []
for name, m in ZONES:
    cells = np.where(m)[0]
    x, sv = post_all[post_all.cell.isin(cells)], back_post[back_post.cell.isin(cells)]
    lowsv = cy[cy.cell.isin(cells) & (cy.year >= 2019) & (cy.state == 1)]
    share_low = lambda a, b: r3((state[m][:, [j[y] for y in range(a, b + 1)]] == 1).sum() / max((state[m][:, [j[y] for y in range(a, b + 1)]] >= 0).sum(), 1))
    row = {"zone": name, "stretches": int(m.sum()), "low_now": int((state[m, final] == 1).sum()), "low_4": int((dur[m, final] >= 4).sum()), "known_now": int((state[m, final] >= 0).sum()),
           "low_before": share_low(2004, 2013), "low_mid": share_low(2014, 2018), "low_late": share_low(2019, last),
           "n": int(len(x)), "observed": r3(x.y.mean()), "expected": r3(x.old_rule.mean()), "missing": r3(x.old_rule.sum() - x.y.sum()), "missing_share": r3((x.old_rule.sum() - x.y.sum()) / total_missing),
           "surveyed_stretches": int(np.isin(site.cell.unique(), cells).sum()), "low_surveys": int(len(lowsv)), "urchins_on_low": r3(lowsv.urchins.median()) if len(lowsv) >= 8 else None,
           "dense_on_low": r3((lowsv.urchins >= 5).mean()) if len(lowsv) >= 8 else None,
           "back_dense": r3(sv[sv.urchins >= 5].y.mean()) if (sv.urchins >= 5).sum() >= 8 else None, "back_dense_n": int((sv.urchins >= 5).sum()),
           "back_sparse": r3(sv[sv.urchins < 5].y.mean()) if (sv.urchins < 5).sum() >= 8 else None, "back_sparse_n": int((sv.urchins < 5).sum())}
    out["zones"].append(row)
    f = lambda v, pat="{:.1%}": pat.format(v) if v is not None else "  -  "
    print(f"   {name:29s} {row['low_4']:3d} of {row['stretches']:3d} low 4+ years in {last} | came back since {SPLIT}: {row['observed']:.1%} against {row['expected']:.1%} expected, {row['missing_share']:.0%} of the coast's missing returns | "
          f"low stretch-years surveyed since 2019: {row['low_surveys']:3d}, urchins median {f(row['urchins_on_low'], '{:.2f}')}, at 5+ {f(row['dense_on_low'], '{:.0%}')} | back at 5+ {f(row['back_dense'])} of {row['back_dense_n']}, under 5 {f(row['back_sparse'])} of {row['back_sparse_n']}")

# ---- 4. which comes first: urchins by year relative to the year a stretch went low
print("\n4. urchins per square metre by year relative to going low (spells starting 2014-2021)")
spells = []
for c in np.unique(cy.cell):
    for y in range(SPLIT, 2022):
        if state[c, j[y]] == 1 and state[c, j[y - 1]] == 0:
            run = 0
            while y + run <= last and state[c, j[y + run]] == 1:
                run += 1
            spells.append({"cell": c, "start": y, "length": run, "long": run >= 4, "region": int(t.region[c])})
spells = pd.DataFrame(spells)
ev = spells.merge(cy[["cell", "year", "urchins"]], on="cell")
ev["rel"] = ev.year - ev.start
ev = ev[(ev.rel >= -4) & (ev.rel < np.minimum(ev.length, 7))]                # years before the spell and years inside it
out["event"] = {"spells": int(len(spells)), "long": int(spells.long.sum()), "rows": []}
for rel in range(-4, 7):
    row = {"rel": rel}
    for name, m in (("long", ev.long), ("short", ~ev.long)):
        x = ev[m & (ev.rel == rel)]
        row[name] = {"n": int(len(x)), "median": r3(x.urchins.median()) if len(x) >= 6 else None, "over_5": r3((x.urchins >= 5).mean()) if len(x) >= 6 else None}
    out["event"]["rows"].append(row)
    f = lambda r: f"{r['median']:6.2f} ({r['over_5']:4.0%} at 5+, n={r['n']:3d})" if r["median"] is not None else f"   n={r['n']}"
    print(f"   year {rel:+d}: spells that lasted 4+ years {f(row['long'])}   shorter spells {f(row['short'])}")
before = ev[ev.rel.between(-3, -1)].groupby(["cell", "start"]).agg(urchins=("urchins", "mean"), long=("long", "first"), region=("region", "first")).reset_index()
out["before_spell"] = {"n": int(len(before)), "long": int(before.long.sum()), "median_long": r3(before[before.long].urchins.median()), "median_short": r3(before[~before.long].urchins.median()),
                       "rho": r3(spearmanr(before.urchins, before.long)[0]), "regions": []}
print(f"   urchins in the three summers before going low: {out['before_spell']['median_long']:.2f} per m2 ahead of spells that lasted 4+ years ({before.long.sum()}), "
      f"{out['before_spell']['median_short']:.2f} ahead of shorter ones ({(~before.long).sum()}); rank correlation {out['before_spell']['rho']:.2f}")
for i in (1, 2, 3):
    x = before[before.region == i]
    if len(x) >= 10:
        out["before_spell"]["regions"].append({"region": NAMES[i], "long": int(x.long.sum()), "short": int((~x.long).sum()), "median_long": r3(x[x.long].urchins.median()), "median_short": r3(x[~x.long].urchins.median())})
        print(f"     {NAMES[i]:22s}: long {x[x.long].urchins.median():.2f} (n={x.long.sum()}), short {x[~x.long].urchins.median():.2f} (n={(~x.long).sum()})")

# ---- 5. protected areas as a stand-in for urchin predators
print("\n5. stretches with at least half their kelp inside a no-take area against stretches with none (California only)")
grp_of = lambda x: np.where(x.share_no_take >= .5, "no-take", np.where(x.share_protected <= .05, "open", "partly"))
d2 = d.merge(mpa[["cell", "share_protected", "share_no_take"]], on="cell")
d2 = d2[d2.region.isin([1, 2, 3])]
d2["grp"] = grp_of(d2)
ca = mpa[mpa.region.isin([1, 2, 3])]
out["mpa"] = {"stretches": {name: int((grp_of(ca) == name).sum()) for name in ("no-take", "open", "partly")}, "rates": []}
for key, title in (("back", "came back"), ("low", "went low")):
    g = at_risk(d2, key)
    for where_, m0 in [("California", np.ones(len(g), bool))] + [(NAMES[i], g.region == i) for i in (1, 2)]:
        for e, m in (("before", g.year < SPLIT), ("after", g.year >= SPLIT)):
            row = {"move": key, "region": where_, "era": e}
            for grp in ("no-take", "open"):
                x = g[m0 & m & (g.grp == grp)]
                row[grp] = {"n": int(len(x)), "rate": r3(x.y.mean()) if len(x) >= 8 else None, "stretches": int(x.cell.nunique())}
            out["mpa"]["rates"].append(row)
            f = lambda r: f"{r['rate']:5.1%} of {r['n']:4d} ({r['stretches']} stretches)" if r["rate"] is not None else f"n={r['n']}"
            print(f"   {title:9s} {where_:20s} {e:6s}: no-take {f(row['no-take']):32s} open {f(row['open'])}")
    x = g[g.grp != "partly"].assign(no_take=lambda x: (x.grp == "no-take").astype(float), central=lambda x: (x.region == 2).astype(float), north=lambda x: (x.region == 3).astype(float))
    base = [c for c in ("temp_vs_normal", "temp_vs_normal_prior", "summer_usual", "neighbours_canopy", "years_low", "peak_before", "low_before", "log_ha") if key == "back" or c != "years_low"]
    for e, m in (("before", x.year < SPLIT), ("after", x.year >= SPLIT)):
        xx, cols = x[m], base + ["central", "north", "no_take"]
        est = np.exp(logit(xx, cols).coef_[0][-1] / xx.no_take.std())
        ix, boots = rows_by_block(xx), []
        for _ in range(BOOT):
            gg = resample(xx, ix)
            if gg.y.nunique() == 2 and gg.no_take.nunique() == 2:
                boots.append(np.exp(logit(gg, cols).coef_[0][-1] / gg.no_take.std()))
        out["mpa"][f"{key}_{e}"] = {"odds": r3(est), "ci": ci(boots), "n": int(len(xx))}
        print(f"   odds of having {title} for a no-take stretch against an open one, {e} {SPLIT}, with temperature, history and place allowed for: x{est:.2f} {ci(boots)}")
d2["island"] = island[d2.cell]
out["mpa"]["split"] = []
for key, title in (("low", "went low"), ("back", "came back")):
    g = at_risk(d2[d2.region == 1], key)
    for isl in (False, True):
        for e, m in (("before", g.year < SPLIT), ("after", g.year >= SPLIT)):
            row = {"move": key, "where": "islands" if isl else "mainland", "era": e}
            for grp in ("no-take", "open"):
                x = g[m & (g.island == isl) & (g.grp == grp)]
                row[grp] = {"n": int(len(x)), "rate": r3(x.y.mean()) if len(x) >= 8 else None, "stretches": int(x.cell.nunique())}
            out["mpa"]["split"].append(row)
            f = lambda r: f"{r['rate']:5.1%} of {r['n']:4d} ({r['stretches']} stretches)" if r["rate"] is not None else f"n={r['n']}"
            print(f"   Southern California {row['where']:8s} {title:9s} {e:6s}: no-take {f(row['no-take']):32s} open {f(row['open'])}")
out["mpa"]["share_low"] = []
for a, b in ((2004, 2013), (2014, 2018), (2019, last)):
    x = d2[d2.year.between(a, b)]
    row = {"from": a, "to": b, **{grp: r3((x[x.grp == grp].after == 1).mean()) for grp in ("no-take", "open", "partly")}}
    out["mpa"]["share_low"].append(row)
    print(f"   share of stretch-years low {a}-{b}: no-take {row['no-take']:.1%}, open {row['open']:.1%}, partly protected {row['partly']:.1%}")
s = dv[(dv.source == "statewide") & dv.status.isin(["mpa", "reference"]) & dv.year.between(2019, 2025)]
out["mpa"]["sites"] = []
for i in (1, 2, 3):
    row = {"region": NAMES[i]}
    for st in ("mpa", "reference"):
        x = s[(s.region == i) & (s.status == st)]
        row[st] = {"n": int(len(x)), "sites": int(x.site.nunique()), "urchins": r3(x.urchins.median()), "over_5": r3((x.urchins >= 5).mean()), "lobster_per_100m2": r3(x.lobster.mean() * 100)}
    out["mpa"]["sites"].append(row)
    print(f"   dive sites 2019-2025, {NAMES[i]:22s}: inside protected areas {row['mpa']['urchins']:.2f} urchins per m2 ({row['mpa']['over_5']:.0%} at 5+, lobster {row['mpa']['lobster_per_100m2']:.2f} per 100 m2, {row['mpa']['sites']} sites); "
          f"reference sites {row['reference']['urchins']:.2f} ({row['reference']['over_5']:.0%} at 5+, lobster {row['reference']['lobster_per_100m2']:.2f}, {row['reference']['sites']} sites)")

# ---- for the map: latest urchin density per stretch
recent = cy[cy.year >= 2022].groupby("cell").urchins.mean()
out["cells"] = {"urchins_recent": [r3(recent.get(c, np.nan)) for c in range(len(t.lat))], "no_take": [r3(v) for v in mpa.sort_values("cell").share_no_take]}
with open(sys.argv[5], "w") as f:
    json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
print(f"\nwrote {sys.argv[5]}")
