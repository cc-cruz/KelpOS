"""Build the research dashboard: dashboard/index.html, a single page with its data embedded.

Reads the modelling table, the baseline scores and the resilience, low-state, urchin, mainland, young-kelp, depth-from-space, urchin-clearing, light, recovery, attack, window, stuck-reef, prediction, storm and forecast results, and writes them into
dashboard/template.html in place of __DATA__.

usage: make_dashboard.py CELLS.nc BASELINES.csv RESILIENCE.json LOW_STATE.json URCHINS.json MAINLAND.json YOUNG.json DEEP_CANOPY.json CLEARING.json LIGHT.json LIGHT_DEPTH.json RECOVERY.json LOW_KELPS.json BREAK_IT.json WINDOW.json STUCK.json WHICH_RETURN.json STORMS.json FORECAST.json FORECAST_AFTER.json FORECAST.csv TEMPLATE.html OUT.html
"""
import os, sys, json, hashlib, datetime, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from kelp_table import load, window, REGIONS, SPLIT

warnings.simplefilter("ignore", RuntimeWarning)      # all-missing rows give NaN, which is what we want
WINDOWS = {"base": (2004, 2013, 6), "during": (2014, 2016, 2), "after": (2017, 2022, 4), "recent": (2023, 2026, 2)}

t = load(sys.argv[1])
year, quarter, z = t.year, t.quarter, t.z
C, T = z.shape
level = {k: window(t, *v) for k, v in WINDOWS.items()}
heat_q = (year >= 2014) & (year <= 2016)
heat_days = t.mhw[:, heat_q].sum(1)
heat_anom = t.anom[:, heat_q].mean(1)
summer = t.sst[:, t.train_t & (quarter == 3)].mean(1)
clim = np.stack([np.nanmean(z[:, t.train_t & (quarter == q)], axis=1) for q in (1, 2, 3, 4)], axis=1)

b = pd.read_csv(sys.argv[2])
b = b[b.period == "2014 on"]
names = {"All regions": "All regions", "Baja": REGIONS[0][0], "Southern California": REGIONS[1][0], "Central California": REGIONS[2][0],
         "Northern California": REGIONS[3][0], "Oregon-Washington": REGIONS[4][0]}
models = ["last_year", "linear", "persistence", "temperature", "climatology"]
scores = {names[r]: {m: [round(float(g[(g.model == m) & (g.horizon_q == h)].mae.iloc[0]), 3) for h in (1, 2, 3, 4)] for m in models}
          for r, g in b.groupby("region")}

with open(sys.argv[3]) as f:
    res = json.load(f)
per_cell = res.pop("cells")
assert len(per_cell["warm_q"]) == C, "resilience results are for a different set of cells: rerun resilience.py"
with open(sys.argv[4]) as f:
    low = json.load(f)
stuck = low.pop("cells")["years_low"]
assert len(stuck) == C, "low-state results are for a different set of cells: rerun low_state.py"
with open(sys.argv[5]) as f:
    urch = json.load(f)
dive = urch.pop("cells")
assert len(dive["no_take"]) == C, "urchin results are for a different set of cells: rerun urchins.py"
with open(sys.argv[6]) as f:
    mainland = json.load(f)
with open(sys.argv[7]) as f:
    young = json.load(f)
with open(sys.argv[8]) as f:
    space = json.load(f)
with open(sys.argv[9]) as f:
    clearing = json.load(f)
with open(sys.argv[10]) as f:
    light = json.load(f)
with open(sys.argv[11]) as f:
    light_depth = json.load(f)
with open(sys.argv[12]) as f:
    recovery = json.load(f)
with open(sys.argv[13]) as f:
    low_kelps = json.load(f)
with open(sys.argv[14]) as f:
    break_it = json.load(f)
with open(sys.argv[15]) as f:
    window = json.load(f)
with open(sys.argv[16]) as f:
    stuck_reefs = json.load(f)
with open(sys.argv[17]) as f:
    which_return = json.load(f)
with open(sys.argv[18]) as f:
    storms = json.load(f)
with open(sys.argv[19]) as f:
    forecast = json.load(f)
with open(sys.argv[20]) as f:
    forecast["after"] = json.load(f)
ahead = pd.read_csv(sys.argv[21])                                            # the dated forecasts, matched to stretches by position
where = {(round(a * 1e4), round(b * 1e4)): i for i, (a, b) in enumerate(zip(t.lat.tolist(), t.lon.tolist()))}
nxt = [[None] * 4 for _ in range(C)]
for r in ahead.itertuples():
    nxt[where[(round(r.lat * 1e4), round(r.lon * 1e4))]][r.quarters_ahead - 1] = r.forecast
with open(sys.argv[21], "rb") as f:
    forecast["next"] = {"quarters": ahead.sort_values("quarters_ahead").quarter.unique().tolist(), "values": nxt, "n": len(ahead),
                        "file": os.path.basename(sys.argv[21]), "sha256": hashlib.sha256(f.read()).hexdigest()}


def ints(a, mult, missing=-1):
    return [missing if not np.isfinite(v) else int(round(v * mult)) for v in a.ravel()]


def num(v, nd=3):
    return None if not np.isfinite(v) else round(float(v), nd)


data = {
    "built": datetime.date.today().isoformat(),
    "counts": {"pixels": 593426, "quarters": int(T), "cells_all": t.cells_all, "cells": int(C), "days": 15685,
               "first": f"{int(year[0])} Q{int(quarter[0])}", "last": f"{int(year[-1])} Q{int(quarter[-1])}",
               "train_rows": 38037, "test_rows": 21277, "split": SPLIT, "observed": round(float(np.isfinite(z).mean()), 3)},
    "regions": [r[0] for r in REGIONS], "year": year.tolist(), "quarter": quarter.tolist(), "years": t.years.tolist(),
    "cells": [{"lat": num(t.lat[i]), "lon": num(t.lon[i]), "r": int(t.region[i]), "ha": num(t.npx[i] * 0.09, 1), "good_ha": num(t.scale[i] / 1e4, 1),
               "base": num(level["base"][i]), "during": num(level["during"][i]), "after": num(level["after"][i]), "recent": num(level["recent"][i]),
               "heat": int(heat_days[i]), "anom": num(heat_anom[i], 2), "warm": per_cell["warm_q"][i], "stuck": stuck[i], "urch": dive["urchins_recent"][i], "nt": dive["no_take"][i], "summer": num(summer[i], 1),
               "clim": [num(v, 2) for v in clim[i]]} for i in range(C)],
    "z": ints(z, 100), "anom": ints(t.anom, 10, -999), "mhw": ints(t.mhw, 1),
    "scores": scores, "models": models, "res": res, "low": low, "urch": urch, "main": mainland, "young": young, "storms": storms, "forecast": forecast, "space": space, "clearing": clearing, "light": light, "light_depth": light_depth, "recovery": recovery, "low_kelps": low_kelps, "break_it": break_it, "window": window, "stuck_reefs": stuck_reefs, "which_return": which_return,
}
with open(sys.argv[22]) as f:
    page = f.read().replace("__DATA__", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
with open(sys.argv[23], "w") as f:
    f.write(page)
print(f"wrote {sys.argv[23]}: {len(page) / 1e6:.2f} MB, {C} cells x {T} quarters")
