"""Baselines for forecasting kelp canopy one to four quarters ahead.

Everything is fitted on targets before SPLIT and scored on targets from SPLIT on, so the 2014-16 marine heatwave and
what followed are never seen in fitting. Canopy is scaled per cell by the 95th percentile of its own training
quarters, so 1.0 is about a cell's good-year canopy; scaled values are capped at CAP.

Baselines, all scored on the same rows:
  persistence     canopy stays what it is now
  climatology     the cell's training mean for that quarter of the year
  last_year       the same quarter one year before the target
  temperature     per-region least squares on the climatology and lagged temperature only (no canopy history)
  linear          the same plus current canopy and same-quarter-last-year canopy

usage: baselines.py CELLS.nc OUT.csv
"""
import sys
import numpy as np, pandas as pd, xarray as xr

SPLIT, CAP = 2014, 3.0
REGIONS = [("Baja", -90, 32.53), ("Southern California", 32.53, 34.45), ("Central California", 34.45, 37.8),
           ("Northern California", 37.8, 42.0), ("Oregon-Washington", 42.0, 90)]

ds = xr.open_dataset(sys.argv[1])
year, quarter = ds.year.values, ds.quarter.values
canopy = ds.canopy_m2.values
train_t = year < SPLIT
scale = np.nanpercentile(np.where(np.isfinite(canopy[:, train_t]).sum(1, keepdims=True) >= 40, canopy[:, train_t], np.nan), 95, axis=1)
good = np.isfinite(scale) & (scale >= 0.02 * ds.n_pixels.values * 900)
print(f"cells: {len(scale)} total, {good.sum()} kept (at least 40 observed training quarters and a 95th-percentile canopy of 2% cover or more)")
lat = ds.lat.values[good]
raw = canopy[good] / scale[good, None]
print(f"scaled canopy above the cap of {CAP}: {np.nanmean(raw > CAP):.2%} of observed cell-quarters")
z = np.minimum(raw, CAP)
C, T = z.shape
region = np.array([next(i for i, (_, a, b) in enumerate(REGIONS) if a <= la < b) for la in lat])

clim = np.stack([np.nanmean(z[:, train_t & (quarter == q)], axis=1) for q in (1, 2, 3, 4)], axis=1)  # (cell, 4)
anom, mhw, cold = (ds[k].values[good] for k in ("sst_anom", "mhw_days", "cold_days"))

def lagged(x, t, k):  # mean over the k quarters ending at t
    return np.mean([x[:, t - i] for i in range(k)], axis=0)

rows = []
for h in (1, 2, 3, 4):
    parts = []
    for t in range(3, T - h):
        tt = t + h
        f = {"cell": np.arange(C), "region": region, "target_year": np.full(C, year[tt]), "y": z[:, tt],
             "now": z[:, t], "last_year": z[:, tt - 4], "clim": clim[:, quarter[tt] - 1],
             "a0": anom[:, t], "a1": anom[:, t - 1], "a2": anom[:, t - 2], "a3": anom[:, t - 3],
             "mhw4": lagged(mhw, t, 4), "cold4": lagged(cold, t, 4)}
        parts.append(pd.DataFrame(f))
    d = pd.concat(parts, ignore_index=True).dropna()
    d["clim_x_anom"] = d.clim * (d.a0 + d.a1 + d.a2 + d.a3) / 4
    d["clim_x_mhw"] = d.clim * d.mhw4
    temp = ["clim", "a0", "a1", "a2", "a3", "mhw4", "cold4", "clim_x_anom", "clim_x_mhw"]
    full = temp + ["now", "last_year"]
    is_train = d.target_year < SPLIT
    pred = {"persistence": d.now.values, "climatology": d.clim.values, "last_year": d.last_year.values}
    for name, cols in (("temperature", temp), ("linear", full)):
        p = np.full(len(d), np.nan)
        for r in range(len(REGIONS)):
            m = (d.region == r).values
            if (m & is_train).sum() < 200:
                continue
            X = np.column_stack([np.ones(m.sum()), d.loc[m, cols].values])
            beta, *_ = np.linalg.lstsq(X[is_train[m].values], d.y[m & is_train].values, rcond=None)
            p[m] = np.clip(X @ beta, 0, CAP)
        pred[name] = p
    test = ~is_train.values
    for period, pm in (("2014 on", test), ("2014-2016", test & (d.target_year <= 2016).values), ("2017 on", test & (d.target_year >= 2017).values)):
        for r, (rname, _, _) in list(enumerate(REGIONS)) + [(-1, ("All regions", 0, 0))]:
            m = pm & ((d.region == r).values if r >= 0 else True) & np.isfinite(pred["linear"])
            if m.sum() < 100:
                continue
            base = np.abs(d.y.values[m] - pred["climatology"][m]).mean()
            for name, p in pred.items():
                e = d.y.values[m] - p[m]
                rows.append({"horizon_q": h, "period": period, "region": rname, "model": name, "n": int(m.sum()), "cells": int(d.cell[m].nunique()),
                             "mae": np.abs(e).mean(), "rmse": np.sqrt((e ** 2).mean()), "bias": -e.mean(), "skill_vs_clim": 1 - np.abs(e).mean() / base})
    # Is the linear model's edge over last_year real? Resample whole cells (errors within a cell are not independent).
    m = test & np.isfinite(pred["linear"])
    per = pd.DataFrame({"cell": d.cell.values[m], "lin": np.abs(d.y.values[m] - pred["linear"][m]), "ly": np.abs(d.y.values[m] - pred["last_year"][m])}).groupby("cell").sum().values
    rng = np.random.default_rng(0)
    draws = per[rng.integers(0, len(per), (2000, len(per)))].sum(axis=1)
    lo95, hi95 = np.percentile(1 - draws[:, 0] / draws[:, 1], [2.5, 97.5])
    print(f"horizon {h}: {int(is_train.sum())} training rows, {int(test.sum())} test rows; linear vs last_year MAE change {-(1 - per[:, 0].sum() / per[:, 1].sum()):+.1%} (95% interval {-hi95:+.1%} to {-lo95:+.1%}, resampling cells)")

out = pd.DataFrame(rows)
out.to_csv(sys.argv[2], index=False)
pd.set_option("display.width", 200)
print("\nMean absolute error, test period 2014 on (scaled canopy; lower is better)")
print(out[out.period == "2014 on"].pivot_table(index=["region", "horizon_q"], columns="model", values="mae")[["persistence", "last_year", "climatology", "temperature", "linear"]].round(3).to_string())
print("\nBias (prediction minus truth), all regions")
print(out[(out.region == "All regions")].pivot_table(index=["period", "horizon_q"], columns="model", values="bias")[["persistence", "last_year", "climatology", "temperature", "linear"]].round(3).to_string())
