"""The modelling table as arrays: the cells kept for analysis, ordered south to north, canopy on each cell's own scale.

Shared by the dashboard and the analyses so that they always use the same cells in the same order.
"""
import types
import numpy as np, xarray as xr

SPLIT, CAP = 2014, 3.0
REGIONS = [("Baja California", -90, 32.53), ("Southern California", 32.53, 34.45), ("Central California", 34.45, 37.8),
           ("Northern California", 37.8, 42.0), ("Oregon and Washington", 42.0, 90)]


def load(path):
    ds = xr.open_dataset(path)
    year, quarter = ds.year.values, ds.quarter.values
    canopy = ds.canopy_m2.values
    train_t = year < SPLIT
    enough = np.isfinite(canopy[:, train_t]).sum(1, keepdims=True) >= 40
    scale = np.nanpercentile(np.where(enough, canopy[:, train_t], np.nan), 95, axis=1)
    good = np.isfinite(scale) & (scale >= 0.02 * ds.n_pixels.values * 900)
    pick = np.where(good)[0][np.argsort(ds.lat.values[good])]                      # south to north
    t = types.SimpleNamespace(year=year, quarter=quarter, train_t=train_t, cells_all=int(len(good)))
    t.lat, t.lon, t.npx, t.scale, t.sst_km = (v[pick] for v in (ds.lat.values, ds.lon.values, ds.n_pixels.values, scale, ds.sst_km.values))
    t.z = np.minimum(canopy[pick] / t.scale[:, None], CAP)                         # 1.0 = the cell's good year before SPLIT
    t.anom, t.mhw, t.mhw_dd = ds.sst_anom.values[pick], ds.mhw_days.values[pick], ds.mhw_degree_days.values[pick]
    t.sst, t.sst_max = ds.sst_mean.values[pick], ds.sst_max.values[pick]
    t.cold = ds.cold_days.values[pick]
    t.region = np.array([next(i for i, (_, a, b) in enumerate(REGIONS) if a <= la < b) for la in t.lat])
    t.years = np.arange(year.min(), year.max() + 1)
    t.peak = np.full((len(pick), len(t.years)), np.nan)                            # yearly peak, needs 3 observed quarters
    for j, y in enumerate(t.years):
        m = year == y
        seen = np.isfinite(t.z[:, m]).sum(1)
        t.peak[:, j] = np.where(seen >= min(3, m.sum()), np.nanmax(np.where(np.isfinite(t.z[:, m]), t.z[:, m], -1), axis=1), np.nan)
    return t


def window(t, a, b, least):
    """Mean yearly peak over years a..b, for cells with at least `least` usable years."""
    m = (t.years >= a) & (t.years <= b)
    n = np.isfinite(t.peak[:, m]).sum(1)
    total = np.nansum(t.peak[:, m], axis=1)
    return np.where(n >= least, total / np.maximum(n, 1), np.nan)
