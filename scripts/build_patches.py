"""Kelp canopy in 300 m patches, for questions finer than a 5 km stretch: how far is the nearest living kelp?

The 30 m pixels are gathered into squares of PATCH metres. Canopy in a quarter is the summed canopy of the observed
pixels, scaled up by the share observed, and left missing when under MIN_SEEN of the patch was seen (the same rule as
build_cells.py). Every patch is kept, including those outside the modelled stretches, because any bed can supply spores.

usage: build_patches.py KELP.nc CELLS.nc OUT.npz
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, netCDF4 as nc
from kelp_table import load

PATCH, CELL, MIN_SEEN, SLAB = 300.0, 0.05, 0.7, 4096 * 8
key = lambda la, lo: np.floor(la / CELL).astype(np.int64) * 100000 + np.floor(lo / CELL).astype(np.int64) + 50000

t = load(sys.argv[2])
ds = nc.Dataset(sys.argv[1]); ds.set_auto_maskandscale(False)
lat, lon = np.asarray(ds["latitude"][:], float), np.asarray(ds["longitude"][:], float)
ok = np.isfinite(lat) & np.isfinite(lon)
la, lo = np.where(ok, lat, 0), np.where(ok, lon, 0)
row = np.floor(la * 111200 / PATCH).astype(np.int64)
col = np.floor(lo * 111200 * np.cos(np.radians((row + .5) * PATCH / 111200)) / PATCH).astype(np.int64)
code = row * 1_000_000 + col + 500_000
code[~ok] = -1
ids, inv = np.unique(code, return_inverse=True)
P, T = len(ids), len(ds["year"])
npx = np.bincount(inv, minlength=P)
seen, total = np.zeros((P, T), np.int32), np.zeros((P, T), np.float64)
for a in range(0, len(lat), SLAB):                       # the file is chunked by pixel, so read it that way
    v, i = ds["area"][:, a:a + SLAB].T, inv[a:a + SLAB]
    np.add.at(seen, i, v >= 0)
    np.add.at(total, i, np.where(v > 0, v, 0))
share = seen / npx[:, None]
canopy = np.where(share >= MIN_SEEN, total / np.maximum(share, 1e-9), np.nan).astype(np.float32)
plat, plon = np.bincount(inv, weights=la) / npx, np.bincount(inv, weights=lo) / npx
good = ids >= 0
where = pd.Series(np.arange(len(t.lat)), index=key(t.lat, t.lon))
cell = where.reindex(key(plat, plon)).fillna(-1).astype(int).values      # stretch of each patch by its centre, -1 outside
np.savez_compressed(sys.argv[3], canopy=canopy[good], lat=plat[good], lon=plon[good], npx=npx[good], cell=cell[good],
                    year=np.asarray(ds["year"][:]), quarter=np.asarray(ds["quarter"][:]))
print(f"wrote {sys.argv[3]}: {good.sum()} patches, median {np.median(npx[good]):.0f} pixels, {(cell[good] >= 0).mean():.0%} inside a modelled stretch; canopy known in {np.isfinite(canopy[good]).mean():.0%}")
# the patches have to add back up to the stretches
tot = np.zeros((len(t.lat), T)); m = good & (cell >= 0)
np.add.at(tot, cell[m], np.nan_to_num(canopy[m]))
q = np.isfinite(t.z) & (t.z < 3)
print("rank check against the stretch table:", round(float(np.corrcoef(tot[q], (t.z * t.scale[:, None])[q])[0, 1]), 4))
