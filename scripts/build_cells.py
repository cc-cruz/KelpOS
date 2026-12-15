"""Build the modelling table: kelp canopy and sea-temperature features on a grid of coastal cells, by quarter.

Kelp: the 30 m pixels are gathered into cells of CELL degrees. A cell's canopy in a quarter is the summed canopy area
of its observed pixels, scaled up by the share observed; quarters with under MIN_SEEN observed are left missing.

Temperature: each cell takes the nearest ocean cell of NOAA OISST (0.25 degree, daily). The day-of-year climatology
and the 90th/10th percentile thresholds come from CLIM only (the training years), with an 11-day window smoothed over
31 days, after Hobday et al. 2016. A heatwave day is a day above the 90th percentile within a run of 5 or more.

usage: build_cells.py KELP.nc SST_DIR OUT.nc
"""
import sys, glob
import numpy as np, pandas as pd, xarray as xr, netCDF4 as nc

CELL = 0.05           # degrees: about 5.5 km north-south
MIN_PIXELS = 100      # kelp pixels a cell needs (9 hectares of habitat)
MIN_SEEN = 0.7        # share of a cell's pixels that must be observed in a quarter
CLIM = (1984, 2013)   # years the temperature climatology and thresholds are taken from

# ---- kelp canopy per cell and quarter
ds = nc.Dataset(sys.argv[1]); ds.set_auto_maskandscale(False)
lat, lon = ds["latitude"][:], ds["longitude"][:]
year, quarter = ds["year"][:].astype(int), ds["quarter"][:].astype(int)
ok = np.isfinite(lat) & np.isfinite(lon)
lat, lon = lat[ok], lon[ok]
key = np.floor(lat / CELL).astype(np.int64) * 100000 + np.floor(lon / CELL).astype(np.int64) + 50000
_, inv, counts = np.unique(key, return_inverse=True, return_counts=True)
n, T = len(counts), len(year)
clat = np.bincount(inv, weights=lat) / counts
clon = np.bincount(inv, weights=lon) / counts
area = ds["area"][:][:, ok]
canopy = np.full((n, T), np.nan)
seen = np.zeros((n, T))
for t in range(T):
    a = area[t]
    seen[:, t] = np.bincount(inv, weights=(a >= 0), minlength=n) / counts
    total = np.bincount(inv, weights=np.where(a > 0, a, 0), minlength=n)
    canopy[:, t] = np.where(seen[:, t] >= MIN_SEEN, total / np.maximum(seen[:, t], 1e-9), np.nan)
del area
big = counts >= MIN_PIXELS
print(f"kelp: {ok.sum()} pixels in {n} cells; {big.sum()} cells have at least {MIN_PIXELS} pixels and hold {counts[big].sum() / counts.sum():.1%} of pixels")
canopy, seen, clat, clon, counts = canopy[big], seen[big], clat[big], clon[big], counts[big]
n = len(counts)

# ---- daily sea surface temperature at ocean cells
sst = xr.concat([xr.open_dataset(f)["sst"].load() for f in sorted(glob.glob(sys.argv[2] + "/oisst_*.nc"))], dim="time")
days = sst.time.to_index()
slat, slon = np.meshgrid(sst.lat.values, sst.lon.values - 360, indexing="ij")
grid = sst.values.reshape(len(days), -1)
ocean = np.isfinite(grid).all(axis=0)
grid, slat, slon = grid[:, ocean], slat.ravel()[ocean], slon.ravel()[ocean]
print(f"sst: {len(days)} days {days[0].date()} to {days[-1].date()}, {ocean.sum()} ocean cells")

doy = days.day_of_year.values
train = (days.year >= CLIM[0]) & (days.year <= CLIM[1])
mean = np.empty((367, grid.shape[1]), np.float32); hi = np.empty_like(mean); lo = np.empty_like(mean)
for d in range(1, 367):
    gap = np.abs(doy - d); near = train & (np.minimum(gap, 366 - gap) <= 5)
    w = grid[near]
    mean[d], hi[d], lo[d] = w.mean(axis=0), np.percentile(w, 90, axis=0), np.percentile(w, 10, axis=0)

def smooth(x, width=31):  # moving average round the year
    core = x[1:]
    pad = np.concatenate([core[-(width // 2):], core, core[:width // 2]])
    c = np.cumsum(np.concatenate([np.zeros((1, x.shape[1]), np.float64), pad]), axis=0)
    out = x.copy(); out[1:] = (c[width:] - c[:-width]) / width
    return out

mean, hi, lo = smooth(mean), smooth(hi), smooth(lo)

def in_runs(flag, least=5):  # days that sit in a run of `least` or more
    def ending(f):
        c = np.cumsum(f, axis=0)
        return c - np.maximum.accumulate(np.where(~f, c, 0), axis=0)
    length = ending(flag) + ending(flag[::-1])[::-1] - 1
    return flag & (length >= least)

anom = grid - mean[doy]
hot = in_runs(grid > hi[doy])
cold = in_runs(grid < lo[doy])
excess = np.where(hot, grid - hi[doy], 0)

names = ["sst_mean", "sst_max", "sst_min", "sst_anom", "mhw_days", "mhw_degree_days", "cold_days"]
feats = {k: np.full((grid.shape[1], T), np.nan, np.float32) for k in names}
dq = (days.month.values - 1) // 3 + 1
for t in range(T):
    m = (days.year.values == year[t]) & (dq == quarter[t])
    if m.sum() < 80:
        continue
    g = grid[m]
    feats["sst_mean"][:, t], feats["sst_max"][:, t], feats["sst_min"][:, t] = g.mean(0), g.max(0), g.min(0)
    feats["sst_anom"][:, t] = anom[m].mean(0)
    feats["mhw_days"][:, t] = hot[m].sum(0)
    feats["mhw_degree_days"][:, t] = excess[m].sum(0)
    feats["cold_days"][:, t] = cold[m].sum(0)

# ---- nearest ocean cell for each kelp cell
dx = (clon[:, None] - slon[None, :]) * np.cos(np.radians(clat))[:, None]
dy = clat[:, None] - slat[None, :]
dist = np.hypot(dx, dy) * 111.2
nearest = dist.argmin(axis=1)
far = dist.min(axis=1)
print(f"nearest ocean cell: median {np.median(far):.0f} km, max {far.max():.0f} km")

out = xr.Dataset(
    {"canopy_m2": (("cell", "time"), canopy.astype(np.float32)), "seen": (("cell", "time"), seen.astype(np.float32)),
     "n_pixels": ("cell", counts.astype(np.int32)), "sst_km": ("cell", far.astype(np.float32)),
     **{k: (("cell", "time"), v[nearest]) for k, v in feats.items()}},
    coords={"lat": ("cell", clat), "lon": ("cell", clon), "year": ("time", year), "quarter": ("time", quarter)},
    attrs={"cell_degrees": CELL, "min_pixels": MIN_PIXELS, "min_seen": MIN_SEEN, "climatology_years": f"{CLIM[0]}-{CLIM[1]}",
           "kelp_source": "SBC LTER knb-lter-sbc.74.35 (Bell, Cavanaugh, Siegel 2026), CC BY 4.0",
           "sst_source": "NOAA OISST v2.1 daily, via NOAA PSL"})
out.to_netcdf(sys.argv[3], encoding={k: {"zlib": True, "complevel": 4} for k in out.data_vars})
print(f"wrote {n} cells x {T} quarters; canopy observed in {np.isfinite(canopy).mean():.1%} of cell-quarters")
