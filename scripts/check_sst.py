"""Sanity-check the downloaded OISST files: coverage, gaps, and a San Diego series."""
import sys, glob
import numpy as np, xarray as xr

files = sorted(glob.glob(sys.argv[1] + "/oisst_*.nc"))
ds = xr.concat([xr.open_dataset(f).load() for f in files], dim="time")
sst = ds["sst"].squeeze()
print("files", len(files), "| dims", dict(sst.sizes))
print("time", str(sst.time.values[0])[:10], "->", str(sst.time.values[-1])[:10])
days = (sst.time.values[-1] - sst.time.values[0]) / np.timedelta64(1, "D") + 1
print("expected days", int(days), "| got", sst.sizes["time"], "| duplicates", int(sst.time.to_index().duplicated().sum()))
print("lat", float(sst.lat.min()), float(sst.lat.max()), "| lon", float(sst.lon.min()), float(sst.lon.max()))
ocean = sst.isel(time=0).notnull()
print("ocean cells", int(ocean.sum()), "of", ocean.size)
print("overall range C", round(float(sst.min()), 2), round(float(sst.max()), 2))
# Nearest ocean cell to Point Loma (32.69N, 117.27W).
sd = sst.sel(lat=32.625, lon=360 - 117.375, method="nearest").load()
print("San Diego cell", float(sd.lat), float(sd.lon), "| missing days", int(sd.isnull().sum()))
annual = sd.groupby("time.year").mean()
for y in (1984, 1997, 2010, 2014, 2015, 2016, 2020, 2023, 2025):
    print(" ", y, round(float(annual.sel(year=y)), 2))
print("1984-2013 mean", round(float(sd.sel(time=slice("1984", "2013")).mean()), 2), "| 2014-2026 mean", round(float(sd.sel(time=slice("2014", "2026")).mean()), 2))
