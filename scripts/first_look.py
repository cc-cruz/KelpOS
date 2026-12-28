"""First look: kelp canopy area by region and year, next to sea surface temperature.

For each region and quarter, canopy area is summed over the pixels observed that quarter and scaled up by the share
of the region's kelp pixels that were observed (pixels that ever held canopy). Quarters with under 70% observed are
dropped. The yearly figure is the largest quarter, the usual way canopy is summarised, since kelp peaks seasonally.

usage: first_look.py KELP.nc SST_DIR OUT.csv
"""
import sys, glob
import numpy as np, pandas as pd, xarray as xr, netCDF4 as nc

REGIONS = {  # name: (lat min, lat max, lon min, lon max, SST cell lat, SST cell lon east)
    "San Diego (Pt Loma, La Jolla)": (32.60, 32.90, -117.40, -117.20, 32.625, 242.625),
    "Santa Barbara mainland": (34.38, 34.48, -120.47, -119.50, 34.375, 240.125),
    "Monterey Peninsula": (36.50, 36.66, -122.00, -121.85, 36.625, 237.875),
    "Sonoma-Mendocino": (38.30, 39.80, -124.10, -123.00, 38.875, 236.125),
    "Baja (Ensenada-El Rosario)": (30.00, 31.90, -116.80, -115.70, 31.125, 243.125),
}

ds = nc.Dataset(sys.argv[1]); ds.set_auto_maskandscale(False)
lat, lon = ds["latitude"][:], ds["longitude"][:]
year, quarter = ds["year"][:], ds["quarter"][:]
area = ds["area"][:]  # m2 of canopy per 900 m2 pixel, -1 where not observed

sst = xr.concat([xr.open_dataset(f).load() for f in sorted(glob.glob(sys.argv[2] + "/oisst_*.nc"))], dim="time")["sst"]

rows = []
for name, (la0, la1, lo0, lo1, slat, slon) in REGIONS.items():
    inside = (lat >= la0) & (lat <= la1) & (lon >= lo0) & (lon <= lo1)
    a = area[:, inside]
    kelp = (a > 0).any(axis=0)  # pixels that ever held canopy
    a = a[:, kelp]
    seen = (a >= 0).mean(axis=1)
    total = np.where(a > 0, a, 0).sum(axis=1) / np.maximum(seen, 1e-9) / 1e6  # km2, scaled for unobserved pixels
    q = pd.DataFrame({"year": year, "quarter": quarter, "km2": total, "seen": seen})
    q.loc[q.seen < 0.7, "km2"] = np.nan
    cell = sst.sel(lat=slat, lon=slon, method="nearest").to_series()
    t = cell.groupby(cell.index.year).mean()
    hot = cell.groupby(cell.index.year).max()
    for y, g in q.groupby("year"):
        rows.append({"region": name, "year": int(y), "canopy_km2_max": g.km2.max(), "quarters_used": int(g.km2.notna().sum()),
                     "sst_mean_c": float(t.get(y, np.nan)), "sst_max_c": float(hot.get(y, np.nan))})
    print(f"{name}: {int(inside.sum())} pixels in box, {int(kelp.sum())} ever held kelp, quarters dropped {int((q.seen < 0.7).sum())} of {len(q)}")

out = pd.DataFrame(rows)
out.to_csv(sys.argv[3], index=False)
wide = out.pivot(index="year", columns="region", values="canopy_km2_max").round(2)
print(wide.to_string())
print()
for name in REGIONS:
    r = out[out.region == name].set_index("year")
    c = r.canopy_km2_max
    # Rank correlation, done by hand so scipy is not needed.
    rank_corr = lambda x, y: (lambda d: d.x.rank().corr(d.y.rank()))(pd.DataFrame({"x": x, "y": y}).dropna())
    same = rank_corr(c, r.sst_mean_c)
    lag = rank_corr(c, r.sst_mean_c.shift(1))
    early, late = c.loc[1984:2013].mean(), c.loc[2014:2026].mean()
    print(f"{name}: mean max canopy 1984-2013 {early:.2f} km2, 2014-2026 {late:.2f} km2 ({late / early - 1:+.0%}); rank corr with SST same year {same:+.2f}, prior year {lag:+.2f}")
