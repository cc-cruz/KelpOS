"""How much of each stretch's kelp lies inside a California marine protected area.

Boundaries: California Department of Fish and Wildlife, "California Marine Protected Areas [ds582]" (GeoJSON, WGS84).
Every 30 m kelp pixel is tested against every protected area (even-odd ray casting; holes and multi-part areas are
handled by running the rule across all rings). No-take means a State Marine Reserve, a no-take State Marine
Conservation Area or a Federal Marine Reserve. The file carries no start dates: the network was in place coast-wide by
the end of 2012 (Channel Islands 2003, central coast 2007, north-central 2010, south coast and north coast 2012).

usage: build_mpa.py KELP.nc CELLS.nc MPA.geojson OUT.csv
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, netCDF4 as nc
from kelp_table import load

CELL = 0.05
NO_TAKE = {"SMR", "SMCA (No-Take)", "FMR"}
key = lambda la, lo: np.floor(la / CELL).astype(np.int64) * 100000 + np.floor(lo / CELL).astype(np.int64) + 50000

t = load(sys.argv[2])
ds = nc.Dataset(sys.argv[1]); ds.set_auto_maskandscale(False)
lat, lon = np.asarray(ds["latitude"][:], float), np.asarray(ds["longitude"][:], float)
ok = np.isfinite(lat) & np.isfinite(lon)
lat, lon = lat[ok], lon[ok]
where = pd.Series(np.arange(len(t.lat)), index=key(t.lat, t.lon))
cell = where.reindex(key(lat, lon)).values                       # stretch of each pixel, NaN if its cell was dropped
keep = np.isfinite(cell)
lat, lon, cell = lat[keep], lon[keep], cell[keep].astype(int)
assert (np.bincount(cell, minlength=len(t.lat)) == t.npx).all(), "pixel counts do not match the modelling table"


def inside(px, py, rings):
    hit = np.zeros(len(px), bool)
    for ring in rings:
        r = np.asarray(ring, float)
        x1, y1, x2, y2 = r[:-1, 0], r[:-1, 1], r[1:, 0], r[1:, 1]
        for a, b, c, d in zip(x1, y1, x2, y2):
            if b != d:
                hit ^= ((b > py) != (d > py)) & (px < (c - a) * (py - b) / (d - b) + a)
    return hit


any_mpa, no_take, name = np.zeros(len(lat), bool), np.zeros(len(lat), bool), np.full(len(lat), "", dtype=object)
for f in json.load(open(sys.argv[3]))["features"]:
    g, p = f["geometry"], f["properties"]
    polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
    rings = [r for poly in polys for r in poly]
    xy = np.concatenate([np.asarray(r, float) for r in rings])
    box = np.where((lon >= xy[:, 0].min()) & (lon <= xy[:, 0].max()) & (lat >= xy[:, 1].min()) & (lat <= xy[:, 1].max()))[0]
    if len(box) == 0 or p["Type"] == "Special Closure":
        continue
    hit = box[inside(lon[box], lat[box], rings)]
    any_mpa[hit] = True
    name[hit] = p["NAME"]
    if p["Type"] in NO_TAKE:
        no_take[hit] = True

n = np.bincount(cell, minlength=len(t.lat))
top = pd.DataFrame({"cell": cell, "name": name})[name != ""].groupby("cell").name.agg(lambda s: s.value_counts().index[0])
out = pd.DataFrame({"cell": np.arange(len(t.lat)), "lat": t.lat.round(4), "lon": t.lon.round(4), "region": t.region,
                    "share_protected": (np.bincount(cell, weights=any_mpa, minlength=len(n)) / n).round(4),
                    "share_no_take": (np.bincount(cell, weights=no_take, minlength=len(n)) / n).round(4)})
out["main_area"] = out.cell.map(top).fillna("")
out.to_csv(sys.argv[4], index=False)
ca = out[(out.lat > 32.53) & (out.lat < 42.0)]
print(f"wrote {sys.argv[4]}: {any_mpa.mean():.1%} of kelp pixels inside a protected area, {no_take.mean():.1%} inside a no-take area")
print(f"California stretches: {len(ca)}; at least half no-take: {(ca.share_no_take >= .5).sum()}; some no-take: {(ca.share_no_take > 0.05).sum()}; none: {(ca.share_protected <= 0.05).sum()}")
print(ca.assign(grp=np.where(ca.share_no_take >= .5, "half+ no-take", np.where(ca.share_protected > .05, "partly protected", "open"))).groupby(["region", "grp"]).size().unstack(fill_value=0).to_string())
