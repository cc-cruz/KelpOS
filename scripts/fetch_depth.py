"""Fetch sea-floor depth around Southern California kelp from NOAA's Coastal Relief Model, version 2 (1 arc-second, about
30 m, whole metres, heights above mean sea level, so the sea floor is negative). Only 0.05 degree boxes that hold kelp
pixels are asked for. Boxes already on disk are skipped, so a broken run can be repeated.

usage: fetch_depth.py KELP.nc OUT_DIR
"""
import sys, os, time, struct, urllib.request
import numpy as np, netCDF4 as nc

URL = "https://www.ngdc.noaa.gov/thredds/dodsC/crm/crm_socal_1as_vers2.nc.dods?Band1.Band1%5B{}:1:{}%5D%5B{}:1:{}%5D"
NORTH, WEST, STEP, NLAT, NLON, PAD = 36.99986111911, -123.00013888889, 0.00027777778, 21600, 25200, 4
out = sys.argv[2]; os.makedirs(out, exist_ok=True)
d = nc.Dataset(sys.argv[1]); la, lo = d["latitude"][:].data, d["longitude"][:].data
k = (la > 32.4) & (la < 34.6) & (lo > -120.7) & (lo < -117)
box = np.unique(np.c_[np.floor(la[k] / .05), np.floor(lo[k] / .05)].astype(int), axis=0)

def descending():
    with urllib.request.urlopen("https://www.ngdc.noaa.gov/thredds/dodsC/crm/crm_socal_1as_vers2.nc.ascii?lat%5B0:1:1%5D,lon%5B0:1:1%5D", timeout=90) as r:
        text = r.read().decode(); print(text[-160:].strip())
    return [float(v) for v in text.split("lat[2]")[1].split("lon")[0].split(",")]
a, b = descending(); down = b < a; lat0 = a
total = 0
for n, (i, j) in enumerate(box):
    path = f"{out}/box_{i}_{j}.npz"
    if os.path.exists(path): continue
    y = sorted(((v - lat0) / (-STEP if down else STEP)) for v in (i * .05, (i + 1) * .05)); x = [((j + s) * .05 - WEST - STEP / 2) / STEP for s in (0, 1)]
    y0, y1, x0, x1 = max(0, int(y[0]) - PAD), min(NLAT - 1, int(y[1]) + PAD), max(0, int(x[0]) - PAD), min(NLON - 1, int(x[1]) + PAD)
    for go in range(4):
        try:
            with urllib.request.urlopen(URL.format(y0, y1, x0, x1), timeout=120) as r: raw = r.read()
            break
        except OSError as e:
            print("retry", path, e); time.sleep(5 * (go + 1))
    else: sys.exit("gave up: run it again later")
    body = raw[raw.index(b"\nData:\n") + 7:]; ny, nx = y1 - y0 + 1, x1 - x0 + 1; size = struct.unpack(">I", body[:4])[0]
    assert size == ny * nx, (size, ny, nx)
    z = np.frombuffer(body[8:8 + 4 * size], ">i4").reshape(ny, nx).astype(np.int16)
    np.savez_compressed(path, z=z, lat=lat0 + (-STEP if down else STEP) * np.arange(y0, y1 + 1), lon=WEST + STEP / 2 + STEP * np.arange(x0, x1 + 1))
    total += len(raw)
    if n % 40 == 0: print(f"{n + 1} of {len(box)}, {total / 1e6:.1f} MB", flush=True)
print(f"done: {len(box)} boxes, {total / 1e6:.1f} MB received")
