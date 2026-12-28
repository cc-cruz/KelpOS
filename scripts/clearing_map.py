"""Give kelp pixels off Palos Verdes a label from the Bay Foundation's restoration map (Year 7 report, map A1): inside a
cleared block, or inside an urchin barren mapped in 2010 that was never cleared.

The map has no coordinates, so it is placed by fitting its coastline to the depth map's. Only the main panel is used. White
Point and Point Fermin are in small insets that cannot be placed well enough. Reads no canopy values.

usage: clearing_map.py REPORT_YEAR7.pdf KELP.nc DEPTH_DIR OUT.csv
"""
import os, sys, json, subprocess, tempfile, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, netCDF4 as nc
from scipy.optimize import minimize
from scipy.ndimage import distance_transform_edt
from depth_map import DepthMap

with tempfile.TemporaryDirectory() as tmp:
    subprocess.run(["pdftoppm", "-r", "170", "-f", "42", "-l", "42", sys.argv[1], tmp + "/m"], check=True)
    with open(glob.glob(tmp + "/m*.ppm")[0], "rb") as f: b = f.read()
w, h = (int(v) for v in b.split(maxsplit=4)[1:3]); m = np.frombuffer(b[-w * h * 3:], np.uint8).reshape(h, w, 3).astype(int)
near = lambda c, t: np.abs(m - np.array(c)).max(-1) <= t
R, G, B = m[..., 0], m[..., 1], m[..., 2]
panel = np.zeros((h, w), bool); panel[212:1150, 285:1592] = True; panel[200:565, 645:] = False; panel[560:885, 665:] = False; panel[885:912, 1120:] = False
land, text = near((255, 246, 218), 14), m.max(-1) < 110; cleared = (G > R + 25) & (G > B + 25) & panel; pink = near((254, 184, 188), 26) & panel
D = DepthMap(sys.argv[3]); X0, Y0, LAT0, LON0 = 625, 715, 33.752, -118.415; ky, kx = 110922., 111320 * np.cos(np.radians(33.75))
def place(q, x, y):
    s, a, dx, dy = q; u, v = (x - X0) * s, (Y0 - y) * s; return LAT0 + (u * np.sin(a) + v * np.cos(a) + dy) / ky, LON0 + (u * np.cos(a) - v * np.sin(a) + dx) / kx
def find(q, lat, lon):
    s, a, dx, dy = q; e, n = (lon - LON0) * kx - dx, (lat - LAT0) * ky - dy; return X0 + (e * np.cos(a) + n * np.sin(a)) / s, Y0 - (-e * np.sin(a) + n * np.cos(a)) / s
yy, xx = np.mgrid[212:1150:3, 285:1592:3]; ok = panel[yy, xx] & ~text[yy, xx] & ~((xx > 430) & (yy < 360)); L = land[yy, xx]
def cost(q):
    z = D.at(*(v.ravel() for v in place(q, xx, yy))).reshape(xx.shape); return np.mean(((np.where(np.isnan(z), 1., 1 / (1 + np.exp(np.clip(z * 1.5, -30, 30))))) - L)[ok] ** 2)
fit = min((minimize(cost, [3.6, 0, dx, dy], method="Nelder-Mead", options={"initial_simplex": np.array([[3.6, 0, dx, dy], [3.8, 0, dx, dy], [3.6, .04, dx, dy], [3.6, 0, dx + 70, dy], [3.6, 0, dx, dy + 70]]), "maxiter": 300}) for dx, dy in ((0, 0), (-50, 50), (60, -60))), key=lambda r: r.fun); q = fit.x
z = D.at(*(v.ravel() for v in place(q, xx, yy))).reshape(xx.shape); dem = np.isnan(z) | (z < 0); shore = (dem != L) & ok
off = np.maximum(distance_transform_edt(L), distance_transform_edt(~L))[shore] * 3 * q[0]
print(f"map placed: {q[0]:.2f} m per px, turned {np.degrees(q[1]):.1f} degrees; {shore.sum() / ok.sum():.1%} of the panel is on the wrong side of the shore, {np.median(off):.0f} m from it on average (middle), 90% within {np.percentile(off, 90):.0f} m")
print(f"cleared blocks on the map: {cleared.sum() * q[0] ** 2 / 4046.9:.1f} acres; the report's table adds to 42.5 for the same reefs")
# reefs, by place on the map (x0, x1, y0, y1)
REEFS = {"Resort Point": (290, 366, 278, 332), "North of Resort Point": (312, 394, 235, 318), "Honeymoon Cove": (366, 455, 300, 384), "Christmas Tree Cove": (412, 560, 376, 476), "Marguerite": (500, 600, 462, 662), "Underwater Arch Cove": (576, 655, 660, 752), "Hawthorne": (576, 655, 754, 815),
         "South of Hawthorne": (585, 660, 815, 903), "Point Vicente": (590, 716, 903, 1040), "Long Point": (700, 860, 1062, 1098), "Abalone Cove": (1190, 1462, 1060, 1150)}
d = nc.Dataset(sys.argv[2]); la, lo = d["latitude"][:].data, d["longitude"][:].data; k = np.where((la > 33.72) & (la < 33.785) & (lo > -118.45) & (lo < -118.36))[0]
x, y = find(q, la[k], lo[k]); xi, yi = np.round(x).astype(int), np.round(y).astype(int); inn = (xi > 285) & (xi < 1591) & (yi > 212) & (yi < 1149); k, x, y, xi, yi = k[inn], x[inn], y[inn], xi[inn], yi[inn]
half = int(round(15 / q[0])); S = lambda a: np.array([a[j - half:j + half + 1, i - half:i + half + 1].mean() for i, j in zip(xi, yi)])
t = pd.DataFrame({"pixel": k, "lat": la[k], "lon": lo[k], "depth": D.at(la[k], lo[k]).round(1), "cleared": S(cleared).round(2), "barren": S(pink | (cleared & near((150, 180, 80), 30))).round(2), "to_cleared_m": (distance_transform_edt(~cleared)[yi, xi] * q[0]).round(0)})
t["reef"] = ""
for n, (a, b_, c, e) in REEFS.items(): t.loc[(x >= a) & (x < b_) & (y >= c) & (y < e) & (t.reef == ""), "reef"] = n
t["group"] = np.select([t.cleared >= .5, (t.barren >= .5) & (t.to_cleared_m >= 30)], ["cleared", "barren"], ""); t.to_csv(sys.argv[4], index=False)
print(t[t.group != ""].groupby(["group", "reef"]).agg(pixels=("pixel", "size"), depth=("depth", "median"), shallowest=("depth", lambda v: v.quantile(.1)), deepest=("depth", lambda v: v.quantile(.9))).round(1))
