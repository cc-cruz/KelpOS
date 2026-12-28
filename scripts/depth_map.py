"""Look up sea-floor depth in the boxes fetched by fetch_depth.py."""
import glob
import numpy as np

class DepthMap:
    def __init__(self, folder):
        self.box = {}
        for f in glob.glob(f"{folder}/box_*.npz"):
            i, j = f.rsplit("/", 1)[1][4:-4].split("_")
            self.box[int(i), int(j)] = f
    def at(self, lat, lon):
        """Depth in metres (down is positive) by bilinear interpolation; NaN outside the boxes."""
        lat, lon = np.asarray(lat, float), np.asarray(lon, float); out = np.full(lat.shape, np.nan)
        key = np.c_[np.floor(lat / .05), np.floor(lon / .05)].astype(int)
        for k, f in self.box.items():
            w = np.where((key[:, 0] == k[0]) & (key[:, 1] == k[1]))[0]
            if not len(w): continue
            with np.load(f) as b: z, y, x = b["z"].astype(float), b["lat"], b["lon"]
            z[z < -9000] = np.nan
            fy, fx = (lat[w] - y[0]) / (y[1] - y[0]), (lon[w] - x[0]) / (x[1] - x[0]); a, c = np.clip(fy.astype(int), 0, len(y) - 2), np.clip(fx.astype(int), 0, len(x) - 2); p, q = fy - a, fx - c
            out[w] = -(z[a, c] * (1 - p) * (1 - q) + z[a, c + 1] * (1 - p) * q + z[a + 1, c] * p * (1 - q) + z[a + 1, c + 1] * p * q)
        return out
