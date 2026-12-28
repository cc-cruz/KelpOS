"""Did low-growing kelps take over the deep reefs, and do reefs with more of them have fewer young giant kelps? Written after the
recovery tests, to check a cause Scripps scientists give for the stalled recovery. Not a comparison with 1998: no dive surveys here
reach back that far.

Low kelps are Laminaria, Pterygophora, Eisenia and Neoagarum, counted along the same 60 m2 swaths as giant kelp.

usage: low_kelps.py PLANTS_DEPTH.csv PLANTS.csv SWATH.csv.gz OUT.json
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from low_state import r3

LOW = ["LAMFAR", "LAMSETAD", "LAMSPP", "PTECALAD", "EISARBAD", "NEOFIM"]; KEY = ["survey_year", "site", "zone", "transect"]; BANDS = ["under 8", "8 to 14", "over 14"]
q = pd.read_csv(sys.argv[1]).join(pd.read_csv(sys.argv[2]).groupby("site")[["lat", "lon"]].mean(), on="site")
q = q[q.lat.between(32.4, 34.6) & ~((q.lat < 33.65) & (q.lon < -118)) & ~((q.lat < 34.15) & (q.lon < -119.2))]; sites = set(q.site)
s = pd.concat([c[c.site.isin(sites)] for c in pd.read_csv(sys.argv[3], usecols=KEY + ["classcode", "count", "depth"], dtype={c: str for c in ("site", "zone", "transect", "classcode")}, chunksize=400_000)])
s["band"] = pd.cut(pd.to_numeric(s.depth, errors="coerce"), [0, 8, 14, 60], labels=BANDS).astype(object); s = s.dropna(subset=["band"]); at = ["band", "site", "survey_year"]
n = s[KEY + ["band"]].drop_duplicates().groupby(at).size(); low = (s[s.classcode.isin(LOW)].groupby(at)["count"].sum().reindex(n.index).fillna(0) / (n * .6)).rename("low").reset_index().rename(columns={"survey_year": "year"})
m = q.merge(low, on=["band", "site", "year"]); m["area"] = np.select([m.lat < 33.2, m.lat < 33.95], ["San Diego County", "Los Angeles and Orange"], "Santa Monica and north"); out = {"areas": [], "links": []}
for (a, b), g in m.groupby(["area", "band"]):
    o, w = (g[g.year.between(*e)].groupby("site")[["low", "full", "young"]].mean() for e in ((2004, 2013), (2019, 2025))); i = o.index.intersection(w.index); out["areas"].append({"area": a, "band": b, "sites": len(i), "up": int((w.low[i] > o.low[i]).sum()), **{c: [r3(o[c][i].mean()), r3(w[c][i].mean())] for c in ("low", "full", "young")}}); print(out["areas"][-1])
d = m[m.band == "over 14"]; j = d.merge(d[["site", "year", "young"]].assign(year=lambda v: v.year - 1).rename(columns={"young": "next"}), on=["site", "year"])
for nm, g in (("all mainland", j), ("San Diego County", j[j.area == "San Diego County"])):
    within = lambda c: np.log(g[c] + .5) - np.log(g[c] + .5).groupby(g.site).transform("mean"); r, p = spearmanr(within("low"), within("next")); out["links"].append({"name": nm, "pairs": len(g), "r": r3(float(r)), "p": r3(float(p))}); print(out["links"][-1])
with open(sys.argv[4], "w") as f: json.dump(out, f, separators=(",", ":"), default=lambda o: o.item())
