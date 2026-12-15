"""Giant kelp by plant size at each dive site and year, from the statewide monitoring's swath table.

Divers count every giant kelp plant over 1 m tall on 30 x 2 m strips and the stipes (fronds) each one has. Stipes stand in
for age: 1 to 4 is a young plant, 5 to 9 is growing, 10 or more is a full plant. Densities are per 100 m2 over every
strip swum, so a site with no kelp counts as zero. doi:10.25494/P6/MLPA_kelpforest_swath.16, CC BY 4.0.

Two extras: young, small (under 10 stipes) and full plants from odd and even strips separately (young0, young1 and so
on), which lets later steps correct for count noise, and DEPTH.csv with the same counts, and urchins, by strip depth.

usage: build_plants.py SWATH.csv.gz SITE_TABLE.csv OUT.csv DEPTH.csv
"""
import sys
import numpy as np, pandas as pd

KEY = ["campus", "survey_year", "site"]
text = {c: str for c in ("campus", "site", "zone", "transect", "classcode")}
kelp, urchins, swum = [], [], {}
for c in pd.read_csv(sys.argv[1], usecols=KEY + ["month", "day", "zone", "transect", "depth", "classcode", "count", "size"], dtype=text, chunksize=400_000):
    s = c[KEY + ["zone", "transect", "month", "day", "depth"]].copy(); s[["zone", "transect"]] = s[["zone", "transect"]].fillna("?")
    for r in s.drop_duplicates(KEY + ["zone", "transect"]).itertuples(index=False, name=None):
        swum.setdefault(r[:5], r[5:])
    kelp.append(c[(c.classcode == "MACPYRAD") & (c["count"] > 0)])
    urchins.append(c[c.classcode.isin(["STRPURAD", "MESFRAAD"]) & (c["count"] > 0)])
k = pd.concat(kelp); k["size"] = pd.to_numeric(k["size"], errors="coerce")
band = pd.cut(k["size"], [0, 2, 4, 9, 19, 1e5], labels=["n1_2", "n3_4", "n5_9", "n10_19", "n20"]).astype(object).where(k["size"].notna(), "unsized")
w = k.assign(band=band).groupby(KEY + ["band"])["count"].sum().unstack("band").fillna(0)
w["stipes"] = (k["size"] * k["count"]).groupby([k[c] for c in KEY]).sum()
t = pd.DataFrame([(*a, *b) for a, b in swum.items()], columns=KEY + ["zone", "transect", "month", "day", "depth"])
t["doy"] = t.month * 30.4 + t.day - 30.4
strip = KEY + ["zone", "transect"]
k[["zone", "transect"]] = k[["zone", "transect"]].fillna("?")
for c, m in (("young", k["size"] < 5), ("small", k["size"] < 10), ("full", k["size"] >= 10)):
    k[c] = k["count"] * m
t = t.sort_values(strip).merge(k.groupby(strip)[["young", "small", "full"]].sum().reset_index(), how="left", on=strip).fillna({"young": 0, "small": 0, "full": 0})
x = pd.concat(urchins); x[["zone", "transect"]] = x[["zone", "transect"]].fillna("?")
t = t.merge(x.groupby(strip)["count"].sum().rename("urchins").reset_index(), how="left", on=strip).fillna({"urchins": 0})
t["half"] = t.groupby(KEY).cumcount() % 2
half = t.groupby(KEY + ["half"])[["small", "full"]].mean().div(.6).unstack("half"); half.columns = [f"{a}{b}" for a, b in half.columns]
t["band"] = pd.cut(t.depth, [0, 8, 14, 60], labels=["under 8", "8 to 14", "over 14"]).astype(object)
deep = t.dropna(subset=["band"]).groupby(KEY + ["band"]).agg(strips=("half", "size"), young=("young", "mean"), small=("small", "mean"), full=("full", "mean"), urchins=("urchins", "mean"), depth=("depth", "mean"), doy=("doy", "median"))
deep["urchins"] /= 60
deep[["young", "small", "full"]] /= .6
deep.reset_index().rename(columns={"survey_year": "year"}).round(4).to_csv(sys.argv[4], index=False)
out = t.groupby(KEY).agg(strips=("transect", "size"), doy=("doy", "median"), depth=("depth", "mean")).join(w, how="left").join(half)
cols = [c for c in ("n1_2", "n3_4", "n5_9", "n10_19", "n20", "unsized", "stipes") if c in out]
out[cols] = out[cols].fillna(0).div(out.strips * .6, axis=0)
out["young"], out["growing"], out["full"] = out.n1_2 + out.n3_4, out.n5_9, out.n10_19 + out.n20
out["plants"] = out.young + out.growing + out.full + out.unsized
out = out.reset_index().rename(columns={"survey_year": "year"}); out["year"] = out.year.astype(int)
s = pd.read_csv(sys.argv[2], low_memory=False)
out = out.join(s.groupby("site")[["latitude", "longitude"]].mean().rename(columns={"latitude": "lat", "longitude": "lon"}), on="site").dropna(subset=["lat"])
out.round(4).to_csv(sys.argv[3], index=False)
print(f"wrote {sys.argv[3]}: {len(out)} site-years, {out.site.nunique()} sites, {out.year.min()}-{out.year.max()}; plants without a size {out.unsized.sum() / out.plants.sum():.2%}")
