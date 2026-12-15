"""What covers the reef at each dive site and year, from the statewide monitoring's point-contact and swath tables.

Point contact (doi:10.25494/P6/MLPA_kelpforest_upc.16): what lies under each metre mark of a 30 m line. Codes are
gathered into a few groups and given as a share of all cover points. Swath (doi:10.25494/P6/MLPA_kelpforest_swath.16):
counts of the larger seaweeds per 100 m2. Both CC BY 4.0. Tables are read in pieces.

DEPTH.csv holds the share of rock and of coralline turf by depth band, to check that divers were on the same ground.

usage: build_reef.py UPC.csv.gz SWATH.csv.gz SITE_TABLE.csv OUT.csv DEPTH.csv
"""
import sys
import numpy as np, pandas as pd

KEY = ["campus", "survey_year", "site"]
GROUP = {"sand": "BARSAN MUD SHELL", "bare_rock": "BARROC", "crusts": "CRUCOR ENCRED", "turf": "TURF DICTYOTALES SCUM DIOCHA", "coralline_turf": "ERECOR",
         "red_algae": "BRANCH ERECTRED LEAFY LACY BUSHY BUSHY00 SB00RED SC00RED SCSB99RED", "sargassum": "SARHOR SARMUT SARPAL SARSPP",
         "other_brown": "BROWN STEOSM STEDIOAD DESSPP EGRMEN DICSPP", "kelp_holdfast": "MACPYRHF LAMHOLD NERHOLD", "dead_holdfast": "DEADHOLD"}
group = {c: g for g, cs in GROUP.items() for c in cs.split()}
KELPS = {"PTECALAD": "pterygophora", "EISARBAD": "eisenia", "LAMFAR": "laminaria", "LAMSETAD": "laminaria", "LAMSPP": "laminaria", "NEOFIM": "neoagarum", "PELPOR": "pelagophycus",
         "SARHOR": "sargassum_horneri", "STEOSMAD": "stephanocystis", "MACPYRAD": "giant_kelp"}

parts, deep = [], []
text = {c: str for c in ("campus", "site", "zone", "transect", "category", "classcode")}
for c in pd.read_csv(sys.argv[1], usecols=KEY + ["zone", "depth", "category", "classcode", "count"], dtype=text, chunksize=400_000):
    c = c[c.category.isin(["COVER", "SUBSTRATE"]) & (c["count"] > 0)]
    c["what"] = np.where(c.category == "SUBSTRATE", np.where(c.classcode == "SAND", "sub_sand", "sub_rock"), c.classcode.map(group).fillna("animals"))
    parts.append(c.groupby(KEY + ["what"])["count"].sum())
    c["band"] = pd.cut(pd.to_numeric(c.depth, errors="coerce"), [0, 8, 14, 60], labels=["under 8", "8 to 14", "over 14"]).astype(object)
    deep.append(c.dropna(subset=["band"]).groupby(KEY + ["band", "what"])["count"].sum())
b = pd.concat(deep).groupby(level=list(range(5))).sum().unstack("what").fillna(0)
floor = b.sub_rock + b.sub_sand
pd.DataFrame({"rock": b.sub_rock / floor, "coralline_turf": b.coralline_turf / b[[v for v in b if not v.startswith("sub_")]].sum(axis=1)}).reset_index().rename(columns={"survey_year": "year"}).round(4).to_csv(sys.argv[5], index=False)
w = pd.concat(parts).groupby(level=list(range(4))).sum().unstack("what").fillna(0)
cover = [c for c in w.columns if not c.startswith("sub_")]
points = w[cover].sum(axis=1)
out = w[cover].div(points, axis=0).assign(sand_floor=w.sub_sand / (w.sub_sand + w.sub_rock), points=points)

parts, swum = [], set()
for c in pd.read_csv(sys.argv[2], usecols=KEY + ["zone", "transect", "classcode", "count", "depth"], dtype=text, chunksize=400_000):
    swum.update(c[KEY + ["zone", "transect"]].fillna("?").drop_duplicates().itertuples(index=False, name=None))
    c = c[c.classcode.isin(KELPS)]
    parts.append(c.assign(what=c.classcode.map(KELPS)).groupby(KEY + ["what"])["count"].sum())
n = pd.Series(1, index=pd.MultiIndex.from_tuples(swum, names=KEY + ["zone", "transect"])).groupby(KEY).sum()
k = pd.concat(parts).groupby(level=list(range(4))).sum().unstack("what").fillna(0)
k = k.div(n.reindex(k.index) * .6, axis=0).add_suffix("_100m2")                     # transects are 60 m2
k["understory_100m2"] = k[[f"{v}_100m2" for v in ("pterygophora", "eisenia", "laminaria", "neoagarum")]].sum(axis=1)
out = out.join(k, how="left").reset_index().rename(columns={"survey_year": "year"})
out["year"] = out.year.astype(int)
s = pd.read_csv(sys.argv[3], low_memory=False)
out = out.join(s.groupby("site")[["latitude", "longitude"]].mean().rename(columns={"latitude": "lat", "longitude": "lon"}), on="site").dropna(subset=["lat"])
out.round(4).to_csv(sys.argv[4], index=False)
print(f"wrote {sys.argv[4]}: {len(out)} site-years, {out.site.nunique()} sites, {out.year.min()}-{out.year.max()}; median {out.points.median():.0f} points a site")
