"""Diver surveys per site and year: densities of urchins, their predators and kelp.

Two open sources, both CC BY 4.0 and both on DataONE:
  - the statewide kelp-forest monitoring of California's protected-area network (PISCO at UC Santa Cruz and UC Santa
    Barbara, the Vantuna Research Group, Cal Poly Humboldt): doi:10.25494/P6/MLPA_kelpforest.16, surveys 1999-2025
  - Reef Check California: doi:10.25494/P6BK5F, surveys 2006-2022

Both count large invertebrates along 2 m x 30 m (60 m2) transects, about six per site each summer. Dense urchins are
counted on part of the transect and scaled up; the statewide table already holds the scaled count, and Reef Check
records the distance covered. The big swath table is read in pieces so it never sits in memory whole.

usage: build_divers.py DIVERS_DIR OUT.csv
"""
import sys
import numpy as np, pandas as pd

D, OUT = sys.argv[1:3]
AREA = 60.0
CODES = {"STRPURAD": "purple", "MESFRAAD": "red", "PYCHEL": "sunflower_star", "PANINT": "lobster", "MACPYRAD": "giant_kelp", "NERLUE": "bull_kelp"}
KEY = ["campus", "survey_year", "site"]

# ---- statewide monitoring: sum counts per site and year, and count the transects swum
transects, sums, stipes = set(), {}, {}
text = {c: str for c in ("campus", "site", "zone", "transect", "classcode")}
for chunk in pd.read_csv(f"{D}/MLPA_kelpforest_swath.16.csv.gz", usecols=KEY + ["zone", "transect", "classcode", "count", "size"], dtype=text, chunksize=400_000):
    chunk = chunk.dropna(subset=["survey_year", "site"])
    transects.update(chunk[KEY + ["zone", "transect"]].fillna("?").drop_duplicates().itertuples(index=False, name=None))
    c = chunk[chunk.classcode.isin(CODES)]
    for k, v in c.groupby(KEY + ["classcode"])["count"].sum().items():
        sums[k] = sums.get(k, 0.0) + v
    k = c[c.classcode == "MACPYRAD"]
    for key, v in (k["count"] * k["size"].fillna(0)).groupby([k[c_] for c_ in KEY]).sum().items():
        stipes[key] = stipes.get(key, 0.0) + v
n = pd.Series(1, index=pd.MultiIndex.from_tuples(transects, names=KEY + ["zone", "transect"])).groupby(KEY).sum().rename("n_transects")
wide = pd.Series(sums).rename_axis(KEY + ["classcode"]).unstack("classcode").rename(columns=CODES)
state = pd.concat([n, wide], axis=1).fillna({c: 0.0 for c in CODES.values()})
for c in CODES.values():
    state[c] = state[c] / (state.n_transects * AREA) if c in state else 0.0          # per square metre
state["giant_kelp_stipes"] = pd.Series(stipes).rename_axis(KEY).reindex(state.index).fillna(0.0) / (state.n_transects * AREA)
state = state.reset_index().rename(columns={"survey_year": "year"})
state["year"] = state.year.astype(int)

sites = pd.read_csv(f"{D}/MLPA_kelpforest_site_table.16.csv", low_memory=False)
sites = sites[sites.method.str.contains("SWATH", na=False)].rename(columns={"survey_year": "year", "latitude": "lat", "longitude": "lon", "site_status": "status",
                                                                              "site_designation": "designation", "CA_MPA_Name_Short": "mpa_name"})
per_year = sites.drop_duplicates(["campus", "site", "year"])[["campus", "site", "year", "lat", "lon", "status", "designation", "mpa_name"]]
state = state.merge(per_year, on=["campus", "site", "year"], how="left")
where = sites.groupby("site")[["lat", "lon"]].mean()
for c in ("lat", "lon"):
    state[c] = state[c].fillna(state.site.map(where[c]))
state.insert(0, "source", "statewide")

# ---- Reef Check: a missing row means none were seen; density on each transect is count / (distance x 2 m)
r = pd.read_csv(f"{D}/RCCA_invert_data_2022.csv", low_memory=False)
r["dist"] = r.Distance.where(r.Distance > 0, 30.0).fillna(30.0)
r["per_m2"] = r.Amount.fillna(0) / (r.dist * 2.0)
swum = r.drop_duplicates(["Site", "Year", "Date", "Transect"]).groupby(["Site", "Year"]).size().rename("n_transects")
names = {"Purple Urchin": "purple", "Red Urchin": "red", "California Spiny Lobster": "lobster"}
names.update({c: "sunflower_star" for c in r.Classcode.dropna().unique() if "sunflower" in c.lower()})
dens = r[r.Classcode.isin(names)].assign(what=lambda x: x.Classcode.map(names)).groupby(["Site", "Year", "what"]).per_m2.sum().unstack("what")
reef = pd.concat([swum, dens], axis=1).fillna(0.0)
for c in set(names.values()):
    reef[c] = reef[c] / reef.n_transects if c in reef else 0.0
reef = reef.join(r.groupby(["Site", "Year"])[["Latitude", "Longitude"]].mean()).reset_index().rename(columns={"Site": "site", "Year": "year", "Latitude": "lat", "Longitude": "lon"})
reef.insert(0, "source", "reef_check"); reef.insert(1, "campus", "RCCA")

out = pd.concat([state, reef], ignore_index=True)
out["urchins"] = out.purple + out.red
out = out.dropna(subset=["lat", "lon"]).sort_values(["source", "site", "year"])
cols = ["source", "campus", "site", "year", "lat", "lon", "n_transects", "purple", "red", "urchins", "sunflower_star", "lobster", "giant_kelp", "giant_kelp_stipes", "bull_kelp", "status", "designation", "mpa_name"]
out[cols].round(5).to_csv(OUT, index=False)
print(f"wrote {OUT}: {len(out)} site-years, {out.site.nunique()} sites, {out.year.min()}-{out.year.max()}")
print(out.groupby("source").agg(site_years=("site", "size"), sites=("site", "nunique"), first=("year", "min"), last=("year", "max"), transects=("n_transects", "median"),
                                purple_median=("purple", "median"), purple_p90=("purple", lambda v: v.quantile(.9)), purple_max=("purple", "max")).round(2).to_string())
print("site-years per year:", out.groupby("year").size().to_dict())
