PY ?= uv run python
D = data/derived

.PHONY: results mainland dashboard figures test serve data

# From the derived tables in this repo: no downloads needed.
results:
	$(PY) scripts/baselines.py $(D)/cells.nc $(D)/baselines.csv
	$(PY) scripts/resilience.py $(D)/cells.nc $(D)/resilience.json
	$(PY) scripts/low_state.py $(D)/cells.nc $(D)/low_state.json
	$(PY) scripts/urchins.py $(D)/cells.nc $(D)/divers.csv $(D)/mpa_cells.csv $(D)/resilience.json $(D)/urchins.json
	$(PY) scripts/young.py $(D)/cells.nc $(D)/resilience.json $(D)/plants.csv $(D)/plants_depth.csv $(D)/divers.csv $(D)/reef.csv $(D)/reef_depth.csv $(D)/young.json
	$(MAKE) dashboard figures

# Needs two small downloads first: the pier temperatures and the nitrate index (see README).
mainland:
	$(PY) scripts/mainland.py $(D)/cells.nc $(D)/patches.npz $(D)/resilience.json $(D)/divers.csv $(D)/reef.csv data/pier/la_jolla.zip data/upwelling/beuti_monthly.csv $(D)/mainland.json

dashboard:
	$(PY) scripts/make_dashboard.py $(D)/cells.nc $(D)/baselines.csv $(D)/resilience.json $(D)/low_state.json $(D)/urchins.json $(D)/mainland.json $(D)/young.json $(D)/deep_canopy.json $(D)/clearing.json $(D)/light.json $(D)/light_depth.json $(D)/recovery.json $(D)/low_kelps.json $(D)/break_it.json $(D)/window.json $(D)/stuck.json $(D)/which_return.json dashboard/template.html docs/index.html

figures:
	$(PY) scripts/make_figures.py $(D)/low_state.json $(D)/urchins.json $(D)/young.json docs/figures

test:
	$(PY) -m unittest discover -s tests -v

serve:
	$(PY) -m http.server 5181 --bind 127.0.0.1 --directory docs

# From the raw files: download them first (see README), then rebuild the derived tables.
data:
	$(PY) scripts/compact_kelp.py data/kelp/source.nc data/kelp/kelp.nc
	$(PY) scripts/verify_kelp.py data/kelp/source.nc data/kelp/kelp.nc
	bash scripts/fetch_sst.sh data/sst
	$(PY) scripts/build_cells.py data/kelp/kelp.nc data/sst $(D)/cells.nc
	$(PY) scripts/build_divers.py data/divers $(D)/divers.csv
	$(PY) scripts/build_mpa.py data/kelp/kelp.nc $(D)/cells.nc data/mpa/ca_mpas_ds582.geojson $(D)/mpa_cells.csv
	$(PY) scripts/build_patches.py data/kelp/kelp.nc $(D)/cells.nc $(D)/patches.npz
	$(PY) scripts/build_plants.py data/divers/MLPA_kelpforest_swath.16.csv.gz data/divers/MLPA_kelpforest_site_table.16.csv $(D)/plants.csv $(D)/plants_depth.csv
	$(PY) scripts/build_reef.py data/reef_cover/MLPA_kelpforest_upc.16.csv.gz data/divers/MLPA_kelpforest_swath.16.csv.gz data/divers/MLPA_kelpforest_site_table.16.csv $(D)/reef.csv $(D)/reef_depth.csv
