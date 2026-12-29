PY ?= uv run python
D = data/derived

.PHONY: results mainland window stuck predict forecast depth deep clearing light recovery attack waves storms canopy canopy-forward dashboard figures test serve data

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

# Later tests that also run from the derived tables. The window test resamples the coast and takes a while.
window:
	$(PY) scripts/window.py $(D)/cells.nc $(D)/divers.csv $(D)/window.json

stuck:
	$(PY) scripts/stuck.py $(D)/divers.csv $(D)/reef.csv $(D)/plants.csv $(D)/stuck.json

# pick chooses a model using nothing after 2019; score then tests it on 2020-25.
predict:
	$(PY) scripts/which_return.py pick $(D)/cells.nc $(D)/which_pick.json
	$(PY) scripts/which_return.py score $(D)/cells.nc $(D)/which_pick.json $(D)/which_return.json

# Writes to build/, never over predictions/: the file there is frozen until it is scored.
forecast:
	mkdir -p build
	$(PY) scripts/which_return.py forecast $(D)/cells.nc build/low_reefs.csv build/forecast.json

# The canopy forecast: checks for time leaks, chooses a model on 2014-18, scores it once on 2019-25, then runs the checks added afterwards.
# Refits the model about 150 times and takes several minutes.
canopy:
	$(PY) scripts/canopy_forecast.py leak $(D)/cells.nc
	$(PY) scripts/canopy_forecast.py select $(D)/cells.nc $(D)/forecast_select.json
	$(PY) scripts/canopy_forecast.py score $(D)/cells.nc $(D)/forecast_select.json $(D)/canopy_forecast.json
	$(PY) scripts/canopy_forecast.py after $(D)/cells.nc $(D)/forecast_select.json $(D)/forecast_after.json

# Writes to build/, never over predictions/: the file there is frozen until it is scored.
canopy-forward:
	mkdir -p build
	$(PY) scripts/canopy_forecast.py forward $(D)/cells.nc $(D)/forecast_select.json build/canopy_forecast.csv

# The rest need raw files first (see README). depth fetches the sea-floor boxes the others read.
depth:
	$(PY) scripts/fetch_depth.py data/kelp/kelp.nc data/depth

deep:
	$(PY) scripts/deep_canopy.py data/kelp/kelp.nc $(D)/cells.nc $(D)/resilience.json data/depth $(D)/plants.csv $(D)/deep_canopy.json

clearing:
	$(PY) scripts/clearing_map.py data/clearing/year7.pdf data/kelp/kelp.nc data/depth $(D)/clearing_pixels.csv
	$(PY) scripts/clearing.py $(D)/clearing_pixels.csv data/kelp/kelp.nc data/depth $(D)/plants_depth.csv $(D)/plants.csv $(D)/clearing.json

light:
	$(PY) scripts/light.py $(D)/cells.nc $(D)/resilience.json data/kelp/kelp.nc data/depth data/light $(D)/plants_depth.csv $(D)/plants.csv $(D)/light.json
	$(PY) scripts/light_depth.py data/city_water $(D)/light_depth.json

recovery:
	$(PY) scripts/recovery.py data/kelp/kelp.nc data/depth data/pier/la_jolla.zip data/waves/buoy_46025_waves.nc data/city_water data/city_water_1990s $(D)/light.json $(D)/recovery.json
	$(PY) scripts/low_kelps.py $(D)/plants_depth.csv $(D)/plants.csv data/divers/MLPA_kelpforest_swath.16.csv.gz $(D)/low_kelps.json

attack:
	$(PY) scripts/break_it.py $(D)/cells.nc data/kelp/kelp.nc $(D)/divers.csv $(D)/break_it.json

# The storm test: waves fetches daily wave heights from 22 NOAA buoys (about 7 MB), storms runs the test on them.
waves:
	sh scripts/fetch_waves.sh data/waves_coast

storms:
	$(PY) scripts/storms.py $(D)/cells.nc data/waves_coast $(D)/storms.json

dashboard:
	$(PY) scripts/make_dashboard.py $(D)/cells.nc $(D)/baselines.csv $(D)/resilience.json $(D)/low_state.json $(D)/urchins.json $(D)/mainland.json $(D)/young.json $(D)/deep_canopy.json $(D)/clearing.json $(D)/light.json $(D)/light_depth.json $(D)/recovery.json $(D)/low_kelps.json $(D)/break_it.json $(D)/window.json $(D)/stuck.json $(D)/which_return.json $(D)/storms.json $(D)/canopy_forecast.json $(D)/forecast_after.json predictions/2026-12-28_canopy_forecast.csv dashboard/template.html index.html

figures:
	$(PY) scripts/make_figures.py $(D)/low_state.json $(D)/urchins.json $(D)/young.json docs/figures

test:
	$(PY) -m unittest discover -s tests -v

serve:
	$(PY) -m http.server 5181 --bind 127.0.0.1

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
