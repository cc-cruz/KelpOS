PY ?= uv run python
D = data/derived

.PHONY: results dashboard figures test serve data

# From the derived tables in this repo: no downloads needed.
results:
	$(PY) scripts/baselines.py $(D)/cells.nc $(D)/baselines.csv
	$(PY) scripts/resilience.py $(D)/cells.nc $(D)/resilience.json
	$(PY) scripts/low_state.py $(D)/cells.nc $(D)/low_state.json
	$(PY) scripts/urchins.py $(D)/cells.nc $(D)/divers.csv $(D)/mpa_cells.csv $(D)/resilience.json $(D)/urchins.json
	$(MAKE) dashboard figures

dashboard:
	$(PY) scripts/make_dashboard.py $(D)/cells.nc $(D)/baselines.csv $(D)/resilience.json $(D)/low_state.json $(D)/urchins.json dashboard/template.html docs/index.html

figures:
	$(PY) scripts/make_figures.py $(D)/low_state.json $(D)/urchins.json docs/figures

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
