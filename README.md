# KelpOS

**Why did kelp forests stop recovering?** 42 years of satellite canopy, sea temperature and diver surveys, from Baja California to Washington.

Kelp has always crashed and come back. Before 2014, a stretch of coast that lost its canopy had, on average, a 34% chance of recovering each year. Since then it has been 13%. This repo measures that change, tests explanations for it, and checks each answer against years and coastline the models were not fitted on.

**[Interactive dashboard: kelpos.carsoncruz.com](https://kelpos.carsoncruz.com)**

![Yearly share of low kelp stretches that came back, observed and expected](docs/figures/recovery.svg)

## Findings so far

1. **The problem is recovery, not only loss.** Stretches going low rose from 12% to 17% a year. Stretches coming back fell from 34% to 13%. In 2025, 181 of 423 stretches had been low for four years or more.
2. **The old pattern held through the 2014–16 marine heatwave, then broke.** A model fitted on years before 2014 expected 21% of low stretches to recover each year in 2014–18, and 21% did. For 2019–25 it expected 27%, given the real temperatures, and 9% did.
3. **Urchins fit the north and the Channel Islands.** Since 2014, low stretches with 5 or more urchins per m² came back 5% of the time (12 of 241), against 18% with fewer (33 of 187).
4. **Urchins do not fit the Southern California mainland.** 29 of its 52 stretches, San Diego included, have been low for four years or more. Divers find about 0.1 urchins per m² on the low ones.
5. **Nor does a shortage of spores.** Empty 300 m patches of the mainland that grew kelp again within a year fell from 19.8% before 2014 to 4.7% in 2019–25. Being further from living kelp explains about 8% of that fall. Water temperature fits 2014–18 but expects far more regrowth since 2019 than happened.
6. **Mainland kelp has retreated to the shallows.** At the same 26 dive sites, full-grown plants held on above 8 m and fell 87% below 14 m. San Diego County and Los Angeles/Orange each show it separately. It began after 2018, not during the heatwave, and urchins did not rise there. A shortage of light would look like this, but light has not been tested yet.

![Full-grown kelp plants by depth, before 2014 and since 2019](docs/figures/depth.svg)

![Observed and expected yearly recovery by zone, with urchin density](docs/figures/zones.svg)

A stretch is about 5 km of coast. It is low when its yearly peak canopy drops under 10% of a good year, and back when it reaches 25%.

## What is known and what is not

This is exploratory work and has not been peer reviewed. Urchin barrens in Northern California and the benefit of reserves in Southern California are already published, so finding them here is a check on the pipeline. The mainland depth result is a lead, and whether it is new has not been established.

- **The deep loss rests on one survey team.** Nearly all the deep mainland sites come from one team, so it needs an independent check. The next step is to look for it in the satellite record with a seafloor depth map.
- **Part of it is already published.** [Parnell et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851851/) followed more than 14,000 plants off San Diego and found shorter lives and smaller plants. They also found that plants lived longest at their deepest sites, which does not sit easily with the result here.
- Temperature cannot be ruled out on the mainland. The shortfall since 2019 is no bigger than the temperature rule's worst miss on earlier years it had not seen.
- These are associations. No experiment or causal design separates urchins from everything else that changed in the same places.
- One test did not support the urchin explanation: in a model fitted only on surveyed stretches, adding urchins barely shrinks the unexplained drop after 2014 (odds ×0.10 without, ×0.12 with). It rests on 107 surveyed low stretch-years before 2014.
- Baja California holds about 35% of the missing recoveries, and we found no open diver counts for it.
- Temperature is known only at 25 km. Waves and light are not in the models yet, and nitrate is a modelled index used only on the mainland.
- Heat exposure did not predict which stretches lost more canopy in 2014–16. No predictor set beat the regional average on held-out coast.

## Methods

| Question | Approach |
|---|---|
| Can canopy be forecast? | Five baselines, one to four quarters ahead, fitted before 2014 and scored after. "Same quarter last year" is the one to beat beyond one quarter (error 0.169, where 1.0 is a good year). |
| What predicts loss in a heatwave? | Random forests with whole 1° blocks of coast held out, plus quiet-year placebo windows to catch regression to the mean |
| Why don't stretches come back? | A two-state model of each stretch, with logistic regression and gradient boosting fitted before 2014 and applied to the conditions that really occurred afterwards |
| Is it spores or water? | Regrowth of 300 m patches by distance to the nearest living canopy, and rules fitted before 2014 on pier temperature, nitrate and satellite temperature |
| Where does a plant's life break down? | Diver counts by plant size and depth at the same sites before 2014 and since 2019, repeated by county, survey team, season and bottom type |
| How sure are we? | 95% intervals from resampling blocks of coast or whole stretches, and reruns with other thresholds, matching distances and surveys |

No learned forecasting model has been built yet. The baselines are there to keep it honest when it is.

## Run it

You need [uv](https://docs.astral.sh/uv/). The derived tables are included, so nothing has to be downloaded:

```bash
make test       # state logic and time-leak checks
make results    # rerun the analysis, figures and dashboard (a few minutes)
make mainland   # rerun the spore and water test (needs two small downloads, below)
make serve      # dashboard at http://localhost:5181
```

```
scripts/          one script per step, each with its method and usage at the top
data/derived/     stretch and patch canopy, diver counts, reef cover, reserve overlap, results as JSON
dashboard/        page template
docs/index.html   the interactive dashboard, built from the results
tests/            checks on the parts every result rests on
```

<details>
<summary>Rebuilding from the raw files</summary>

Put the files below in place, then run `make data`. The kelp file is 2.4 GB unpacked.

- `data/kelp/source.nc`: the NetCDF from the SBC LTER package (the repository may ask you to sign in)
- `data/divers/`: the swath table (gzipped, as `MLPA_kelpforest_swath.16.csv.gz`) and site table, plus `RCCA_invert_data_2022.csv` from Reef Check
- `data/reef_cover/`: the point-contact table, as `MLPA_kelpforest_upc.16.csv.gz`
- `data/mpa/ca_mpas_ds582.geojson`: the reserve boundaries, in WGS84

For `make mainland`:

- `data/pier/la_jolla.zip`: the La Jolla archive from the Shore Stations Program, containing `LaJolla_TEMP_1916-202606.csv`
- `data/upwelling/beuti_monthly.csv`: the monthly BEUTI table from NOAA ERDDAP

Sea temperature is fetched by the script.
</details>

## Data sources

The derived tables here are modified from these sources: gathered into stretches, scaled and summarised.

| Data | Source | Terms |
|---|---|---|
| Kelp canopy, 30 m, quarterly, 1984–2026 | Bell, Cavanaugh and Siegel, SBC LTER, [doi:10.6073/pasta/199e039caf48cfd56b4504a67de83b86](https://doi.org/10.6073/pasta/199e039caf48cfd56b4504a67de83b86) | CC BY 4.0 |
| Sea surface temperature, daily, 0.25° | [NOAA OISST v2.1](https://psl.noaa.gov/data/gridded/data.noaa.oisst.v2.highres.html), via NOAA PSL | see source |
| Diver surveys and reef cover, 1999–2025 | California MPA kelp forest monitoring, [doi:10.25494/P6/MLPA_kelpforest.16](https://doi.org/10.25494/P6/MLPA_kelpforest.16) | CC BY 4.0 |
| Diver surveys, 2006–2022 | Reef Check California, [doi:10.25494/P6BK5F](https://doi.org/10.25494/P6BK5F) | CC0 1.0 |
| Water temperature at 5 m, Scripps Pier | [Shore Stations Program](https://shorestations.ucsd.edu), [La Jolla archive](https://library.ucsd.edu/dc/object/bb4003017c) | see source |
| Nitrate from upwelling (BEUTI) | [NOAA ERDDAP](https://upwell.pfeg.noaa.gov/erddap/griddap/erdBEUTImonthly.html) | see source |
| Protected areas | [California Department of Fish and Wildlife, ds582](https://catalog.data.gov/dataset/california-marine-protected-areas-ds582) | see source |

## Who made this

Carson Cruz, independent researcher and software engineer.

## Licence

The code is under the [MIT licence](LICENSE). The derived data keeps the terms of its sources, listed above.
