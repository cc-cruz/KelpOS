# KelpOS

**Why did kelp forests stop recovering?** 42 years of satellite canopy, sea temperature and diver surveys, from Baja California to Washington.

Kelp has always crashed and come back. Before 2014, a stretch of coast that lost its canopy had, on average, a 34% chance of recovering each year. Since then it has been 13%. This repo measures that change, tests explanations for it, and checks each answer against years and coastline the models were not fitted on.

![Yearly share of low kelp stretches that came back, observed and expected](docs/figures/recovery.svg)

## Findings so far

1. **The problem is recovery, not only loss.** Stretches going low rose from 12% to 17% a year. Stretches coming back fell from 34% to 13%. In 2025, 181 of 423 stretches had been low for four years or more.
2. **The old pattern held through the 2014–16 marine heatwave, then broke.** A model fitted on years before 2014 expected 21% of low stretches to recover each year in 2014–18, and 21% did. For 2019–25 it expected 27%, given the real temperatures, and 9% did.
3. **Urchins fit the north and the Channel Islands.** Since 2014, low stretches with 5 or more urchins per m² came back 5% of the time (12 of 241), against 18% with fewer (33 of 187).
4. **Urchins do not fit the Southern California mainland.** 29 of its 52 stretches, around San Diego and northward, have been low for four years or more. Divers find about 0.1 urchins per m² on the low ones. What holds them down is the open question.

![Observed and expected yearly recovery by zone, with urchin density](docs/figures/zones.svg)

A stretch is about 5 km of coast. It is low when its yearly peak canopy drops under 10% of a good year, and back when it reaches 25%.

## What is known and what is not

This is exploratory work and has not been peer reviewed. Urchin barrens in Northern California and the benefit of reserves in Southern California are already published, so finding them here is a check on the pipeline. The mainland result is a lead, and whether it is new has not been established.

- These are associations. No experiment or causal design separates urchins from everything else that changed in the same places.
- One test did not support the urchin explanation: in a model fitted only on surveyed stretches, adding urchins barely shrinks the unexplained drop after 2014 (odds ×0.10 without, ×0.12 with). It rests on 107 surveyed low stretch-years before 2014.
- Baja California holds about 35% of the missing recoveries, and we found no open diver counts for it.
- Temperature is known only at 25 km. Waves, nutrients and depth are not in the models yet.
- Heat exposure did not predict which stretches lost more canopy in 2014–16. No predictor set beat the regional average on held-out coast.

## Methods

| Question | Approach |
|---|---|
| Can canopy be forecast? | Five baselines, one to four quarters ahead, fitted before 2014 and scored after. "Same quarter last year" is the one to beat beyond one quarter (error 0.169, where 1.0 is a good year). |
| What predicts loss in a heatwave? | Random forests with whole 1° blocks of coast held out, plus quiet-year placebo windows to catch regression to the mean |
| Why don't stretches come back? | A two-state model of each stretch, with logistic regression and gradient boosting fitted before 2014 and applied to the conditions that really occurred afterwards |
| How sure are we? | 95% intervals from resampling blocks of coast or whole stretches, and reruns with other thresholds, matching distances and surveys |

No learned forecasting model has been built yet. The baselines are there to keep it honest when it is.

## Run it

You need [uv](https://docs.astral.sh/uv/). The derived tables are included, so nothing has to be downloaded:

```bash
make test       # state logic and time-leak checks
make results    # rerun the analysis, figures and dashboard (a few minutes)
make serve      # dashboard at http://localhost:5181
```

```
scripts/          one script per step, each with its method and usage at the top
data/derived/     stretch-by-quarter table, diver densities, reserve overlap, results as JSON
dashboard/        page template
docs/index.html   the interactive dashboard, built from the results
tests/            checks on the parts every result rests on
```

<details>
<summary>Rebuilding from the raw files</summary>

Put the files below in place, then run `make data`. The kelp file is 2.4 GB unpacked.

- `data/kelp/source.nc`: the NetCDF from the SBC LTER package (the repository may ask you to sign in)
- `data/divers/`: the swath table (gzipped, as `MLPA_kelpforest_swath.16.csv.gz`) and site table, plus `RCCA_invert_data_2022.csv` from Reef Check
- `data/mpa/ca_mpas_ds582.geojson`: the reserve boundaries, in WGS84

Sea temperature is fetched by the script.
</details>

## Data sources

The derived tables here are modified from these sources: gathered into stretches, scaled and summarised.

| Data | Source | Terms |
|---|---|---|
| Kelp canopy, 30 m, quarterly, 1984–2026 | Bell, Cavanaugh and Siegel, SBC LTER, [doi:10.6073/pasta/199e039caf48cfd56b4504a67de83b86](https://doi.org/10.6073/pasta/199e039caf48cfd56b4504a67de83b86) | CC BY 4.0 |
| Sea surface temperature, daily, 0.25° | [NOAA OISST v2.1](https://psl.noaa.gov/data/gridded/data.noaa.oisst.v2.highres.html), via NOAA PSL | see source |
| Diver surveys, 1999–2025 | California MPA kelp forest monitoring, [doi:10.25494/P6/MLPA_kelpforest.16](https://doi.org/10.25494/P6/MLPA_kelpforest.16) | CC BY 4.0 |
| Diver surveys, 2006–2022 | Reef Check California, [doi:10.25494/P6BK5F](https://doi.org/10.25494/P6BK5F) | CC0 1.0 |
| Protected areas | [California Department of Fish and Wildlife, ds582](https://catalog.data.gov/dataset/california-marine-protected-areas-ds582) | see source |

## Who made this

Carson Cruz, independent researcher and software engineer.
