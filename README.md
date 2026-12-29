# KelpOS

**Why did kelp forests stop recovering?** 42 years of satellite canopy, sea temperature and diver surveys, from Baja California to Washington.

Kelp has always crashed and come back. Before 2014, a stretch of coast that lost its canopy had, on average, a 34% chance of recovering each year. Since then it has been 13%, and 9% in 2019–25. This repo measures that change, tries to explain it away, tests causes for it, and records which tests failed.

**[Interactive dashboard: kelpos.carsoncruz.com](https://kelpos.carsoncruz.com)**

The same page is [`index.html`](index.html) at the top of this repo. It is one self-contained file: download it and open it in a browser.

![Yearly share of low kelp stretches that came back, observed and expected](docs/figures/recovery.svg)

A stretch is about 5 km of coast. It is low when its yearly peak canopy drops under 10% of a good year, and back when it reaches 25%.

## Findings so far

### The slowdown

1. **The problem is recovery, not only loss.** Stretches going low rose from 12% to 17% a year. Stretches coming back fell from 34% to 13%. In 2025, 181 of 423 stretches had been low for four years or more.
2. **The old pattern held through the 2014–16 marine heatwave, then broke.** A model fitted on years before 2014 expected 21% of low stretches to recover each year in 2014–18, and 21% did. For 2019–25 it expected 27%, given the real temperatures, and 9% did.
3. **Eight attempts to explain it away all failed.** Each was written down with its pass mark before it was run ([plan and results](plans/break_it_test.md)).

   | Attempt | Result |
   |---|---|
   | Set the "good year" from 1984–98, so neither period shaped its own yardstick | 39.7% a year in 1999–2013, 11.3% in 2019–25 |
   | Nothing changed, but hard cases piled up | that expects 24% to 47% a year; 9.2% seen |
   | 2019–25 was a picked window | the worst earlier seven-year window came in at 0.77 of expected; 2019–25 is at 0.34 |
   | One region carries it | 0.31 to 0.39 of expected with any one region left out |
   | New yardstick and hard cases together | expects 28% to 49%; 11.3% seen |
   | The satellites changed | 0.34 allowing for the number of looks a year, 0.29 on big beds only |
   | Use no satellite at all | divers at 97 sites: 23.7% to 8.5% a year |
   | It was just hotter | in water half a degree warm or cooler: 37.8% to 8.2% |

   A ninth attempt was added later with its own plan: were the winters just stormier ([plan and results](plans/storm_test.md))? After usual or calmer winters, 35% of low stretches came back each year before 2014 and 11% in 2019–25, and the winters of 2019–25 were no rougher than before. By the rule written first, its verdict is "depends on the measure", not a clean pass. The main storm measure passed its quality check and did not wound the claim. The second measure failed its quality check, so it counts neither way.

4. **It means something narrower than "reefs recover a third as fast".** Most of the slowdown is one event that never healed: stretches that fell in 2014–16 came back at 3.5% a year in 2019–25, and they are about half of what is low. Stretches that have fallen since 2019 do come back, at about half the old speed (50% back within three years, against 77% before 2014). That second part is weaker: falls in 1999–2004 were nearly as slow.

### Where, and what does not explain it

5. **Urchins fit the north and the Channel Islands.** Since 2014, low stretches with 5 or more urchins per m² came back 5% of the time (12 of 241), against 18% with fewer (33 of 187).
6. **Urchins do not fit the Southern California mainland.** 29 of its 52 stretches, San Diego included, have been low for four years or more. Divers find about 0.1 urchins per m² on the low ones.
7. **Nor does a shortage of spores.** Empty 300 m patches of the mainland that grew kelp again within a year fell from 19.8% before 2014 to 4.7% in 2019–25. Being further from living kelp explains about 8% of that fall. Water temperature fits 2014–18 but expects far more regrowth since 2019 than happened.
8. **Deep kelp has collapsed from Palos Verdes to San Diego, and two independent records agree.** At the same 26 mainland dive sites, full-grown plants fell 87% below 14 m. From space, canopy over sea floor deeper than 14 m is at ×0.01 of its 2004–13 level off Los Angeles and Orange, and ×0.20 off San Diego County. North of Santa Monica the satellite shows no such loss (×0.86, ×0.55 to ×1.18). It went in 2016 off San Diego and after 2018 off Palos Verdes. Urchins did not rise on the deep reefs.
9. **Kelp did not retreat to the shallows. It went nearly everywhere except Palos Verdes.** Shallow canopy there is at ×1.51 of 2004–13, against ×0.45 off Orange County and ×0.22 off San Diego. Clearing urchins by hand is not the reason: cleared blocks hold 5% of the gain, and barrens nobody cleared gained more. A disease that killed urchins there in 2015 fits better. This does not show that clearing fails.
10. **Darker water is not what emptied the deep reefs.** Since 2019 the surface water from Palos Verdes to San Diego is at ×0.97 of its 2004–13 darkness (×0.90 to ×1.04), and water near the sea floor at Point Loma is at ×0.89. Light alone would need about ×1.25.
11. **San Diego's missing recovery is not explained.** After the 1998 El Niño its deep kelp was back to 96 hectares in three years. Since 2016 its best year is 47. A rule learned on 1985–2013 expects 73 hectares after 2016 and 17 were seen; it gives a recovery this poor in 0.4% of runs. Cold water, surface heat, storm waves and nearby kelp all fail to account for it.

![Full-grown kelp plants by depth, before 2014 and since 2019](docs/figures/depth.svg)

![Observed and expected yearly recovery by zone, with urchin density](docs/figures/zones.svg)

### What failed

12. **A rescue window is not shown.** Since 2014, a stretch still low after three years rarely comes back: 33 times in 924 yearly chances, against 158 in 656 before year three. But a drop is not a deadline. If some reefs bounce back and others never can, the bouncers leave first and the rest look locked in. The test that separates the two stories failed for falls since 2019 ([plan](plans/window_test.md)).
13. **Diver surveys could not settle it.** With 36 stuck sites and 25 that came back, stuck reefs were not clearly different the year they fell, and did not clearly get worse with time. The samples are small enough that this is "can't tell", not "no difference" ([plan](plans/stuck_reefs_test.md)).
14. **We could not predict which fallen reefs come back.** A model chosen on earlier years, with everything after 2019 cut off in code, ranked the 218 stretches that were low at the end of 2019 by their chance of being back by 2025. It scored 58% (43% to 74%), where a coin flip gets 50%, and a one-line guess got 75%. It learned from years when 84% of fallen reefs were back within six years. In the test, 33% were ([plan](plans/which_return_test.md)).

### A forecast that passed its test

15. **A canopy forecast refitted every year beats the simple guesses.** Boosted trees on each stretch's own canopy history forecast its canopy one to four quarters ahead. They are refitted each year with later data cut off in code. On 2019–25 the average error was 0.108, against 0.144 for "same quarter last year", which is 25% lower (20% to 29%). It won in all five regions and at all four lead times. The model was chosen on 2014–18 and scored once ([plan and results](plans/canopy_forecast.md)). Adding temperature or neighbouring stretches did not help. Checks added afterwards show that about half the gain is smoothing: against the best smoothed guess the forecast is 14% better (7% to 22%). It does not say why kelp stopped coming back, the test years are ones we had already studied, and its gain ran from 42% in 2019 to none in 2024.

## Dated predictions

[`predictions/2026-12-16_low_reefs.csv`](predictions/2026-12-16_low_reefs.csv) ranks the 220 stretches that were low at the end of 2025 by their chance of being back by 2028 and by 2031. The likeliest quarter averages 58% by 2028, the least likely quarter 6%.

They come from the model that looked best in hindsight on the failed test above, so they are not evidence of anything yet. Run from 2019, that model said 62% would return and 33% did, so its order may be worth more than its percentages: 36 of the 54 stretches it ranked highest came back, and 1 of the 54 it ranked lowest.

The file is frozen. Its SHA-256 is `babef76b4ad42db0a7331c85da6b1204d49c6ce85048ac55784306acf07cb742`. It will be scored once the 2028 canopy is in, early in 2029.

[`predictions/2026-12-28_canopy_forecast.csv`](predictions/2026-12-28_canopy_forecast.csv) holds 1,691 canopy forecasts for all 423 stretches, for October 2026 to September 2027. They come from the forecast in finding 15, fitted on everything observed through September 2026. Each row also carries the two simple guesses it has to beat. It passes if its error is at least 5% below the better guess's, by the [rule fixed in the plan](plans/canopy_forecast.md#dated-forecasts). The forecasts are middle values, so they should not be added up into a coast total.

This file is frozen too. Its SHA-256 is `982c842e3601ced1ca3d593952fa867875f9abd1ae518034bccdc786cb12c09a`. It will be scored once, when the canopy record includes July to September 2027.

## What is known and what is not

This is exploratory work and has not been peer reviewed.

- **The broad story is already published.** That kelp here was known for bouncing back until 2014–16, that Northern California has not recovered and that other regions sit below their averages is in the [state's 2026 climate indicators report](https://oehha.ca.gov/sites/default/files/media/2026-09/03_Kelp.pdf) and the [2024 Kelp Report Card](https://kelpwatch.org/tnc_kelp_report_card_2024.pdf). Urchin barrens in Northern California and the benefit of reserves in Southern California are published too, so finding them here is a check on the pipeline.
- **What may be new is the measurement.** We found no published yearly return rate for the whole coast, no attempt to break one, and no test showing that rules fitted before 2014 misjudge the years since 2019. Several papers that may overlap have not been read in full, so this is not a claim of novelty.
- **San Diego's stalled recovery is reported by others.** [Parnell et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851851/) followed more than 14,000 plants off San Diego and found shorter lives and smaller plants. They also found that plants lived longest at their deepest sites, which does not sit easily with the deep loss here. The [monitoring reports Scripps scientists write for the City of San Diego](https://www.sandiego.gov/sites/default/files/2026-07/city-of-san-diego-kelp-forest-monitoring-biennial-report-final-version-2023-2025.pdf) point to low-growing kelps on shallower reefs, low light below 16 m in 2020–22, surface heat and few adult plants.
- **It is one seven-year stretch of history, and none of it says why.** These are associations. No experiment or causal design separates urchins, heat or anything else from everything that changed in the same places.
- **The satellite may have drifted.** Since 2019 it shows less canopy for the same fronds divers count when all sites are pooled (×0.71), though not clearly within either region. Raising its canopy five times over still leaves the return rate at 0.57 of expected.
- **Some checks were added after seeing results.** The split by when a stretch fell, the drift check, the within-stretch depth comparison and others are marked as such in the plans and on the dashboard. The year 2019 was itself picked after seeing the data.
- Temperature cannot be ruled out on the mainland. The shortfall in regrowth since 2019 is no bigger than the temperature rule's worst miss on earlier years it had not seen.
- One test did not support the urchin explanation: in a model fitted only on surveyed stretches, adding urchins barely shrinks the unexplained drop after 2014 (odds ×0.10 without, ×0.12 with). It rests on 107 surveyed low stretch-years before 2014.
- The mainland depth comparison is not conclusive when depths are compared only within the same stretch (×0.73, ×0.30 to ×1.17). Deep kelp was also unusually plentiful in 2004–13.
- Baja California holds about 35% of the missing recoveries, and we found no open diver counts for it.
- Temperature is known only at 25 km. Water clarity comes in 4 km squares. The wave buoy used for San Diego is about 170 km away, and the storm test has one number for a whole region and winter, so it cannot say which reefs were exposed.
- Heat exposure did not predict which stretches lost more canopy in 2014–16. No predictor set beat the regional average on held-out coast.
- The canopy forecast has not yet been tested on years we had not looked at. Its inputs were chosen knowing that low stretches stay low. Asked only whether a stretch will be under 10% of a good year a year ahead, it was right 81% of the time, no better than "same as now".
- In data not used in any test, 1.8% of low stretches were back by September 2026, against 30.5% by September in 1985–2013. But 2026 had a heatwave.

## Methods

| Question | Approach |
|---|---|
| Can canopy be forecast? | Five baselines, one to four quarters ahead, fitted before 2014 and scored after. "Same quarter last year" is the one to beat beyond one quarter (error 0.169, where 1.0 is a good year). Then a model refitted every year: six candidates compared on 2014–18, the winner scored once on 2019–25, and a check that swaps all later data for random numbers and requires the same forecasts. |
| What predicts loss in a heatwave? | Random forests with whole 1° blocks of coast held out, plus quiet-year placebo windows to catch regression to the mean |
| Why don't stretches come back? | A two-state model of each stretch, with logistic regression and gradient boosting fitted before 2014 and applied to the conditions that really occurred afterwards |
| Is the slowdown real? | Eight attacks with pass marks fixed first: another yardstick, simulated hard cases, sliding windows, leaving regions out, satellite coverage, divers only, and normal-temperature years only. A ninth, added later, uses winter storm waves at NOAA buoys. |
| Is it spores or water? | Regrowth of 300 m patches by distance to the nearest living canopy, and rules fitted before 2014 on pier temperature, nitrate and satellite temperature |
| Where does a plant's life break down? | Diver counts by plant size and depth at the same sites before 2014 and since 2019, repeated by county, survey team, season and bottom type |
| Did deep kelp go, and is it light? | Canopy by sea-floor depth from a 30 m depth model, water clarity from three satellite records, and instrument casts off Point Loma |
| Why no recovery after 2016? | A rule for deep canopy learned on 1985–2013 and run forward from each crash, alone and with cold water, heat, waves and nearby kelp added |
| Is there a rescue window? | Yearly chance of return by years low, against models in which reefs differ from the start, within the same years and blocks of coast |
| Which reefs come back? | Six models compared on years up to 2013 with later data cut off in code, and the winner scored once on 2020–25 against simple guesses |
| How sure are we? | 95% intervals from resampling blocks of coast or whole stretches, and reruns with other thresholds, matching distances and surveys |

Each later test has a file in [`plans/`](plans) with its pass mark written before the result was seen, then the result, any fix made during the run, and anything added afterwards.

No learned canopy forecast has been built yet. The baselines are there to keep it honest when it is.

## Run it

You need [uv](https://docs.astral.sh/uv/). The derived tables are included, so nothing has to be downloaded for these:

```bash
make test       # state logic and time-leak checks
make results    # rerun the first analyses, figures and dashboard (a few minutes)
make window     # the rescue-window test (resamples the coast, slow)
make stuck      # the diver check on stuck reefs
make predict    # choose the prediction model, then score it on 2020-25
make forecast   # write the dated predictions again, into build/
make canopy     # the canopy forecast: leak check, choose on 2014-18, score on 2019-25 (several minutes)
make canopy-forward  # write the dated canopy forecasts again, into build/
make dashboard  # rebuild index.html from the saved results
make serve      # dashboard at http://localhost:5181
```

The other tests read raw files (below): `make mainland`, `make depth`, `make deep`, `make clearing`, `make light`, `make recovery`, `make attack`, and `make waves` followed by `make storms`.

```
index.html        the interactive dashboard, built from the results
scripts/          one script per step, each with its method and usage at the top
plans/            each later test, written before it was run, with its result
predictions/      dated predictions, frozen until they can be scored
data/derived/     stretch and patch canopy, diver counts, reef cover, reserve overlap, results as JSON
dashboard/        page template
docs/figures/     the charts in this readme
tests/            checks on the parts every result rests on
```

<details>
<summary>Rebuilding from the raw files</summary>

Put the files below in place, then run `make data`. The kelp file is 2.4 GB unpacked.

- `data/kelp/source.nc`: the NetCDF from the SBC LTER package (the repository may ask you to sign in)
- `data/divers/`: the swath table (gzipped, as `MLPA_kelpforest_swath.16.csv.gz`) and site table, plus `RCCA_invert_data_2022.csv` from Reef Check
- `data/reef_cover/`: the point-contact table, as `MLPA_kelpforest_upc.16.csv.gz`
- `data/mpa/ca_mpas_ds582.geojson`: the reserve boundaries, in WGS84

For `make mainland` and `make recovery`:

- `data/pier/la_jolla.zip`: the La Jolla archive from the Shore Stations Program, containing `LaJolla_TEMP_1916-202606.csv`
- `data/upwelling/beuti_monthly.csv`: the monthly BEUTI table from NOAA ERDDAP

For `make deep`, `make clearing`, `make light`, `make recovery` and `make attack`:

- `data/kelp/kelp.nc`: made by `make data`
- `data/depth/`: fetched by `make depth` from NOAA's Coastal Relief Model
- `data/clearing/year7.pdf`: the Bay Foundation's Year 7 restoration report. Reading its map needs `pdftoppm`.
- `data/light/cci.nc`, `modis.nc` and `viirs.nc`: monthly Kd490 over Southern California from the three records listed below
- `data/city_water/`: the City of San Diego water quality tables for 2000 onwards (`water_quality_2*.csv`)
- `data/city_water_1990s/water_quality_1990_1999_datasd.csv`
- `data/waves/buoy_46025_waves.nc`: wave height and period (`WVHT`, `DPD`) for buoy 46025

For `make storms`:

- `data/waves_coast/`: fetched by `make waves` from NOAA's buoy archive, one small file for each of 22 buoys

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
| Sea-floor depth, 30 m | NOAA Coastal Relief Model, Southern California, version 2, from NOAA NCEI (`crm_socal_1as_vers2`), fetched by `scripts/fetch_depth.py` | see source |
| Water clarity (Kd490), monthly, 4 km | [ESA Ocean Colour CCI](https://esa-oceancolour-cci.org/), version 6.0 | free and open; cite as Ocean Colour Climate Change Initiative dataset, Version 6.0 |
| Water clarity (Kd490), monthly, 4 km | NASA MODIS Aqua, R2022, via NOAA ERDDAP (`erdMH1kd490mday_R2022SQ`), and NOAA S-NPP VIIRS, science quality, via [NOAA CoastWatch](https://coastwatch.noaa.gov/erddap/griddap/noaacwNPPVIIRSSQkd490Monthly.html) | see source |
| Water quality casts off Point Loma, 1990 onwards | [City of San Diego ocean monitoring](https://data.sandiego.gov/datasets/monitoring-ocean-water-quality/) | see source |
| Wave height at 22 buoys from San Diego to Neah Bay, and wave period at buoy 46025 | NOAA National Data Buoy Center, via [NOAA ERDDAP](https://coastwatch.pfeg.noaa.gov/erddap/tabledap/cwwcNDBCMet.html) | see source |
| Urchin clearing map, Palos Verdes | The Bay Foundation, [Kelp Forest Restoration Project, Year 7 report](https://cms.santamonicabay.org/wp-content/uploads/2021/01/TBF_PV_KelpReport_YR7_Final-in-review.pdf) | see source |

## Who made this

Carson Cruz, independent researcher and software engineer.

## Licence

The code is under the [MIT licence](LICENSE). The derived data keeps the terms of its sources, listed above.
