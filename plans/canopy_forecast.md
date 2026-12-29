# A learned canopy forecast: plan and pass marks

Written on 28 December 2026, before any forecast was fitted or scored.

## The question

Can a model that is refitted every year forecast each stretch's canopy one to four quarters ahead better than the simple guesses, on 2019–25?

## Why try a model now

The earlier models were fitted once on data before 2014 and asked about the years after. They failed because the rules changed around 2014. A forecast that is refitted each year sees the new conditions as they arrive. We have not tried that for canopy.

A forecast does not say why kelp stopped coming back. It is a tool, not an explanation.

## Rows

- Stretches: the same 423 used everywhere else (`kelp_table.load`). Canopy is on each stretch's own scale, where 1.0 is its good year before 2014, capped at 3.
- A row is one stretch, one starting quarter and one lead time of 1, 2, 3 or 4 quarters. The thing to forecast is canopy at the starting quarter plus the lead time.
- A row is scored only if three values were observed: the canopy to forecast, canopy at the starting quarter, and canopy a year before the quarter being forecast. That way every simple guess exists on every scored row, and the model and the guesses are scored on the same rows.

## Periods

- Selection period: forecasts that start in 2014 Q1 or later and land in 2014–2018. Used only to choose between the candidate models. Starts in 2013 are left out because the fixed canopy scale and usual-canopy values use data through 2013.
- Test period: quarters to forecast in 2019 Q1 to 2025 Q4. Scored once, for one model.
- 2026 Q1 to Q3: reported, no pass mark.

## The cut-off rule

- Forecasts that start in calendar year Y come from a model fitted only on rows whose forecast quarter is in year Y−1 or earlier. Nothing observed in year Y or later is in the fit.
- Every input for a row uses only quarters up to its starting quarter.
- The canopy scale and each stretch's usual canopy for a quarter come from before 2014 and never change.

Leak check, which must pass before any score is read: replace every canopy and temperature value after a chosen quarter with random numbers, rebuild everything, and require the inputs and forecasts for that quarter to be identical. The same for the fit: random numbers after the end of year Y−1 must leave the year-Y fit identical.

## Candidates

Fixed now. One is chosen on the selection period only.

1. **Refitted straight-line model.** The inputs of the earlier linear model (usual canopy for the quarter, temperature against normal for the last four quarters, heatwave and cold days, canopy now, canopy a year before the forecast quarter), fitted by region with least squares, refitted each year.
2. **Trees, canopy history.** Gradient-boosted trees fitted to the absolute error. Inputs: canopy now and for each of the seven quarters before, canopy a year before the forecast quarter, the mean of the last four quarters, the best of the last eight, how many of the last eight were observed, how many quarters in a row the stretch has been under 10% of a good year, its usual canopy for the starting quarter and the forecast quarter, the quarter of the year, latitude, longitude and region.
3. **Trees, plus temperature.** Adds temperature against normal for the last four quarters, heatwave days, heatwave degree-days and cold days over the last four, sea temperature now, and the hottest reading of the last four quarters.
4. **Trees, plus neighbours.** Adds the mean canopy now, and a year before the forecast quarter, of the stretches within 25 km, the same two means for the whole region, and the share of the region's stretches under 10% now.
5. **Half and half.** The mid-point of candidate 4 and "same quarter last year".
6. **Trees, recent years count more.** Candidate 4, with each row's weight halving for every five years before the cut-off.

Tree settings, the same for every tree candidate and not tuned: scikit-learn `HistGradientBoostingRegressor`, absolute-error loss, learning rate 0.05, 300 rounds, at most 15 leaves, at least 40 rows in a leaf, L2 penalty 1.0, no early stopping, seed 0. One model for each lead time. Trees are fitted on every row with an observed forecast value and an observed starting canopy.

Choice rule: the lowest mean absolute error over the selection period, all lead times pooled. If two are within 0.0005, the lower-numbered one. The choice and the selection scores are written into this file before the test period is scored. The candidates that are not chosen are never scored on the test period.

## The bar

On the scored test rows, the lowest mean absolute error among three simple guesses: canopy stays what it is now, canopy equals the same quarter last year, and canopy equals the stretch's usual value for that quarter before 2014. The best of the three is picked after the fact, which favours the bar.

A correction to what I said before this plan: I quoted the bar as 0.169. That number is "same quarter last year" on 2014 onward at two to four quarters ahead. On 2017 onward it is 0.149. The bar here is recomputed on the scored rows.

## Pass marks

All on the test period, all lead times pooled unless said.

1. The model's mean absolute error is at least 5% below the bar's, and the 95% interval of that gap is above zero. The interval comes from resampling 1° latitude blocks 2,000 times, because neighbouring stretches are not independent.
2. The model beats the best simple guess in at least 4 of the 5 regions, each region judged against its own best simple guess.
3. The model beats the best simple guess at each of the four lead times.

Verdicts:

- **Passes:** all three.
- **Beats the bar on average only:** mark 1 is met, mark 2 or 3 is not.
- **Fails:** mark 1 is not met.

Why 5%: a smaller gain would not change what anyone could do with the forecast.

## What follows

- Passes: make forecasts for 2026 Q4 to 2027 Q3 from a model fitted on everything observed, and freeze them as a second set of dated predictions. Publishing them is a separate decision.
- Beats the bar on average only: report it and decide then.
- Fails: say so and stop modelling.

## Reported, with no pass mark

- Error by region and by lead time, root-mean-square error and bias.
- At four quarters ahead, how often "under 10% of a good year" was called right, for the model and for "same as now".
- 2026 Q1 to Q3.

## Limits known before the run

- The test years are not new to us. The whole project has studied 2019–25, and the inputs were chosen knowing that low stretches stay low. The recipe and the pass marks are fixed before scoring, but the only fully clean test is the forward one.
- Many stretches sit near zero in 2019–25. Mean absolute error rewards a forecast that says they stay there.
- One tree setting was used, not tuned. A tuned model might do better, and tuning on the test years would be cheating.
- The satellite misses kelp under the surface, and cloudy quarters are missing.

## Leak check and choice

Recorded on 28 December 2026, before the test period was scored.

Leak check: passed. Inputs were identical at 5 starting quarters and 4 lead times after all later data was replaced with random numbers. Forecasts for 2019 and 2024 were identical after everything from the forecast year on was replaced.

Mean absolute error on the selection period (forecasts that start and land in 2014–2018; 29,276 rows), all lead times pooled:

| Candidate | Error |
|---|---|
| 1. Refitted straight-line model | 0.1811 |
| 2. Trees, canopy history | 0.1414 |
| 3. Trees, plus temperature | 0.1433 |
| 4. Trees, plus neighbours | 0.1432 |
| 5. Half and half | 0.1562 |
| 6. Trees, recent years count more | 0.1505 |
| Simple guess: same quarter last year | 0.1893 |
| Simple guess: stays what it is now | 0.2318 |
| Simple guess: usual for that quarter before 2014 | 0.2207 |

Chosen: candidate 2, trees on canopy history alone. Adding temperature or neighbours did not help, and weighting recent years more made it worse.

## Result

Scored once, on 28 December 2026. Verdict by the rule above: **passes**.

46,829 scored forecasts for 423 stretches in 20 blocks, quarters to forecast from 2019 Q1 to 2025 Q4. The bar turned out to be "same quarter last year".

| | Forecast error | Best simple guess | Gain | 95% interval |
|---|---|---|---|---|
| All lead times | 0.1085 | 0.1439 | 24.6% | 20.2% to 28.9% |
| 1 quarter ahead | 0.0913 | 0.1434 | 36.3% | 31.5% to 41.1% |
| 2 quarters ahead | 0.1105 | 0.1441 | 23.3% | 18.0% to 28.1% |
| 3 quarters ahead | 0.1154 | 0.1442 | 19.9% | 14.6% to 24.8% |
| 4 quarters ahead | 0.1167 | 0.1438 | 18.9% | 14.1% to 23.4% |
| Baja California | 0.0980 | 0.1387 | 29.4% | |
| Southern California | 0.1271 | 0.1629 | 22.0% | |
| Central California | 0.1268 | 0.1624 | 21.9% | |
| Northern California | 0.0283 | 0.0306 | 7.3% | |
| Oregon and Washington | 0.1167 | 0.1619 | 27.9% | |

- Mark 1: met. 24.6% is above 5%, and the interval is above zero.
- Mark 2: met, 5 of 5 regions.
- Mark 3: met, 4 of 4 lead times.

Reported, no pass mark:

- Root-mean-square error 0.264 against 0.334. Bias −0.037 against +0.014: the forecast is a middle value, so it runs low on average.
- At four quarters ahead, "under 10% of a good year" was called right 80.8% of the time, against 80.4% for "same as now". 71.6% of those rows were under 10%.
- 2026 Q1 to Q3: 0.0778 against 0.1351 for "stays what it is now", 42.4% lower, on 5,037 forecasts.
- By year, against "same quarter last year": 41.8% lower in 2019, 22.1% in 2020, 13.3% in 2021, 21.0% in 2022, 39.0% in 2023, level in 2024 (0.0950 against 0.0949) and 17.0% in 2025.

## Checks added after the result

None of these was planned, and none is a pass mark. They ask what the gain is made of.

- **Is it just smoothing?** About half is. Three smoothed guesses were scored on the same rows: the mean of that quarter over the last two years (0.1278), over the last three (0.1267), and the middle value of the last three (0.1259). The forecast is 13.8% better than the best of them (7.2% to 21.5%).
- **Is it just calling zeros?** No. Rows that start under 10% of a good year are 71% of the rows and give 45% of the gain. The gain is 24.9% on those rows and 24.3% on the rest.
- **Does it see changes coming, four quarters ahead?** Somewhat. Of 8,286 rows that started under 10%, 515 were above 25% a year later. The forecast ranked a row that rose above one that did not 85.0% of the time, against 77.1% for "best canopy of the last two years" and 71.6% for canopy now. Of 2,144 rows that started above 25%, 600 fell under 10%. For those the forecast scored 70.2%, against 61.0% for canopy now.

This is one year ahead and by quarter. It is a different question from the failed test of which long-low reefs return within six years, and it does not overturn that result.

## Dated forecasts

`predictions/2026-12-28_canopy_forecast.csv` holds 1,691 forecasts for 423 stretches, for 2026 Q4 to 2027 Q3. They come from the chosen recipe fitted on everything observed through 2026 Q3. SHA-256: `982c842e3601ced1ca3d593952fa867875f9abd1ae518034bccdc786cb12c09a`. The file is frozen.

Scoring rule, fixed now:

- When the public canopy record includes 2027 Q3, rebuild the stretch table the same way. For each row of the file whose canopy was observed, divide the observed canopy in m² by the row's `good_year_m2` and cap it at 3.
- Compare the mean absolute error of `forecast` with that of the two guesses in the file.
- It passes if its error is at least 5% below the better guess's and the 95% interval of the gap, from 1° blocks, is above zero.
- Score it once. If the record's makers revise earlier quarters, the guesses stay as written in the file.

The forecasts are middle values. Do not add them up into a coast total.
