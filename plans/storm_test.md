# Was it just stormier? A ninth attack on the coastwide result

Written 2026-12-28, before any wave data for this test was downloaded.

**The claim under attack.** Before 2014, 34% of low stretches came back each year. In 2019-25 it was 9%, when a rule learned before 2014
expects 27% (seen over expected 0.34). See `break_it_test.md` for the first eight attacks.

**Why this one.** Storm waves tear out kelp, and none of the eight attacks looked at them. 2023 was a coast-wide low. If the winters of
2019-25 were unusually rough, "slower to come back" might only mean "knocked down again".

**What was already seen.** The yearly return rates for 2012-25 (2023 is the lowest, 4.3%; no year from 2019 on is above 16%). One buoy,
46025 off Santa Monica, was used in the San Diego recovery test. No other wave record has been opened.

## The measure

- **Data.** Significant wave height from NOAA data buoys, daily maximum, 1984 on. Candidates, fixed here: 46087, 46041, 46029, 46089, 46050,
  46015 (Oregon and Washington); 46027, 46022, 46014, 46013 (Northern California); 46026, 46012, 46042, 46028, 46011, 46023 (Central
  California); 46054, 46053, 46025, 46069 (Southern California); 46086, 46047 (at the northern edge of Baja California).
- **Region.** A buoy belongs to the region whose latitude band it sits in, the same bands the stretches use.
- **Winter.** The winter of year *y* runs from 1 November of *y*-1 to 31 March of *y*. It is usable for a buoy with readings on at least 60%
  of its days.
- **Storm index.** For each buoy and winter, the 95th percentile of daily maximum wave height, divided by that buoy's own average over
  usable winters in 1985-2013. So 1 is a usual winter. A buoy is used only with 12 or more usable winters in 1985-2013 and 4 or more in
  2019-25. A region's index for a winter is the middle value of its buoys. Stretch-years with no index are left out and counted.
- **Second run, same rules:** the single roughest day of the winter in place of the 95th percentile. If the two runs disagree on a verdict
  below, the verdict is "depends on the measure".

## Is the measure any good? (decided first)

Before 2014, healthy stretches should go low more often after rough winters. Compare the roughest third of region-winters with the calmest
third. *The measure is good enough if* stretches go low at least 1.2 times as often after the roughest third, and the 95% interval of that
ratio (resampling 1 degree blocks of coast) stays above 1. If not, the verdict on both attacks is **can't tell with this measure**,
whatever they show.

## Attacks that can wound the claim

It would then have to be reworded to "storms keep kelp down", which is already known.

9a. **Usual or calmer winters only.** Keep stretch-years whose storm index is 1 or less. Compare the return rate in 1985-2013 with 2019-25.
    *Wounds if* the later rate is more than two thirds of the earlier one. Needs at least 200 low stretch-years in the later group, or it is
    "can't tell".
9b. **Storms in the rule.** Add the storm index for the winter leading in, and for the winter before it, to the rule learned before 2014.
    Compare seen over expected for 2019-25 with and without them, on the same stretch-years. *Wounds if* it rises above two thirds.

## Reported, not a wound rule

- The average storm index in 2019-25 against 1985-2013, by region, and its value in 2023.
- The return rate in 2019-25 with 2023 left out.
- Everything again without Baja California, whose only buoys sit at its northern edge.

## Limits known in advance

One index per region and winter says nothing about which reefs were exposed. Buoys sit offshore, swell direction is ignored, and buoys
break in the biggest storms, which hides the worst days. Yearly peak canopy is usually reached months after winter, so it may not register
storms at all, which is what the check on the measure is for.

## Results (2026-12-28): depends on the measure, and neither measure wounds it

15 of the 22 buoys met the rule. Baja California has one (46047), at its northern edge. 545 of 4,977 low stretch-years had no index,
483 of them in Baja California, whose buoy record starts in December 1991.

| | 95th percentile (main) | Roughest day (second run) |
|---|---|---|
| Is the measure good? Going low after rough against calm winters, before 2014 | 15.8% against 8.5%; ratio 1.86 [1.24, 2.45]: **yes** | 13.0% against 9.6%; ratio 1.36 [0.88, 1.78]: **no** |
| 9a. Usual or calmer winters only | 34.8% a year before 2014 (1,077), 11.2% in 2019-25 (855); ratio 0.32 [0.21, 0.44] | 33.3% to 13.1%; ratio 0.39 [0.31, 0.48] |
| 9b. Storms in the rule, seen over expected | 0.33 without, 0.31 with | 0.33 without, 0.33 with |
| Verdict by the rules above | not wounded | can't tell with this measure |

**Overall, by the rule written first: depends on the measure.** The two runs do not disagree about the claim. The second measure failed
its own check, so it cannot count either way. In no run did the later return rate come near two thirds of the earlier one.

Reported, as planned:
- The winters of 2019-25 were not rougher than 1985-2013. Average index by region, south to north: 0.99, 0.97, 1.02, 0.97, 0.97.
- 2023 was rough: 1.14, 1.10, 1.13, 1.03, 1.03, and the roughest winter of 2019-25 in Baja California and Southern California.
- Without 2023, the 2019-25 return rate is 10.0% in place of 9.2%.
- Without Baja California both measures pass the check (ratios 2.20 [1.71, 2.85] and 1.57 [1.09, 1.98]) and neither wounds: 9a gives
  0.38 [0.18, 0.56] and 0.45 [0.32, 0.61], 9b gives 0.36 and 0.38.
- Before 2014, rough winters made stretches go low about twice as often, but did not slow returns: 37.2% came back after the roughest
  third of winters and 38.7% after the calmest (ratio 0.96 [0.82, 1.17]).

Nothing in the plan was changed during the run. The first data request used the wrong name for the wave-height column and returned an
error, before any data was seen.

**The claim after this.** Unchanged. Storms knock kelp down, and 2023 did. They do not explain why it has stopped coming back: the
return rate was 11% even after usual or calmer winters, and 2019-25 was no stormier than the years before.
