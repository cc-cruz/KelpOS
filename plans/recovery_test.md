# Why did San Diego's deep kelp come back after 1998 and not after 2016?

Written 2026-12-16, before the wave data and the city's 1990s water data were downloaded, and before any measure below was set
side by side for the two recoveries.

**Already seen, so not blind.** Deep canopy off San Diego by year (0.1 ha in 1998, 212 in 2002; 0.2 in 2016, at most 47 since).
Temperature near the bottom at Point Loma for 2000-24. Surface darkness by year from 1998. Earlier work here on the whole mainland found
that distance to living kelp and water temperature do not explain the poor regrowth since 2019.

**Already published.** Scripps scientists report the stalled recovery to the City of San Diego (April 2024; May 2026). They put it down to
low-growing algae on shallower reefs, low light deeper than 16 m in 2020-22, surface heat, and few adult plants nearby. They do not weigh
these against the recovery after 1998. That comparison is the only thing here that might be new.

**Kelp.** Canopy over reefs 14 to 30 m deep, San Diego County, highest quarter of each year. One series per 0.05 degree stretch
with 20 or more such pixels.

## Test 1. Is the missing recovery outside the ordinary ups and downs?

Rule: this year's canopy from last year's, per stretch, on a log scale with 0.5% cover added. Fitted on 1985-2013 without 1998-2002. Run it
forward freely 4,000 times from the crash, adding whole-year errors drawn from the fitted years, and total the stretches.
- The rule must first get the recovery it never saw: 1999-2002 mean canopy inside its 90% range. If not, stop here.
- **Pass (it is unusual):** the 2017-25 mean falls below the 5% mark. **Fail:** it does not, and the gap needs no special cause.
- Also run from the 1988 and 1993 crashes.

## Test 2. Which cause could explain it?

Each is added to the rule on its own, then all together. Kelp year runs October to September.

| Cause | Measure | Covers |
|---|---|---|
| Cold, rich water | share of days under 14.5 C, 5 m down at Scripps Pier | 1984-2025 |
| Surface heat | days at 23 C or more at the pier surface, the summer before | 1984-2025 |
| Storm waves | strongest wave power held for a day, October to April, buoy 46025 | 1984-2025 |
| Kelp nearby | canopy at any depth within 1 km of the deep reef, the year before | 1984-2025 |

A cause **could explain it** only if all three hold:
1. it points the expected way and improves predictions of left-out years in 1985-2013;
2. with it, the observed 2017-25 mean is inside the rule's 90% range, and the middle run moves at least half way from test 1 to
   what was seen, on a log scale;
3. the rule still gets 1999-2002.

## Reported whatever it shows

- The four measures, surface darkness, and temperature near the bottom at Point Loma, 1999-2002 against 2017-20 and 2021-25.
- What grew on the deep reefs according to divers, 2011-12 against 2018-25. They did not survey here after 1998, so this cannot be compared.
- The same tests with reefs 8 to 14 m deep, and with Palos Verdes to San Diego instead of San Diego alone.

**Known weak points.** Two recoveries are two events, and stretches share the same weather, so years and not stretches are the sample.
Landsat sees only kelp at the surface, so hot summers could hide living plants. The buoy is off Santa Monica, about 170 km from San
Diego. Light at the sea floor and low-growing algae have no open record here for 1998-2002.

## Results (2026-12-16)

**Test 1 passes: the missing recovery is outside the ordinary ups and downs.** The rule gets 1999-2002 (seen 101 ha, expected 57, 90% range
14 to 165). For 2017-25 it expects 73 ha (31 to 163) and 17 were seen; 0.4% of runs are as low.

**Test 2: no cause passes.** Deeper than 14 m, San Diego County, 24 years fitted:

| Cause | Error in left-out years | Expected 2017-25 | Runs as low | Verdict |
|---|---|---|---|---|
| Cold, rich water | x1.03, no better | 67 ha | 0.5% | fail |
| Surface heat | x1.04, wrong direction | 89 ha | 0.1% | fail |
| Storm waves | x1.07, no better | 72 ha | 0.7% | fail |
| Kelp nearby | x1.01, no better | 61 ha | 0.7% | fail |
| All four | x1.32, worse | 62 ha | 0.6% | fail |

At 8 to 14 m and for Palos Verdes to San Diego the story is the same (0.9% of runs as low in both). At 8 to 14 m storm waves do improve the rule
(x0.88) but do not explain the shortfall.

**Side by side.** Cold days a year at the pier: 77 in 1999-2002, 12 in 2017-20, 53 in 2021-25, usual 46. Hot surface days: 3, 37, 16, usual 9.
So the first four years after 2016 were far worse, and the last five close to normal apart from surface heat.

**Attempts to break test 1.** Added cover 0.1% or 2%; learned on 1985-97 only (1.0%), 2003-13 only (0.0%), all years to 2013 (0.6%) or to 2015 (0.4%);
errors drawn in streaks of 3, 4 or 5 years (0.6%, 0%, 0%). None changes it. The nearest earlier slump is 1991-99 at 29 ha a year.

**Added after seeing the results.**
- Restarted from 2020: expects 74 ha for 2021-25 (23 to 193), saw 11 (0.5%). With all four causes 54 ha (1.0%).
- Santa Monica and north, same rule: 52 ha seen, 94 expected (50 to 162), 6.3% as low. Short as well, but inside the range.
- Low-growing kelps on deep San Diego reefs: 22 to 59 per 100 m2 from 2011-12 to 2019-25, up at 4 of 6 sites. Los Angeles and Orange, where
  deep giant kelp vanished too: 47 to 44. Santa Monica and north: 19 to 191. Young giant kelp the year after, within sites: r = +0.06, p = 0.29.

**What this cannot say.** Not explained is not ruled out: 24 years is a short record and the rule learned little from any cause. Nothing here
measures low-growing kelp or light at the sea floor after 1998.

**Reading of the published reports.** Scripps to the City, April 2024: recovery to dominance at 0 of 20 sites, partial recovery then collapse
at 10. Scripps to the City, May 2026: regrowth at some sites in 2023-25, short of past peaks.
