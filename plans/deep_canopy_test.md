# Does the satellite confirm the loss of deep kelp?

Written 2026-12-15, before any depth data was downloaded.

**Claim to test.** Dive surveys at 26 Southern California mainland sites show full kelp plants since 2019 at x1.28 of their
2004-13 density under 8 m, x0.44 at 8 to 14 m and x0.13 deeper than 14 m. Nearly all the deep sites come from one survey
team. If the loss is real, the Landsat canopy record, which divers had no part in, should show it too.

**Step 0, the depth map has to be good enough.** Compare it with the depths divers wrote down at their sites. The middle
error must be 3 m or less. If it is not, stop and find a better map.

**Data.** Every kelp pixel in a Southern California stretch, given a depth from the map, kept if 2 to 30 m deep. Bands are the
divers' bands: under 8 m, 8 to 14 m, over 14 m. Per stretch, band and quarter: mean canopy over the pixels seen, if at least
half were seen. Per year: the highest quarter, if at least 3 quarters count. A stretch is used if it has 20 or more pixels in
both the shallow and the deep band.

**Main number.** Canopy in 2019-25 over canopy in 2004-13, deep band, divided by the same ratio for the shallow band.
Totals over mainland stretches, 95% interval from resampling stretches.

**Pass:** the whole interval is below 1. **Fail:** it is not.

**Supporting checks, each reported whatever it shows**
1. Stretches with no dive site within 4 km show it too. These are places divers never looked.
2. 2014-18 does not show it (divers saw no deep loss then).
3. It is weaker at the Channel Islands (divers: x0.51 deep against x0.88 shallow).
4. No earlier 7-year window, set against the 10 years before it, shows a deep loss as large.
5. The middle band falls between the other two.

**Known weak points.** Landsat sees only canopy at the surface, pixels are 30 m, and water over a deep reef can hide canopy at
high tide or in strong current. Those would have to change after 2018 to fake a loss.

## Change made after step 0, before any canopy result was seen (2026-12-15)

Step 0 as written failed narrowly: across 159 sites the middle error is 3.4 m against a limit of 3 m. Mainland sites alone
pass (2.5 m, 56 sites). Island sites do not (4.1 m, 103 sites, map too deep by 3.5 m).

The rule said to stop. Instead the main test goes ahead, because it uses mainland pixels only, and supporting check 3 (the
islands) is reported but not counted either way. The rule should have been set per zone. Any result carries this note until it
is repeated with a better map. Errors in depth put pixels in the wrong band, which blurs a real difference more than it makes one.

## Result (2026-12-15)

**The planned number passes:** deep against shallow x0.33 [0.18, 0.60] over 27 mainland stretches.

**The test was badly designed.** It sums all stretches. About 80% of the deep canopy is off San Diego, where every depth
collapsed, and most shallow canopy is farther north. So the number partly compares places. Comparing depths only within each
stretch (added after seeing the result), over 14 m against under 8 m:

| Area | Within-stretch change | 95% interval |
|---|---|---|
| Whole mainland | x0.73 | 0.30 to 1.17 |
| Los Angeles and Orange, 8 stretches | x0.02 | 0.01 to 0.06 |
| San Diego County, 10 stretches | x0.33 | 0.09 to 0.91 |
| Santa Monica and north, 9 stretches | x1.33 | 0.74 to 1.66 |

**What we claim:** deep loss confirmed off Los Angeles and Orange, partly off San Diego, not seen north of Santa Monica. Not a
mainland-wide claim.

Supporting checks, using the planned pooled number: (1) undived places, cannot tell, only 2 stretches; (2) 2014-18 clean, x1.09;
(3) islands x0.47, not counted; (4) no 7-year window that ends before 2019 is below x0.80; (5) middle band falls between, yes.
Against 1984-93 instead of 2004-13 the pooled number is x0.71 [0.35, 1.22]: deep kelp was unusually plentiful in 2004-13.

**Palos Verdes (added after a search turned up the urchin clearing there).** The shallow gain off Los Angeles and Orange comes
from the 5 Palos Verdes stretches (25 to 37 ha), where urchins have been cleared since 2013. The 3 Orange County stretches lost
kelp at every depth. The deep loss is the same inside and outside Palos Verdes, for divers (x0.14 and x0.12) and from space.
So "kelp retreated to the shallows" is not supported. "Deep kelp collapsed from Palos Verdes to San Diego" is.
