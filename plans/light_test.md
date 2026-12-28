# Did darker water empty the deep reefs?

Written 2026-12-15, before any water-clarity data was downloaded.

**What I already knew.** Kelp deeper than 14 m has collapsed since 2019 from Palos Verdes to San Diego, for divers and from space,
and not north of Santa Monica. It had not started in 2014-18. City of San Diego reports blame plankton blooms for low light in
2020-22. Deep plants live closest to the least light kelp can stand, so darker water should hit them first.

**Data.** Monthly satellite water clarity (Kd at 490 nm, how fast light fades with depth; higher is darker), 4 km pixels.
- Main record: ESA Ocean Colour CCI v6, 1997-2026, several satellites merged.
- Checks: MODIS Aqua (one satellite, 2002-2026) and VIIRS (another, 2012-2026).
Each kelp stretch gets the ocean pixels within 10 km that are seen in at least half the months. Kd at 490 nm is turned into Kd
for all the light plants use with Morel et al. 2007. Months are compared with the same calendar month, so gaps cannot fake a trend.

**Areas.** South: Palos Verdes to San Diego (latitude under 33.85). North: Santa Monica to Point Conception.

**Test 1, did it get darker?** Kd in 2019-25 over 2004-13 in the south, 95% interval from resampling whole years.
**Pass:** the interval is above 1, and the south darkened more than the north (the interval of south over north is above 1).

**Test 2, is it enough?** Light at depth z falls as exp(-Kd z). So if water is r times darker, a given light level sits r times
shallower. In 2004-13, 95% of canopy was above 21 m off San Diego and above 14 m from Palos Verdes to Dana Point. Since 2019 kelp
is nearly gone below 17 m and below 11 m. For light alone to do that, r has to be about 21/17 = 1.24 and 14/11 = 1.28.
- **Light alone could do it:** r is 1.25 or more in the south.
- **Light could be part of it:** test 1 passes and r is under 1.25.
- **Not light, as far as this can see:** test 1 fails.

**Test 3, do dark years hurt deep kelp more?** Each year 1998-2025 in the south: canopy cover over 14 m against 8 to 14 m (log ratio),
set against Kd the year before. **Pass:** rank correlation below 0 with p under 0.05 (shifting one series along the other, which
keeps runs of good and bad years together), and the same sign for year-on-year changes.

**Reported whatever they show.** Both check satellites. Spring only (February to June, when young kelp starts). 2014-18. Water 40 km or
more offshore, to see whether a change is coastal. Each year on its own.

**Known weak points.** The satellite sees the top few metres in 4 km squares, not the sea floor on a reef. It misses mud and bottom
layers. Pixels touching land are unreliable. A new satellite joining the merged record can look like a change in the water.

## Part 2, light at depth (written 2026-12-15, after part 1 failed and before this data was downloaded)

Part 1 failed all three tests: the southern surface water was no darker in 2019-25 than in 2004-13 (x0.97 [0.90, 1.04]). But a
satellite cannot see a dark layer near the bottom. The City of San Diego lowers instruments at its kelp stations off Point Loma and
records clarity and temperature by depth. Point Loma had about a quarter of all deep mainland canopy in 2004-13 (28 of 122 ha).

**Test 4, was it darker below the surface?** At the city's stations in and beside the Point Loma kelp bed (bottom 9 to 18 m), beam
attenuation worked out from percent light, averaged from 1 m down to the bottom. 2019-25 over 2004-13 by calendar month, 95%
interval from resampling years. **Light alone:** 1.25 or more. **Part of it:** interval above 1. **Not light:** neither.
Also reported: the bottom 5 m on their own, and 2020-22.

**The rival, looked at in the same files but not a test.** Deep water feeds kelp because it is cold and rich in nitrate; above about
14.5 C there is next to none. Share of profiles at 14 to 18 m that are colder than 14.5 C, 2019-25 against 2004-13.

## Results (2026-12-16)

**Light is not what emptied the deep reefs, as far as these records can see.**

| Test | Result | Verdict |
|---|---|---|
| 1. South darker, 2019-25 over 2004-13 | x0.97 [0.90, 1.04]; south over north x1.01 [0.97, 1.05] | fail |
| 2. Enough on its own (x1.25) | no | not light |
| 3. Darker year, less deep canopy the year after | r = -0.14, p = 0.22; year-on-year changes r = -0.39, p = 0.08 | fail |
| 4. Darker below the surface, Point Loma, 2019-24 | x0.92 [0.82, 1.03]; near the bottom x0.89 [0.79, 1.01] | fail |

**Checks.** MODIS alone x1.01 [0.88, 1.16]. Spring x0.92. 2020-22 x0.98 at the surface, x0.92 near the bottom. 5 km and 20 km give the
same answer. The records do see known dark water (autumn 2005, May 2020). Point Loma deep water offshore reads x0.91, so part of the
small clearing there could be the instrument.

**Against the result.** The water was unusually clear in 2012-18. Against those years 2019-25 is darker: x1.15 in the main record, x1.27
in VIIRS, x1.37 in MODIS. The main record changes less than the other two. Raising it by its gap with VIIRS gives x1.08 [1.00, 1.16], still
well short of 1.25. Deep canopy alone on year-on-year changes gives r = -0.43, p = 0.04; that was not the written test.

**Changes to the written plan.** Test 4 uses 2019-24, as the city files hold 6 profiles for 2025. Its "bottom 5 m" became the readings at
12 and 18 m (9 m at the three shallower stations), because the files keep only set depths. The first run of test 3 included Catalina and San
Clemente islands by mistake; leaving them out moved r from -0.11 to -0.14 and changed no verdict.

**Found along the way, not planned.**
- Deep canopy off San Diego crashed in 2016, not 2019: 121 and 217 ha in 2014 and 2015, 0.2 ha in 2016, at most 47 ha since, 8 ha so far in
  2026. Nobody dived deep sites off San Diego or Orange County in 2013-17, which is why the diver record put the start at 2019. Off Palos
  Verdes, divers had deep kelp holding through 2018.
- After 1998 (0.1 ha) it was back to 96 ha in 2001 and 212 ha in 2002. After 2016 it was not.
- Water near the bottom at Point Loma: +1.3 C in 2014-18, +0.4 C [0.1, 0.6] in 2019-24. Readings at 18 m colder than 14.5 C: 81% in
  2004-13, 57% in 2014-18, 74% in 2019-24.
- A rule from bottom temperature fitted to 2000-13 does not work after: it expects 13 ha in 2014-15 (saw 162) and 58 in 2019-24 (saw 10).
