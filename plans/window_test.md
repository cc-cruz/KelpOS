# Is there a rescue window?

Written 2026-12-16, after counting how many stretches were at risk and before running any test below.

**The idea.** A stretch that falls has about three years in which it can come back. From year four it is locked in.

**Where it came from.** A table already on the dashboard. Since 2014 low stretches came back at 21%, 21% and 23% a year in their first three
years and 8%, 7% and 4% after that. The idea was made from these numbers, so they cannot also prove it.

**What has already been seen.** Stretches that fell since 2019 came back at 22% a year in years 1-3 (450 stretch-years) and 17.5% over all 607.
So about 6 of the 157 stretch-years at year four or later were returns, roughly 4%. The raw drop in the newer wave is therefore known, and it
does not count as a pass by itself. How it compares with other stretches in the same calendar years, and with what "easy reefs leave first"
predicts, has not been looked at.

Counts at risk at year four or later: fell 2014-16, 714; fell 2017-18, 53; fell 2019-21, 157 (68 stretches, 11 one-degree blocks, 2023-25).

## Tests that can kill it

The window is **dead** if any one of these fails.

1. **Same years, newer wave only.** Stretches that fell in 2019 or later. Compare year four onward with years 1-3 in the same calendar year and
   region. *Passes if* the matched ratio of return rates is at most 0.5 and its 95% interval (resampling 1 degree blocks) stays under 1.
   This rules out "year four just means after 2018".
2. **Easy reefs leave first.** Give every stretch its own fixed chance of coming back, plus good and bad years and regional differences. Learn
   all of that from years 1-3 only, since 2014. Then play year four onward 4,000 times with no clock in it. *Passes if* the seen rate is below
   the 95% range, both for all falls since 2014 and for falls since 2019 alone.
3. **The clock itself.** One model of all low stretch-years since 2014 with calendar year, region and each stretch's own fixed chance, plus a
   switch that turns on at year four. *Passes if* the switch at least halves the odds of coming back, with its 95% interval (resampling
   blocks) under 1.

## Tests that can reword it

4. **A deadline or a slow fade?** Move the switch to every year from one to eight, and compare with a smooth fade. "Three years" stands only if
   a switch after year three or four fits best and beats the smooth fade by at least 2 points of AIC. Otherwise it is "sooner is better".
5. **New or normal?** The same switch on falls before 2014. If it is as strong there, the window has always existed.
6. **Divers.** The same comparison at dive sites since 2014. Reported with its counts, which may be too small.

A pass shows a pattern in time. It would not show that helping a reef inside the window works.

## Added 2026-12-16, after tests 1 to 6 passed

Test 2 was too easy on the idea. It let reefs differ smoothly, but not fall into separate kinds, such as "bounces back" and "never will".
That matters because the two stories give opposite advice. With a clock, help goes to reefs that just fell. With two kinds, many of those
would come back alone, and help belongs on the ones that did not.

**2b. Any mix of kinds.** Same model as test 3, but the fixed chances can follow any distribution, including never. Once with one chance per
stretch, once with a new chance for every fall. One fit of each has been seen: the model with no clock already gives most of the drop, and
the switch still comes out at 0.18 to 0.32 of the odds. The intervals have not been seen. *The clock stands only if* the 95% interval
(resampling 1 degree blocks) stays under 1 in all four: both versions, for all falls since 2014 and for falls since 2019 alone.

## Results (2026-12-16): the drop is real, the window is not shown

| Test | Result | Verdict |
|---|---|---|
| 1. Same years, newer wave | matched ratio 0.15 [0.02, 0.46]; 6 of 157 against 44 of 202 | pass |
| 2. Easy reefs leave first, smooth spread | all falls: expects 9.5% to 18.0%, seen 3.6%; since 2019: 5.7% to 25.8%, seen 3.8% | pass |
| 3. The clock | odds 0.27 [0.13, 0.47]; falls since 2017 alone 0.28 [0.02, 1.83] | pass |
| 4. Deadline or fade | switch after year 3 gains 20.0 AIC, a fade 3.3 | deadline |
| 5. Before 2014 | odds 0.62 [0.40, 0.90]; 28.8% a year still came back from year four | mostly new |
| 6. Divers | 25 of 150 in years 1-3, 7 of 128 after | agrees, small |
| **2b. Any mix of kinds** | all falls 0.29 [0.11, 0.54] and 0.32 [0.12, 0.54]; **since 2019 0.22 [0.03, 2.52] and 0.18 [0.03, 1.03]** | **fail** |

Also checked after the fact: within 1 degree blocks 0.27 [0.14, 0.48]; equally bare reefs 0.32 [0.13, 0.47]; also same canopy nearby and temperature
0.32 [0.16, 0.56]; first fall only 0.34 [0.21, 0.72]. Year three was the best cut for four of five ways of drawing the low and back lines.
Long-fallen reefs did worse than newly fallen ones in all eight years, 2018-25.

**What stands.** Since 2014, a stretch still low after three years came back 33 times in 924 yearly chances (3.6%).
**What does not.** That time is what locks it in. Two kinds of reef and no clock give 27, 20, 13, 6, 6, 5% for falls since 2019; seen 27, 20, 14, 2, 6, 5%.
Do not call it a rescue window. The two stories give opposite advice about which reefs to help first.
