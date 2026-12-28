# Trying to kill the coastwide result

Written 2026-12-16, before any attack below was run.

**The claim.** Depleted stretches of coast have become much slower to come back. A stretch is low when its yearly peak canopy falls under
10% of its good year, and back when it passes 25%. Before 2014, 34% of low stretches came back each year. In 2019-25 it was 9%, when a rule
learned before 2014 expects 27%.

**Why it is suspect.** It was not planned ahead. 2019 was picked after seeing the data. The good year was set from years before 2014 only, so
those years had a hand in their own yardstick and later years did not.

## Attacks that can kill it

The claim is **dead** if any one of these lands.

1. **The yardstick.** Set the good year from 1984-98 only. Compare 2019-25 with 1999-2013: neither had a hand in it. *Lands if* the later
   return rate is more than two thirds of the earlier one, or the 95% interval of their ratio (resampling 1 degree blocks of coast) reaches 1.
2. **Stubborn reefs piling up.** Suppose nothing changed, but each stretch has its own fixed chance of coming back, so hard cases collect
   over time. Learn the spread of those chances before 2014, then play 2014-25 forward 2,000 times with the falls that really happened by
   region and year, and good and bad years drawn from before 2014. *Lands if* the seen 2019-25 rate is inside the 95% range.
3. **The picked window.** Slide a 7-year window over 1987-2013, learning the rule from the other years before 2014 each time. *Lands if* any
   earlier window falls as far short (seen over expected) as 2019-25.
4. **One region carrying it.** Leave out each of the five regions in turn. *Lands if* seen over expected rises above two thirds without any one.
5. **All at once.** Good year from 1984-98, stubbornness learned on 1999-2013, then attack 2 again. *Lands if* the seen rate is inside the range.

## Attacks that can wound it (the claim would have to be reworded)

6. **The satellites.** Landsat 5 ended in 2011, Landsat 8 began in 2013, 9 in 2021. More looks in a year make a high peak likelier. Add the
   number of looks to the rule, and repeat with big beds only. *Wounds if* seen over expected rises above two thirds.
7. **No satellite at all.** Same definition on giant kelp counted by divers, good year from all years. *Wounds if* divers show no slowdown.
8. **It was just hotter.** Only stretch-years within half a degree of normal, or cooler. *Wounds if* the later return rate is more than two
   thirds of the earlier one. Then the claim becomes "heat keeps kelp down", which is already known.

## Fresh data

January to September 2026 has not been used in any coastwide analysis. Share of low stretches back by September, against the same measure
in earlier years. Reported, not a kill rule, because 2026 had a heatwave.

## Results (2026-12-16): alive, but reworded

| Attack | Result | Landed? |
|---|---|---|
| 1. Yardstick from 1984-98 | 39.7% a year in 1999-2013, 11.3% in 2019-25; ratio 0.28 [0.19, 0.37] | no |
| 2. Stubborn reefs piling up | expects 24% to 47% a year, seen 9.2% | no |
| 3. Any earlier 7-year window | lowest 0.77 of expected (2000-06); 2019-25 is 0.34 | no |
| 4. Leave out each region | 0.31 to 0.39 | no |
| 5. Yardstick and stubbornness at once | expects 28% to 49%, seen 11.3% | no |
| 6. Looks, big beds | 0.34, 0.29 | no |
| 7. Divers, no satellite | 23.7% to 8.5% a year at 97 sites; ratio 0.36 [0.08, 0.60] | no |
| 8. Same temperature | half a degree warm or cooler: 37.8% to 8.2%; ratio 0.22 | no |

Fresh data: 1.8% of 224 low stretches were back by September 2026, against 30.5% by September in 1985-2013. 2026 had a heatwave.

One fix during the run: the diver counts are per m2 and the cut-off for a usable site assumed per 100 m2. Only units changed.

**Added after seeing these results.**
- *When did they fall?* Stretches that fell in 2014-16 came back at 3.5% a year in 2019-25 (708 of the 1,476 low stretch-years). New falls since 2019:
  50% back within three years, against 77% before 2014; ratio of yearly rates 0.54 [0.40, 0.67]. Falls in 1999-2004 came close (26% a year
  against 22% now). So most of the slowdown is one event that never healed, plus a weaker sign that new falls heal at half speed.
- *Satellite drift.* At 156 sites with kelp pixels within 500 m, satellite canopy per diver-counted frond in 2019-25 is x0.71 [0.58, 0.86] of 1999-2012
  pooled, but x1.10 [0.90, 1.32] in the south and x0.79 [0.57, 1.21] farther north. Raising satellite canopy since 2019 by 1.4, 1.7 and 5 times
  gives seen over expected of 0.39, 0.39 and 0.57. Drift cannot explain it.

**The claim now.** Kelp stretches flattened in 2014-16 have mostly not come back, far beyond anything since 1984, and in normal water too.
Stretches that fall now recover at about half the old speed. No cause is shown.
