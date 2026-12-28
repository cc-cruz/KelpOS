# Can we say which fallen reefs will come back?

Written 2026-12-16, after counting the stretches to call and before fitting any model. Step 2 of the three-step plan.

**The test.** Stand at the end of 2019. 218 stretches are low: 84 fell that year, 13 have been low two or three years, 121 longer. Using nothing
later than 2019, rank them by the chance that canopy passes 25% of a good year at least once in 2020-25. Then look.

**What has already been seen.** Counts by the year a stretch fell. Of those that fell in 2019, 49 of 84 came back. Of those that fell in 2014-18 and
were still low, about 21 of 122 did. So "new falls return, old ones do not" is already known to be a good guess, and it is the one to beat.
Return rates by region since 2014 have also been seen. No ranking of single stretches has been looked at.

**What the model may use.** Years low, canopy last year and last quarter, the best and average canopy of recent years, how often and how fast the
stretch has returned before, canopy and low stretches nearby, region, bed size, latitude, usual summer temperature, and temperature
over the last two years. No urchins (too few sites) and no depth (does not cover the whole coast).

**Picking the model.** Candidates: a straight-line model and boosted trees that learn six-year outcomes directly, and a straight-line model of
yearly chances rolled forward. Each with a short and a long list of clues. The winner is the one that ranks best on average when standing at the
end of 1999 to 2013, each time knowing only what came before. The code cuts off everything after 2019 at this stage. Only the winner is scored.

**Simple guesses.** Years low. Canopy last year. Region. Past return rate for that region and years low. Share of the past spent low. The model
faces whichever of these does best on 2020-25, chosen after the fact, which favours the guess.

Ranking score: the chance that a returning stretch is ranked above one that did not return. 50% is a coin flip.

## Pass marks, both needed

1. **All 218.** The model beats the best simple guess by at least 5 points, with a 95% interval for the gap (resampling 1 degree blocks) above zero.
2. **The 97 down three years or less,** where years low says little and where the choice of who to help is made. The model scores at least 70%
   with its interval above 50%, and beats the best simple guess there.

## Also reported

- The quarter of stretches the model is surest will stay down: how many did, against the same list from the best guess.
- The same model standing at the end of 2020, 2021 and 2022 and looking three years ahead. If it loses to the best guess in two of three, a pass on 2019 is
  put down to luck.

If it fails, we write up what we have and stop. If it passes, step 3 is dated predictions for the reefs hit in 2026.

## Results (2026-12-16): fail

Winner of the contest on 1999-2013: boosted trees with the short list (66.1%). Years low alone already did better there (67.7%).

| Scored on 2020-25 | All 218 (72 back) | Down three years or less, 97 (51 back) |
|---|---|---|
| The model | 58.0% [43.0, 73.7] | 52.9% [34.6, 66.7] |
| Best simple guess | 74.7%, share of past not low | 64.8%, region and years low |
| Gap | -16.7 points [-31.5, -3.0] | -11.9 points [-26.4, -0.9] |

**Mark 1: fail. Mark 2: fail.** The 54 it was surest would stay down: 48 did. The best guess: 49.

Three years ahead from 2020, 2021 and 2022 the model ranked at 81%, 82% and 80%, within -2 to +4 points of the best guess, and no gap was clear of zero.

**Why.** Of the low stretches it learned from, 84% were back within six years. In 2020-25 it was 33%. It gave Northern California 97% and 6% returned.

**Added after scoring, to explain and not to rescue.** The other five models on the same test: 64%, 62%, 59%, 78% and 83%. The last two learn yearly chances, so
they could use 2014-19, after the change. The 83% one gets 68% on newer falls and would still have missed mark 2. It is the best of six chosen with the
answers known, so it is not evidence. Only years after 2025 can test it.

One fix before any score was seen: the script stopped at 2026, whose last quarter is not in, and now stops at 2025.

By the rule above we write up what we have and stop.
