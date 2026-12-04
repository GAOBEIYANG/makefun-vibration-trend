# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/GAOBEIYANG/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/GAOBEIYANG/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty "Vibration Trend Classification and Onset
Estimation". Classifies an irregularly sampled vibration series into one of
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`, and estimates the onset time of any change.

## Files

- `main.py` — the whole program (Python 3.13, standard library only).
- `LICENSE` — MIT.
- `README.md` — this file.

## How to run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

Every `*.in` file in the input directory is processed; for each one a
matching `*.out` file is written to the output directory (same stem).
Input is a UTF-8 JSON object `{"timestamps": [...], "values": [...]}`;
output is one JSON line `{"label": ..., "onset_time": ...}` with
`onset_time` a number for the three change labels and `null` otherwise.
The program is deterministic (no randomness, no clock, no network) and
runs in well under a second even for 30,000-point inputs.

## Approach

All statistics are computed in log space (amplitudes are positive and the
noise is multiplicative):

1. **Active/inactive split.** Low inactive floor readings are separated at
   the lowest >=5x gap in sorted log values. Guards keep a genuine large
   step from being mistaken for a floor (a temporal prefix with both
   sides long enough for a confirmed change, unless >=8x below) and keep
   isolated high glitches from being mistaken for an active level (the
   upper cluster must be temporally clustered).
2. **Insufficient-data rules A/B.** Fewer than 15 active readings, or an
   active span under 14 days, is `insufficient_data` regardless of shape.
   Glitches during active periods still count as active readings.
3. **Glitch filter.** Isolated spikes/dips are flagged with a rolling
   median + MAD filter and excluded from level analysis (kept for
   counting and timing).
4. **Operating levels.** If two recurring levels alternate in time (two
   well-separated clusters in log values, both present in the first and
   last thirds of the span, found by 2-means), only the upper level is
   tracked. A temporally separated cluster is change structure.
5. **Shape classification.** Baseline (40th percentile of early level
   points), end level and windowed peak level (70th percentile of log
   values in 7-day windows) decide between no change, a persistent shift
   (step vs. rise by comparing the first and last thirds after the
   changepoint) and a spike (a sustained elevated block that recovers
   most of the way back, verified at point level). Confirmed changes
   must meet the brief's minimums (>=6 readings spanning >=10 days
   before onset, >=7 spanning >=14 days at/after).
6. **Onset estimation.** A two-mean changepoint split locates the change;
   a walk-back to the first sustained departure from the pre-change
   baseline gives the bracketing readings, whose midpoint is reported.
   For gradual rises the walk-back is re-anchored a few times to a very
   local baseline (the 10 days just before the current estimate) so an
   early onset is not missed, with guards against chasing baseline
   wander. Step walk-backs are time-limited so pre-step wander cannot
   pull the onset away from the changepoint.
7. **Rule C.** A clear upward departure confined to the last 2-5 active
   readings (after glitch exclusion) whose tail span by the midpoint
   rule is <7 days is `insufficient_data`, unless it is a restart
   transient (long gap before, decaying tail) or a return to an earlier
   high regime. An earlier confirmed change takes precedence.

## Verification

- All 8 public dev examples pass the kit checker (label correct; onset
  within 4 days of the bracketing readings).
- 24 additional synthetic cases (clean cases per label, rule A/B/C
  boundaries, floor stretches, restart transients, overshoot, two-stage
  and early-onset rises, glitches, heavy-tailed noise, a 30,000-point
  stress case) all pass.
- Two runs over the dev set produce byte-identical outputs.

---

Entered on [make.fun](https://make.fun/?ref=pm5fx8q7&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards
