# Vibration Trend Classification

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/jawaddevisser-coder/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/jawaddevisser-coder/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty on make.fun.

`main.py` (Python 3.13, standard library only) reads one irregularly
sampled vibration series and reports its trend plus, for a change,
when the baseline first departed.

## How it works

All analysis runs in log space, since amplitudes span decades:

1. **Inactive floor split** — inactive periods log very low floor
   readings. The lowest cluster behind a wide gap in the sorted
   log-values is dropped; everything above it is active.
2. **Robust bins** — active readings are reduced to per-bin medians
   (median-of-3 smoothed for step/rise fitting, raw for spike
   fitting, because smoothing erases a one-bin elevation).
3. **Three shapes, one winner** — a step (two constants), a sustained
   rise (flat, then a straight line through the kink) and a spike
   (elevated middle that recovers toward baseline) are fitted by
   least squares and compared by BIC.
4. **Confirmation rules** — a change needs at least 6 pre-onset
   readings spanning 10 days and 7 post-onset readings spanning 14
   days. A clear but unconfirmed late departure is
   `insufficient_data`; a small shift, a decayed transient, or a
   return to an earlier regime is `no_change`.

Onset is refined to the midpoint between the last pre-level reading
and the first post-level reading near the detected boundary, so an
onset inside a sampling gap lands inside that gap.

## Local check

All 8 public examples pass the kit's own checker
(`examples/reference/checker/main.ts`), and the classifier also
passes 54 synthetic cases covering every label (steps with ramps,
two-stage and accelerating rises, spikes, drift, regime returns,
restart transients, rule-A/B/C insufficient data). A 30,000-reading
series classifies in about 0.1 s, well under the 1.2 s cap per case.

## Run

```sh
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 main.py
```

Each `*.in` file (one JSON line: `{"timestamps": [...],
"values": [...]}`) produces a same-stem `*.out` file with exactly
`{"label": ..., "onset_time": ...}`.
