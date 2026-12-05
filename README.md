# Vibration Trend Classification and Onset Estimation

[![make.fun · vibration trend classification](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/GuoliangCui/vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/GuoliangCui/vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun competition
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

`main.py` (Python 3, standard library only, deterministic, no network)
reads every `*.in` file in `$MAKEFUN_INPUT_DIR` — one JSON object
`{"timestamps": [...], "values": [...]}` per file — and writes the matching
`*.out` file in `$MAKEFUN_OUTPUT_DIR` containing
`{"label": <label>, "onset_time": <number|null>}`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

## Method

The raw series is first split at the **idle floor** (the series minimum):
readings at the floor are machine-off gaps and are excluded from the
analysis; only *active* readings are classified. On the active series a
centred rolling median (up to 7 readings) suppresses glitches and one-off
spikes before any statistic is computed.

1. **Evidence rules first** (from the competition requirements):
   - fewer than 15 active readings → `insufficient_data`;
   - active span under 14 days → `insufficient_data`;
   - a decisive departure confined to the last 2–5 elevated readings and
     under 7 days → `insufficient_data` (a change that recent cannot be
     confirmed yet).
2. **Baseline model**: the first quarter of the smoothed active series
   (6–40 readings) gives a robust baseline level (median) and a departure
   margin combining baseline jitter (median absolute step), baseline
   spread, and a 10%-of-level floor.
3. **Excursion analysis**: the longest run of readings above the departure
   level is the candidate change.
   - If the series **returns to the baseline** after the excursion
     (a sustained recovery run, or the final readings back at baseline)
     → `spike_recovery`; the onset is the excursion start refined by
     backward extrapolation of the excursion's rising edge.
   - If the excursion's tail is **still climbing** — its recent trend is
     positive and stronger than the climb needed to explain the level
     gain, or the level itself jumped late — → `sustained_rise`.
   - Otherwise the level settles at a new plateau → `step_stable`.
   - No decisive excursion → `no_change`.
4. **Onset estimation**: reported onsets are active-reading timestamps.
   - Steps: the crossing reading, refined by linear extrapolation of the
     transition edge (handles ramped transitions and sampling gaps).
   - Rises: a two-segment hinge fit (flat baseline + least-squares line)
     over the transition window, then a walk-back over the climbing part
     that stops at any flat stretch (a plateau or an operating-level
     regime is not the onset). The refined onset is rejected if the level
     falls back to the baseline between it and the decisive crossing
     (a rise whose first stage is a clean step keeps the crossing).

A change is only reported when it satisfies the confirmation geometry of
the requirements: at least 6 pre-onset readings spanning 10 days and at
least 7 post-onset readings spanning 14 days; otherwise the label falls
back to `no_change`.

## Tests

- **Kit dev examples**: all 8 pass the kit's official reference checker
  (`examples/reference/checker/main.ts`), including the regime-switching
  sustained-rise case, the ramped step, and the mid-spike onset case.
- **Synthetic suite** (`test_synthetic.py`, 26 cases): flat series,
  duty-cycle baselines, linear / accelerating / decelerating / two-stage
  rises, abrupt and ramped steps, a step across a sampling gap, a step
  with overshoot, spikes with full and partial recovery, all three
  `insufficient_data` rules, glitch and restart-transient rejection,
  negligible drift, falling series, floor-gap handling, heavy noise, a
  small step, a cyclic baseline with a step, a non-recovering spike, and
  a 30,000-point performance case (solves in ~0.1 s against the 1.2 s
  per-case cap). All 26 pass.

Run them with:

```sh
python3 test_synthetic.py
MAKEFUN_INPUT_DIR=<kit>/examples/input MAKEFUN_OUTPUT_DIR=/tmp/out python3 main.py
```
