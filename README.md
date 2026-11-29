# Vibration Trend Classification and Onset Estimation

[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/edanteuu/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/edanteuu/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): classify a vibration
time series (log10 space) as `sustained_rise`, `step_stable`, `spike_recovery`, `no_change` or `insufficient_data`, and estimate
the onset time of a confirmed change.

## How it works

`main.py` (Python standard library only, deterministic) reads each `.in` file in `MAKEFUN_INPUT_DIR` (JSON: `timestamps` + `values`)
and writes the matching `.out` file (`{"label", "onset_time"}`) in `MAKEFUN_OUTPUT_DIR`.

1. **Inactive floor** — low readings are split off with 1-D 2-means (validated: the low cluster must be small in value, have ≥ 3
   readings, and sit far below the active cluster); a large log gap is the fallback.
2. **Rules A/B** — fewer than 15 active readings, or an active span under 14 days, is `insufficient_data`.
3. **Change detection** — a binned baseline curve (baseline = median of the first three bins); a two-line kink scan with an
   F-test finds the change, and a direct elevation gate (peak several bin-scatters above the baseline) catches short spikes and
   slow rises the F-test misses. The change start is the earliest of the kink start and the curve's own half-level rise.
4. **Shape** — the post-change level returning toward the baseline is a spike; a jump that takes days to climb from 10% to 90%
   of its level is a rise; anything else that holds its level is a step. Brief transients are ignored.
5. **Rule C** — a departure only at the very end, with 2–5 elevated readings inside 7 days, is `insufficient_data`.
6. **Onset** — half-level crossing for step/spike; for a rise, a quadratic fit to the binned curve extrapolated back to the
   baseline (a threshold crossing from the change start as fallback).

## Run it

```bash
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```

## Results

- Dev examples: **7/8** (only dev-1's rise onset is off — 33.9 vs the true 42.1; its label is right).
- Synthetic stress sets (200 cases each, 40 per label, generated to match the dev noise/change ratios): label accuracy
  **82.5% / 87.5% / 86.5%** and strict pass (label + onset within 4 days) **71% / 77% / 76.5%** across seeds 1/2/3.
  Known weak spots: rise onsets (accelerating rises stay near the baseline for days, so the onset is hard to pin down) and
  telling a wandering baseline apart from a small spike.

## Licence

MIT — see LICENSE.

---

Built for [make.fun](https://make.fun/?ref=bffn9jba&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).
