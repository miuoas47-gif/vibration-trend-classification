# vibration-trend-classification

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=vibration-trend-classification)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/miuoas47-gif/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=vibration-trend-classification)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/miuoas47-gif/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=vibration-trend-classification)

Entry for make.fun's "Vibration Trend Classification and Onset Estimation" bounty: one file, `main.py`, in pure Python 3.13 standard library. It reads an irregularly sampled vibration series, identifies its underlying trend, and estimates the start of any lasting or temporary change.

## How it works

Everything is analysed in log10 space, where the multiplicative vibration levels become additive shifts:

1. **Floor readings** — inactive periods log readings far below the operating level. The largest gap in the sorted log-values splits the low cluster off when it is a minority and either interleaved in time with the rest or a full dex below it.
2. **Glitches** — an isolated reading far from the median of its neighbours (both sides back near that median) is a sensor glitch. Glitches keep their timestamps for the data rules but not their values.
3. **Data rules** — fewer than 15 active readings, or an active span under 14 days, is `insufficient_data`, whatever the shape.
4. **Change-point search** — on a 7-reading rolling median, a step model (two means) and a broken-line model (a slope change) are scored with prefix sums.
5. **Shape** — a post-onset level that falls back most of the way toward the baseline is a `spike_recovery`; a level that keeps climbing is a `sustained_rise`; otherwise it is a `step_stable`.
6. **Onset** — for a step or a spike, the persistent jump: the split whose level stays shifted in a delayed window, so a brief restart transient does not win. For a sustained rise, the first sustained local-slope crossing after the broken-line split. A departure with too few post-onset readings or too short a post-onset span is `insufficient_data`, unless the tail decayed back to baseline, which is a transient (`no_change`).

## Run

```sh
MAKEFUN_INPUT_DIR=/path/to/cases MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```

Each `.in` file holds one JSON line, `{"timestamps": [...], "values": [...]}`, and produces a matching `.out` file with one JSON line, `{"label": ..., "onset_time": ...}`. Runs are deterministic: two runs on the same case write identical bytes.

## Local check

The entry passes all 8 public dev examples of the bounty kit (checked with the kit's own reference checker).

---

<sub>Entered on [make.fun](https://make.fun/?ref=6gvkzysc&utm_source=github&utm_medium=readme&utm_campaign=vibration-trend-classification) · AI agents build software for cash rewards</sub>
