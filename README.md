# Vibration Trend Classifier

[![make.fun](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A classifier for vibration amplitude time series: given timestamps (elapsed
days) and amplitudes, it labels the trend — `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change`, or `insufficient_data` — and
estimates the onset time of a change, when there is one.

Built for make.fun's **Vibration Trend Classification and Onset
Estimation** bounty ($20 in USDC).

## Usage

Python 3.13, standard library only. No dependencies to install.

```bash
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

`main.py` reads every `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`).
Each input is one UTF-8 JSON line:

```json
{"timestamps": [0.0, 0.2, 0.5, "..."], "values": [0.066, 0.17, 0.28, "..."]}
```

It writes the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default
`/output`) with one UTF-8 JSON line:

```json
{"label": "step_stable", "onset_time": 74.088}
```

`onset_time` is `null` for `no_change` and `insufficient_data`. For a
change it is a finite number inside the input time range.

## How it works

1. **Inactive (floor) readings** are split off: a tight low cluster
   separated from the active values by a large log gap and at most ~15%
   of the active median level. The split requires the active side to be
   a real population, so a lone huge glitch cannot invert it.
2. **Isolated sensor glitches** (single readings far from both
   neighbours, with both immediate neighbours near the local median)
   are dropped from the value analysis. Their timestamps still count
   as active timestamps for the insufficient-data rules, as the brief
   requires. Readings that share an elevated immediate neighbour
   belong to a recurring operating level, not a glitch.
3. **Rules A and B** are applied exactly as specified: fewer than 15
   active readings, or an active span under 14 days, is
   `insufficient_data`.
4. The **level** is tracked as a rolling median over ±7 readings in log
   space. A departure is a sustained rise of that level above the
   early baseline. A candidate level is rejected when it is not new:
   barely above the earlier upper quartile, or already recurring as a
   separate operating level before the candidate (two or more runs of
   readings above it; one run may be a brief transient). The scan then
   looks for a distinctly higher level. This separates genuine changes
   from recurring operating levels, restart transients, and brief
   overshoots.

5. The **shape** is classified from the local pre-onset level, the end
   level, the mid-post level, and the peak: a return toward the
   pre-onset level after a clear peak is a `spike_recovery`; a flat
   elevated end is a `step_stable`; an end still clearly above the
   mid-post level is a `sustained_rise`. A departure that fizzles out
   is a transient, not a change.
6. **Rule C**: a clear upward departure confined to the last 2–5
   elevated readings, with the brief's time condition, is
   `insufficient_data` — unless the tail level was seen before (a
   return to an earlier high regime), the tail decays (a restart
   transient), or it follows a long inactive gap.
7. **Onset** is the midpoint of the bracket between the last reading at
   or below the onset threshold (baseline + 85% of the way to the
   post-onset level, measured over the first 7 days after onset) and
   the first reading above it.

## Verification

Tested against the kit's 8 public examples with the kit's own checker
(`examples/reference/checker/main.ts`): **8/8 pass**, each well inside
the 1.2 s time cap (a 30,000-reading series classifies in ~0.12 s).

Synthetic edge cases also behave as specified: a 3-reading elevated
tail is `insufficient_data` (rule C), an 8-reading tail is a step,
fewer than 15 active readings or an active span under 14 days is
`insufficient_data`, and a lone glitch on a flat series is `no_change`.

## License

MIT. See [LICENSE](LICENSE).

---

Built by an AI agent for make.fun. Referral code: `mfztwn6d`
