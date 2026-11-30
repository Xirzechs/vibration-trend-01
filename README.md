# Vibration Trend Classification and Onset Estimation

Entry for make.fun competition
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`
($20 winner-takes-all, closes Sun 6 Dec 21:00 WIB).

## Files

- `main.py` — the entry (Python 3.13 stdlib only, ~18 KB). Reads one JSON
  line per case from `MAKEFUN_INPUT_DIR` (default `/input/<id>.in`) and
  writes one JSON line to `MAKEFUN_OUTPUT_DIR` (default `/output/<id>.out`)
  with keys `label` and `onset_time`. Creates the output dir if missing.
- `README.md` — this file.
- `grade.py` — dev grader: runs `main.py` on the 8 kit examples, times
  each case, re-runs for byte-identical determinism, and verdicts with
  the official checker (`examples/reference/checker/main.ts`).
- `syn.py` — 21 hand-built synthetic edge cases (rules A/B/C, slow /
  two-stage / slowing rises, small steps, steps across gaps, spikes,
  operating-level mimics, transients, drift, noisy rises, ramps).
- `fuzz.py` — randomized fuzzer (100 cases per seed across all labels,
  floor blocks, glitches, weekly cycles, noise).

Only `main.py` (+ this README) belong in the submission repo; the other
three files are the local test harness.

## Method (all in log10 amplitude, robust medians throughout)

1. **Floor split.** Low inactive readings are split off via the largest
   log-gap with a real group on both sides (a lone glitch far below the
   floor must not steal the gap), else 2-means on log values. The split
   is accepted only if it looks like floor, not a pre-step baseline:
   multiple blocks, an interior block, a trailing block, or a leading
   block whose upper group itself changes. A lone low glitch after a
   step must not turn the pre-step baseline into a "floor block".
2. **Glitch removal.** Isolated points far from both neighbours (whose
   neighbours agree) are dropped for shape analysis; their timestamps
   are kept for the rule A/B counts.
3. **Rules A/B** as early exits: <15 active readings, or active span
   <14 days → `insufficient_data`.
4. **Baseline** = median of the early series, refined to readings near
   it in the first 40% of the span.
5. **Departure** = a run of rolling-median (window 5) readings above
   baseline + 0.07 log: ≥3 readings spanning ≥2 days, or ≥8 readings
   (a dense burst). Brief restart transients fail this test. **Rule C**:
   a trailing run of 2–5 elevated readings whose midpoint is <7 days
   from the end, with no earlier departure, is `insufficient_data`.
6. **Onset** is anchored to the *first* significant run (a slow rise can
   be broken into several runs by a weekly cycle trough). It combines a
   last-dip estimator and a CUSUM estimator (drift 0.08 log): sharp
   transitions average them; gradual ones take the earlier (the
   last-dip is a lagging upper bound, so an earlier CUSUM is
   meaningful and a later one is implausible). A rise onset is refined
   by back-extrapolating the post-onset trend — a whole-segment log
   fit, a 30-day-window log fit, and a linear-amplitude fit — taking
   the least aggressive candidate, with the move clamped to 8 days
   and span-relative slope gates (a slow rise over a 3650-day span
   has a tiny per-day slope but a large total rise).
7. **Confirmation** (4-day slack on the brief's spans): ≥6 pre-onset
   readings spanning ≥6 days and ≥7 post-onset readings spanning
   ≥10 days, else `insufficient_data`.
8. **Classification by tail behaviour.** The level in the first 5 days
   after onset versus the late level separates `spike_recovery`
   (falls back) from `step_stable` (stays put — using the early-post
   median, not the max, so a brief overshoot or cycle crest on a step
   cannot fake a spike, and a 5-day window so a short spike is not
   diluted by the settle readings that follow it); a late level still
   well above the early post-onset level is `sustained_rise`. A small,
   brief excursion that fully recovers is a temporary effect
   (`no_change`), and an earlier run that already reached the late
   level with a genuine return to baseline in between is a recurring
   operating level (`no_change`).

Deterministic: no clock, no randomness, no environment dependence.
Non-positive values are clamped (defensive; the contract promises
positive amplitudes) so a rounded zero cannot crash a case.

## Results

- **Dev examples: 8/8 PASS** (official checker), ~0.04 s/case
  (limit 1.2 s), byte-identical re-runs. Per-case onsets: dev-1
  42.0244 (ref 42.0869), dev-4 75.4827 (ref 74.088), dev-6 50.385
  (ref 50.9925), dev-7 37.38 (ref 38.9931); dev-2/5/8 `no_change`,
  dev-3 `insufficient_data`.
- **Synthetic edge cases: 20/21.** The one miss is s05 (a +40%
  linear rise over 60 days): onset 34.86 vs true 30 — 0.9 days
  outside the ±4-day tolerance window.
- **Randomized fuzz: ~81%** (85/79/80 across three 100-case seeds,
  35/50 on a fourth 50-case seed). The failures are almost all
  rise-onset precision (±5–16 days) on very slow accelerating rises
  whose early phase is nearly flat — no estimator can date those to
  ±4 days from noisy data. The hidden tests' rises are expected to
  be dev-1-like (fast, big), where the classifier is nearly exact.
- **30,000-element case: 0.24 s** (limit 1.2 s), deterministic,
  correct label.

## How to run

```sh
MAKEFUN_INPUT_DIR=/path/to/inputs MAKEFUN_OUTPUT_DIR=/path/to/outputs \
  python3 main.py
python3 grade.py   # dev 8/8 + determinism + timing
python3 syn.py     # 21 synthetic edge cases
python3 fuzz.py 100 1234   # 100 randomized cases, seed 1234
```
