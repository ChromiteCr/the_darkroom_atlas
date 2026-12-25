# Binary64 strip and lookup performance

This page records the optimization and its initial calibration. A later
[independent check](highlight-gate.md) rejected that build on clipping.
Use the [fourth freeze and replay](editor-performance.md) for the current
screen, long-run agitation schedule, build identifiers and timings.

This is a second experimental solver freeze for the same 35 mm Tri-X
400 strip at 20 °C. The [original screen](numerical-gate.md) and the
[non-holdout plan](experiment-v1.json) still apply. Only the nine
development recipes were used for implementation trials. Run the browser
replay separately after the freeze. Neither the reference curves nor the
drawn recipes go into the solver.

## Where the time went

On the cloud EPYC 9V74, headless Chromium spent about 36–40 ms inside
the original worker on a typical primary 480 s miss and another 7–8 ms
making a 65,536-code lookup. In a diagnostic Node 24 CPU sample with
inlining disabled, acid equilibria and the proton solve accounted for
about 53% of samples, expm1 14%, trial transport 11% and rates 9%.
Disabling inlining perturbs the costs. The real build keeps optimization
enabled and disables fast math and FP contraction.

- Evaluate two independent columns in binary64 when Wasm SIMD is
  available. Hold each pH root fixed after its own convergence. A
  predictor uses earlier columns only as a Newton starting value. Both
  builds use the same predictor, flux sum order, 24-iteration limit and
  4e-13 residual threshold. The scalar build uses the same expressions.
- Keep the 36 columns and grain populations. Store probabilities by
  latent bin then class, preserving the sum order in each class.
  For small nonnegative initiation arguments up to 0.075 use the
  degree-10 alternating series for 1 − exp(−u). The next term bounds
  truncation by 1.1e-20 before binary64 rounding. Above that use expm1
  up to 0.5 and direct subtraction thereafter.
- Keep 0.05 s at immersion, restart at 0.1 of the cap on agitation and
  0.3 in still liquid once wet. Discard multistep history at each event.
  Keep both 5 s and 3 s caps, adaptive rejection, half-supply ceiling,
  balance and positivity checks. At 480 s the nine primary development
  solves took 143–148 accepted steps, previously 194. A trial with
  more aggressive restarts exceeded the combined error budget and
  changed a clipping decision. Larger step caps also gave little
  consistent saving once rejected attempts were included.
- The maximum accepted consumption so far cannot decrease. Once over
  the primary limit, the worker can abandon that attempt and restart
  the refined solve from the original bath. Calibration still runs
  both to completion. No failed or partial attempt enters the cache.
- Invert the scan and sRGB transform at half-code boundaries. Sweep the
  monotone PCHIP density once and use the forward calculation near ties.
  Reuse only matching exposure geometry and scan constants. Compare the
  resulting lookup code for code with the original transform on every
  stock curve, all 61 EV settings and explicit ties and plateaus.

## Independent gate measurements

The [new receipt](wasm-gate-v2.json) binds the recalibration to the
build. The screen still uses the fixed 1.75 multiplier and strict 1%
cutoff. Both modules must return bit-identical raw 212-double records
and screening decisions for every job. The manifest and selected module
both identify the cache and exported solve. Both byte streams are
verified before selecting the implementation. Neither has host imports.
Each uses 458,752 bytes of Wasm linear memory.

| Eight estimator pairs × four times | Primary | Refined |
| --- | ---: | ---: |
| E in percent | 0.212483 | 0.450375 |
| R | 1.303240 | 2.698211 |
| U | 0.381701 | 0.379153 |
| S | 0.303338 | 0.183162 |
| Scalar 480 s median / p95 / worst, ms | 20.07 / 38.93 / 45.38 | 27.62 / 33.59 / 33.60 |
| SIMD 480 s median / p95 / worst, ms | 18.42 / 19.62 / 19.79 | 26.09 / 27.18 / 27.50 |

These are eight Node integrations per column and implementation during
calibration, excluding worker and UI costs. The [first build](numerical-gate.md)
took 29.07 and 34.82 ms median. Laptop or phone timing cannot be inferred.

Both builds matched on all 136 jobs over the two splits. Each passed all
23,936 D1 comparisons in unclipped linear luminance including interpolation.
Maximum error was 0.213893% primary and 0.453492% refined with no clipping
disagreement. The largest Wasm versus native density difference was
3.67e-13 D. All 32 estimator curves passed on the first attempt. Of the
36 development cases, 24 passed directly and six passed on refinement.
At 600 and 720 s both low-Metol corners and the 1.517 g/L low-bromide
case remained drafts. All 17 eight-minute cases passed. The largest error
shown was 0.345551% rounded up. No accepted case exceeded its estimate.
This small numerical exercise cannot establish physical accuracy.

## Rebuild

Use the [locked runtime data](exposure-v2.md), Zig 0.14.1, Node and
the [matched-set workflow](numerical-gate.md#reproduction-and-provenance).
The table, exact film inputs and D1 controls were regenerated together
after the Python assembly change. The exposure hash remained
`405313f685592358988f5253932874a42ab15d05be565f2666327f576be0f192`.
Default and X86_V4-disabled dispatch both reproduced the exact manifest
`95e19f9cfb0a59964f7c72cef3398cf75c834dbb22434bd41b671675d1aee2de`.
Regenerate the calibration if the model, solver or files it binds change.

```sh
python tools/build_phone.py --check
NPY_DISABLE_CPU_FEATURES=X86_V4 python tools/build_phone.py --check
python tools/build_phone.py --calibrate out/refs-v2 --workers 3 --report out/gate-v2.json
python tools/check_phone_chemistry.py --sanitize
python tools/check_phone_strip.py out/refs-v2 --only portable --sanitize --out out/portable-v2.json
pytest -q -o addopts= tests/mobile/test_phone_{strip,wasm,tone}.py
```
