# Reject the second freeze and recheck highlight decisions

The [paired solver](solver-performance.md) passed its 17 development
and estimator recipes. The [subsequent draw](editor-draw-v2.json)
exposed a regression. The [rejected run](editor-rejection-v2.json)
and [all 392 pairs of errors](editor-errors-v2.json) are preserved
even though this build cannot pass the original editor check.

At the second freeze, 374 curves were shown and 18 stayed drafts.
Every 480 s edit passed. Among the 65,824 points on the displayed
curves, the worst unclipped relative error was 0.344210%. **Three
clipping decisions were wrong**. All were primary solutions at 720 s.
The seven differences in the full diagnostic refinement run are also
included in the receipt. Every one of the 137,984 tested errors was
below 1%. Passing that test alone was insufficient.

| Draw | log₁₀ H | Direct D1 Y | Paired solver Y |
| --- | ---: | ---: | ---: |
| joint-38 | 0.1625 | 0.99888524 | 1.00013650 |
| maximum-2 | 0.1250 | 0.99922211 | 1.00001373 |
| maximum-5 | 0.2750 | 0.99930278 | 1.00036810 |

These three points are beyond the viewer's maximum log₁₀ H of 0.04576
at +3 EV. All still count in the full-strip comparison. Running the
[same three recipes on the first editor](https://github.com/ChromiteCr/the_darkroom_atlas/commit/54b1f24af3e43d5e827619d3e8116456396bdfae)
with new matching D1 records, the same probe seed and 36 cm² fixed load
gave zero clipping disagreements. Its worst corresponding errors over
all 176 points were 0.079796%, 0.066464% and 0.075060%.

## Rule for the next build

Keep the old 0.05 s and 0.5 s agitation and release restarts for the
longest run (720 s). Retain the faster hydrated restarts at the shorter
times. Keep every supply, charge, balance, curvature, convergence and
[numerical screening](numerical-gate.md) condition. Refit the same four
aggregates on the eight designated estimator recipes at each cap.

Add the following checks to **both** attempts, before caching.

- Protect the entire available input range. At +3 EV and a full-scale
  input the modeled exposure is (10/400) × 8 / 0.18. Find the first
  positive knot at least that high. Require its unclipped Y and all
  earlier values to be strictly below 0.99. The monotone interpolant
  cannot exceed that knot inside this domain.
- Also protect the remaining weighted knots outside the viewer's range.
  Reject any with Y in the closed interval [0.99, 1.01]. An error
  strictly below 1% relative to D1 could change the clipping decision
  in this band. This is a conditional check, independent of the observed
  errors, individual recipes and probe locations.
- If the first attempt fails, retry from the initial bath. A failed
  second attempt remains a draft with a matching desktop import path.
  No change to the display or export transfer curve is allowed.
- Keep the separate full-strip validation, including all 140 unweighted
  probes beyond and between the knots. There is no proof of the clipping
  decision at every continuous exposure outside the available domain.
  Reject any selected probe disagreement or underestimate. Recheck the
  entire failed draw as regression cases. Use a new independent draw
  only after the revised build has been frozen. If there is still an
  unresolved clipping disagreement, withhold the entire ambiguous
  shoulder whenever the model can reach white across the full wedge.

The rule constrains local numerical use. The physical and named-phone
gates remain unchanged.

## Third build, before drawing new recipes

The [new calibration](wasm-gate-v3.json) kept all 17 eight-minute
curves. On both attempts at all four times the 23,936 comparisons
had zero clipping differences. The [regression replay](editor-regression-v3.json)
kept 359 of the 392 previously tested curves, including every
eight-minute edit. All three prior white errors resolved on the
primary attempt. There were zero disagreements among the 63,184
selected comparisons and the worst relative error was 0.344210%.
The diagnostic runs had one primary and nine refined clipping
differences. Those attempts did not determine the shown result.
The next independent test must repeat both error and clipping checks.

## Third build, additional slider failure

The [extended sweep](slider-check.md) found an unresolved clipping
disagreement. The [first 96 zero-bromide pairs](editor-rejection-v3.json)
were evaluated in increasing Metol order, 1.500 through 1.975 g/L.
At 1.940 g/L, 720 s and log₁₀ H 0.1625 the reference Y was 0.99988516.
The accepted primary calculation gave 1.00038190. The worst measured
relative error on that curve was only 0.087330%. This demonstrates the
limit of screening the remaining knots in isolation. An unsampled point
between two knots can still cross white. The build fails even though
the point is outside the viewer's exposure range.

Apply the fallback specified above. On both attempts require **every**
knot, including the last, to have unclipped Y strictly below 0.99.
The monotone interpolant then stays below 0.99 on the whole wedge.
Conditional on the strict 1% relative numerical limit this precludes a
change of clipping state. Retain every direct comparison and rejection
test, the previous development and estimator samples, both Wasm modules
and the finite-tank integrator. Expect many 720 s cases to require a
matching desktop result. Do not infer accuracy outside the sampled
conditions. Repeat the independent draw only after freezing that change.

## Fourth freeze

I repeated the 1.940 g/L case on the [first editor](https://github.com/ChromiteCr/the_darkroom_atlas/commit/54b1f24af3e43d5e827619d3e8116456396bdfae)
with new D1 controls, the same 2918506659 probe seed and that build's
exact model identity. It also changed the decision at index 122, with
Y 0.99988516 in D1 and 1.00038190 in the worker. The maximum error
was 0.08732969%. Unlike the three failures on the second draw, this
failure preceded the speed work.

The fourth freeze applies the full-wedge check in the worker before
each insertion. A change to the worker or rule changes the manifest
and therefore the cache key and the provenance of a saved image.
The scalar and SIMD binaries, physical data, D1 model and interpolation
remain identical to the third freeze.

| Non-holdout comparison | 360 s | 480 s | 600 s | 720 s | Worst shown, % | Shown clipping disagreements |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Development and estimator](wasm-gate-v4.json) | 17/17 | 17/17 | 14/17 | 0/17 | 0.345551 | 0 |
| [Entire second draw](editor-regression-v4.json) | 98/98 | 98/98 | 89/98 | 0/98 | 0.344210 | 0 |
| [First 96 zero-bromide slider positions](editor-zero-replay-v4.json) | 96/96 | 96/96 | 81/96 | 0/96 | 0.424868 | 0 |

The values in the table are rounded up. The last row is a subset of
the extended slider comparison, with positions 300 through 395. Preserve
both numerical attempts for every case. On the second draw there were
still one primary and nine refined clipping differences. On the 96
slider positions there were two primary and five refined differences.
None of these results was selected. All eight-minute edits passed.
All 720 s cases in these runs need matching desktop curves, regardless
of the input photo. The rule is applied to the strip, before rendering.

### The third draw, scored on both builds

The [third joint draw](editor-draw-v3.json) had already been fixed when
the zero-bromide sweep triggered the fourth freeze. After that freeze, I
finished its independent D1 runs and scored both the
[third](editor-joint-v3.json) and [fourth](editor-joint-v4.json) builds.
The 392 primary and 392 refined summaries matched exactly. They included
four and three white disagreements respectively. Two were selected by
the third worker at 720 s.

| Draw | log₁₀ H | D1 Y | Third worker Y | First worker Y |
| --- | ---: | ---: | ---: | ---: |
| joint-33 | 0.2375 | 0.99969835 | 1.00002576 | 1.00002576 |
| joint-40 | 0.2750 | 0.99957570 | 1.00005273 | 1.00005273 |

The last column used new controls with the original editor's model
hash, the same two input pairs and probe seed 2388159032. That build
also changed the clipping decision at indices 123 and 124 respectively.
Its worst errors on the two curves were 0.085068% and 0.088658%,
rounded up. These two failures predate the speed improvements.

The fourth guard retained 98/98 at 360 s, 98/98 at 480 s and 85/98 at
600 s. It withheld all 98 at 720 s, including both errors above. There
were zero clipping disagreements among the 281 selected results. The
worst selected error was 0.343287%, rounded up. The separate
[fourth draw](editor-draw-v4.json) uses different joint inputs and
probe seed 3872141958.
