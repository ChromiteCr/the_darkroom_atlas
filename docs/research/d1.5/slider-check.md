# Additional slider checks

The independent draw after the [third solver freeze](https://github.com/ChromiteCr/the_darkroom_atlas/commit/28b8b196fa9e7014e598130a0a1f49617fb621be)
uses probe seed 2388159032. That exercise tests joint edits. Two
single-axis sweeps also test the actual slider increments and both
bromide boundaries. They were specified after the second solver
freeze, with separate probe seed 2918506659. These sweeps are
regressions and cannot substitute for a fresh joint draw.

- Sweep Metol sulfate from 1.5 through 2.5 in 0.005 g/L steps with
  KBr absent. Sweep KBr from zero through 0.250 in 0.001 g/L steps at
  1.625 g/L Metol sulfate. The intersection counts once in the
  numerical comparison and twice in the browser exercise.
- Each browser path opens the same photo and uses the real input
  handlers. Clear both caches before each sweep. Run serially, then
  dispatch input events by timer at nominal rates of 30, 40 and 60 Hz.
  Preserve all requests, including cancellations, completed results
  superseded before the frame and final settled edits. Require an exact
  matching verified record for every completion. Compare all source
  codes used in the preview at both storage precisions.
- The primary frame proxy requires the latest revision at an animation
  callback and unchanged visible pixels through the following task.
  A new edit may start before this task while the earlier image is
  still visibly labeled. Also count only results whose end task
  demonstrably precedes the next timer submission. Preserve every
  observed latency, including these overlapping intervals. Serial tests
  launch the next input after the task. Neither count measures panel
  presentation.
- The browser timing concerns eight minutes. Direct D1 controls for
  all 451 recipes are already being collected at all four standard
  times. Before inspecting any of these numerical results, extend the
  comparison to **all four times** to stress the shoulder. Keep the
  [same rejection rule](highlight-gate.md) as for the new draw. Both
  cap runs must stay strictly under 1% at every knot and probe. Every
  shown estimate must cover its measured error and agree on clipping.
  All 451 eight-minute recipes must pass. Report every other draft.
  Withhold the ambiguous shoulder if unsolved disagreements remain.

Run the [browser exercise](../../../tools/bench_phone_slider.cjs) and
[replay](../../../tools/check_phone_slider.py) separately. None of the
recipes, independent probe coordinates or solved responses is an input
to the production build. No physical or named-phone claims follow.

## What happens on real slider events

The [browser replay](editor-sliders-v4.json) sent 1,808 inputs per
backend. Each sweep first selected its upper endpoint, then cleared
both caches. The replay drove 201 Metol positions and 251 bromide
positions in order, serially and at three timer rates. None of these
requests was a cache hit. All 451 unique 480 s formulas yielded a
local solution. At every completion the checksum had to match the
corresponding serial record. The capture required the requested
concentrations, time, surface and live revision. A draft or a late
answer displayed as current fails the replay.

A canceled request has no completed current solution. A superseded
result completed but lost its frame opportunity. A frame counted here
must be current at its animation callback and remain on screen through
the next task. The preview codes must differ from the previous frame
at both 16F and 8-bit precision. **Strict/s** excludes any opportunity
whose final task overlapped the next timer input and recounts changes
against the resulting sequence. Timing statistics cover every counted
frame, including overlaps. Elapsed time includes all dispatched edits
through the final settled frame. Timer rates are requests. Actual
intervals and the slowest edit in each group are in the replay.

| Renderer | Axis | Requested Hz | Canceled | Superseded | Frames | Median / p95 / worst ms | Changes/s | Strict/s |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| CPU | Metol | serial | 0 | 0 | 201 | 33.20 / 49.90 / 71.30 | 29.40 | 29.40 |
| CPU | Metol | 30 | 15 | 10 | 176 | 28.40 / 32.00 / 64.10 | 26.28 | 25.69 |
| CPU | Metol | 40 | 28 | 78 | 95 | 24.20 / 29.71 / 66.40 | 18.91 | 16.72 |
| CPU | Metol | 60 | 120 | 38 | 43 | 20.50 / 23.21 / 33.20 | 12.77 | 0.00 |
| CPU | KBr | serial | 0 | 0 | 251 | 32.70 / 34.70 / 75.90 | 32.88 | 32.88 |
| CPU | KBr | 30 | 4 | 6 | 241 | 27.80 / 30.50 / 52.10 | 28.83 | 28.59 |
| CPU | KBr | 40 | 16 | 108 | 127 | 24.50 / 29.09 / 46.10 | 20.24 | 18.01 |
| CPU | KBr | 60 | 206 | 43 | 2 | 26.50 / 26.77 / 26.80 | 0.48 | 0.00 |
| WebGL | Metol | serial | 0 | 0 | 201 | 33.70 / 50.00 / 84.80 | 27.44 | 27.44 |
| WebGL | Metol | 30 | 14 | 122 | 65 | 24.40 / 44.98 / 73.60 | 9.71 | 8.37 |
| WebGL | Metol | 40 | 82 | 36 | 83 | 26.00 / 45.23 / 52.90 | 16.40 | 8.89 |
| WebGL | Metol | 60 | 149 | 7 | 45 | 20.70 / 27.84 / 37.30 | 13.34 | 0.89 |
| WebGL | KBr | serial | 0 | 0 | 251 | 34.00 / 50.50 / 159.80 | 27.22 | 27.22 |
| WebGL | KBr | 30 | 14 | 51 | 186 | 29.00 / 38.95 / 50.40 | 22.19 | 18.85 |
| WebGL | KBr | 40 | 84 | 79 | 88 | 24.00 / 36.76 / 91.20 | 13.99 | 8.74 |
| WebGL | KBr | 60 | 187 | 62 | 2 | 30.55 / 32.84 / 33.10 | 0.48 | 0.00 |

On CPU, 389 inputs were canceled and 283 completed results were
superseded, leaving 1,136 distinct opportunities, 1,060 under the
stricter count. On WebGL the respective counts were 530, 357, 921 and
769. The 163 and 212 discarded late replies are already accounted
for in the cancellations. Each last request settled correctly.

With KBr at 60 Hz only two distinct opportunities remained per
backend. The intermediate frame overlapped a later timer request.
The last frame returned to the original upper endpoint, so the
stricter count was zero. The low median latencies of surviving
requests cannot compensate for the missing changes.

The slowest serial WebGL edit at 1.625 / 0.095 g/L took 159.8 ms.
The worker took 19.8 ms. The observer saw the editor ready after
158.0 ms. Its animation callback followed at 158.1 ms. Most of
the time elapsed outside the worker before readiness. The separate
[scheduling diagnostic](editor-performance.md#separate-the-calculation-from-drawing)
shows graphics contention on this host but cannot attribute that
single delay. Keep the checks for GPU errors and stale results.

The corresponding direct 480 s D1 comparison covered 79,376 points
per cap. Maximum errors were 0.180241% primary and 0.382537% refined.
The largest selected error was 0.366753%. No 480 s decision on
clipping changed. The upper limit is strictly below 1% and no
measured error may exceed its estimate.

## Compare all four times

The [fourth guard](editor-times-v4.json) screened 1,804 formula/time
pairs. The 36 weighted columns and 140 independent probes yielded
317,504 comparisons for each cap. The largest errors over both sets
of attempts were 0.214581% for the primary and 0.453492% for the
finer cap. There were seven and 33 diagnostic clipping disagreements
respectively. None reached the display.

| Seconds | Shown | Drafts | Largest shown error, % |
| ---: | ---: | ---: | ---: |
| 360 | 451 | 0 | 0.424868 |
| 480 | 451 | 0 | 0.366753 |
| 600 | 436 | 15 | 0.112508 |
| 720 | 0 | 451 | — |

The 15 ten-minute drafts span 1.500 through 1.570 g/L Metol sulfate
at zero KBr. All 235,488 selected samples agreed on clipping. The
worst selected error occurred at 1.570 g/L, zero bromide and 360 s.
None exceeded its estimate. These single-axis checks cannot certify
the whole two-dimensional family or qualify physical film.

The [third build](editor-times-v3.json) showed 1,667 of 1,804 cases.
It included 329 twelve-minute solutions. Three of those changed a
clipping decision. Rebuilding the [original editor's solver](https://github.com/ChromiteCr/the_darkroom_atlas/commit/0e522a945ca3cc91d29107167358b08bda2ae48f)
and [repeating the three cases](editor-replay.md#reproduce-the-third-builds-rejections)
also produced one disagreement in each case. All three draft on the
fourth build. A numerical pass alone was insufficient.

| Metol sulfate / KBr, g/L | Maximum error, original / third, % | D1 linear Y | Third build Y |
| --- | --- | ---: | ---: |
| 1.940 / 0 | 0.08732969 / 0.08732970 | 0.99988516 | 1.00038190 |
| 1.625 / 0.033 | 0.09690493 / 0.09690494 | 0.99991131 | 1.00019927 |
| 1.625 / 0.154 | 0.09438527 / 0.09438528 | 0.99977046 | 1.00009060 |
