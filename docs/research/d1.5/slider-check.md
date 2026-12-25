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
