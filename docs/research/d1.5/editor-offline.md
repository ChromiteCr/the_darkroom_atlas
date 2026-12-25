# Offline Metol-only editor replay

This page preserves the [initial editor run](https://github.com/ChromiteCr/the_darkroom_atlas/commit/54b1f24af3e43d5e827619d3e8116456396bdfae).
Use that revision to reproduce version 3 PNGs. See the
[PNG input follow-up](png-precision.md) for native 16-bit decoding, the
version 4 record and repeated memory measurements with the same solver.
The [current replay](editor-performance.md) covers the paired and scalar
modules, the stricter highlight guard and the extended slider tests.

The [single-file editor](../../d1.5-preview.md) can solve and export a new
35 mm Tri-X 400 strip at 20 °C without a host. Select **Try Metol + KBr
locally** to start at 1.625 g/L Metol sulfate, zero hydroquinone, 0.250 g/L
potassium bromide and eight minutes. It retains the other modeled D-76
ingredients. This is a tone experiment with the D1 starting values. It has
no release approval.

## What was frozen

The [development plan](experiment-v1.json) separates the nine reduction
recipes from eight numerical estimator recipes. The
[Wasm commit](https://github.com/ChromiteCr/the_darkroom_atlas/commit/0e522a945ca3cc91d29107167358b08bda2ae48f)
was recorded at 16:15:42 UTC on 25 December 2026. At 16:17:02 UTC the
[draw tool](../../../tools/mobile_editor_draw.py) compared the solver files
with that commit and used operating-system randomness to select
[96 new cases](editor-draw-v1.json). These comprise 64 joint interior
draws, eight exact zeros, eight small positive bromide additions below
0.00001 g/L, eight upper KBr endpoints and eight near the lower Metol
boundary. The example and the exact stock removal are two known controls.

The numerical screen was left unchanged. Neither the draws nor their numerical
responses enter the viewer. Only the test harness sees them. The editor
includes the original stock grid and variants for compatibility, but it
routes the whole supported hydroquinone-free family through the worker,
even the exact old removal preset. The first numerical request in a fresh
browser was 2.408831 g/L Metol sulfate with 0.006322 g/L KBr. The test
entered the amounts using the actual form, checked the unsupported
intermediate composition and removed hydroquinone. There was no prior
worker, stored solution or imported curve.

| Artifact | SHA-256 |
| --- | --- |
| Standalone HTML | `7ecbbe6d96b6ef0b4368542b46307729bc1520fae8c9e91fa71d68eb07c2e75b` |
| Rebuilt table | `84fce50df45b47e58ccfc2ce85f8c4c3cf75f8301c46928ab19561c39992dd6b` |
| Solver manifest | `3680130a7a376437e0d503c61848daa32d8d16a31b4f492f46a7d80b82d26f19` |
| Wasm module | `435b07dab8527b6d10eae8e07658cb0393534324504f100afa2a2167853f3711` |
| Post-freeze draw | `41e4b2813c11c21fbf0e4664053ede261a3245d9944dccbcb137aa4a7825d24c` |

## Independent numerical checks

The Wasm assembly changed the source hash after the first
[exposure replay](exposure-v2.md). As a final regression, 49 complete D1
strips were rerun from fresh inputs across the four times with the new
build. Only the table SHA-256 and model source hash changed in the report.
All 196 curves' numerical metrics reproduced, including **1.11803349%
linear and 0.09750096% PCHIP** at 12 minutes for stock. There were zero
clipping disagreements in 27,440 extra probes. The replay report on this
host had SHA-256
`b39ba626be11ed59733abda05c8d4156d9dfd33cdff2c56163984a39b6aba9f3`.

The [reference collector](../../../tools/mobile_reference.py) used a new
D1 run for every recipe. At each of four times there are 35 positive
exposures and a fog patch, each representing 1 cm², plus 105 quarter
locations and 35 independent locations from seed 1175379403. All extra
probes have zero weight. The weighted results must match an independent
repeat without extra probes to 10⁻¹⁰ D. The Python replay rejects a changed
source, model, recipe, time, probe or load. The shipped JavaScript PCHIP
also had to agree with SciPy within 2 × 10⁻¹⁴ D.

Require strictly less than 1% absolute relative change in **unclipped
linear luminance at every point**, fog included. Check clipping separately.
Both step caps ran on every case for diagnosis. The application takes the
first output that passes the [frozen numerical screen](numerical-gate.md).
Both rendering paths had to match the independently executed module, including
the exact input vector, selected time, curve, final tank and refinement
decision. See [the per-case decisions and errors](editor-errors-v1.json)
and [the replay summary](editor-results-v1.json).

| Path | Curves | Comparisons | Worst error | Clip disagreements |
| --- | ---: | ---: | ---: | ---: |
| 5 s cap, including unused trials | 392 | 68,992 | 0.213917% | 0 |
| 3 s cap, including unused trials | 392 | 68,992 | 0.465451% | 2 |
| Shown by the editor | 372 | 65,472 | 0.358678% | 0 |

These rows overlap. The worst selected result was `low-metol-1` at
360 s. No selected curve exceeded its numerical estimate. The two
diagnostic clipping disagreements were both at 720 s. For `joint-60`
the editor used the primary result. For `near-zero-0` it withheld the
edit. Neither refined result passed the screen. Agreement with these
synthetic cases gives no assurance about a new clipping boundary.

All 98 edits passed at six minutes and all 98 passed at eight. The screen
used the second solve for ten cases at each of those times. At ten and
twelve minutes those same ten stayed as drafts. They were `joint-44`,
`zero-0`, `near-zero-0` and `low-metol-1` through `low-metol-7`.
No nearby preset appeared. Undo or a matching desktop import remained
available. At eight minutes the requested recipe reached 0.117680% over
the 176 controls. Its [development result](reduced-strip.md) used another
independent probe seed.

## What each image test measures

The source was the repository's 96 × 64 synthetic sample converted to RGB
and resized to 4,000 × 3,000. Its big-endian 16-bit input luminance CRC32
was 2225124863. For each of the three saved recipes the
[image reference](../../../tools/phone_photo_reference.py) developed
**all 8,131 distinct luminance codes** independently in D1. The 8,130
illuminated inputs were zero-area columns in batches of at most 192.
Every batch repeated the full weighted wedge and checked all 36 original
densities. Zero used the same unexposed patch. The three images required
129 batches in total. No interpolation of D1 image controls was needed.

The [checker](../../../tools/check_phone_editor.py) reads the PNG at native
depth and recomputes the run envelope. It checks the source checksum, model,
process, worker record, script, selected revision, exact amounts, time,
profile and all output codes. It compares the raw canvas and the preview
PNG with the full-resolution image at corresponding input pixel centres.
For each reference level it checks both extrema across all matching pixels.
An incorrect pixel cannot disappear in a mean.

The first error below is for the decoded 16-bit PNG against direct D1.
The second compares the 16F canvas with direct D1. Rendering alone compares
the decoded output with the local unquantized scan. These are maxima over
the observed inputs at 0 EV. Both preview backends produced byte-identical
full-resolution files for the same revision and precision mode.

| Metol / KBr in g/L | PNG vs D1 | 16F vs D1 | PNG rendering | 16F rendering |
| --- | ---: | ---: | ---: | ---: |
| 2.408831 / 0.006322 | 0.103121% | 0.188216% | 0.011777% | 0.093876% |
| 1.625 / 0.250 | 0.094824% | 0.136635% | 0.011741% | 0.082623% |
| 2.000 / 0 | 0.094826% | 0.175966% | 0.011871% | 0.097417% |

All 12 million pixels in each saved file matched the independent Python
implementation of the local scan to zero codes. The canvas values matched
the corresponding quantization of the export. A 16F canvas preserves
floating-point samples before display conversion. A real panel, compositor,
display transform and resampling at physical scale still need measurements.

## Complete input range and fallback

At eight minutes and 0 EV a second, independent run solved every possible
16-bit input for the requested recipe. It used 342 batches for 65,535
positive inputs and retained the original fog control. Every code agreed
between JavaScript and the independent Python scan applied to the same
curve. Against direct D1 the worst error was **0.088392% before output
quantization** and **0.094897% after decoding the 16-bit output**.
Rendering alone contributed at most 0.011985%. No clipping mask changed.
This covers the tone lookup at this time and EV, with these fixed inputs.
It does not establish accuracy between recipes or for a real scene spectrum.

The explicit RGBA8 fallback matched the expected 8-bit code at every
sampled pixel. On the requested photo, quantization alone produced up to
2.927224% error in dark linear luminance. The 8-bit fallback therefore
**misses the proposed 0.8% rendering budget** even when the code is correct.
The user interface identifies this mode. Both paths still export 16-bit
signals. No physical comparison or qualification follows from a canvas test.

## Timing method

The [headless replay](../../../tools/bench_phone_editor.cjs) used a
390 × 844 CSS viewport and a 1,100 × 825 image buffer. WebGL 2 used
SwiftShader. The CPU run disabled WebGL 2 but still used Chromium's
compositor. The 16F path ran in both. Each timing starts with the edit
handler and ends in a message task posted from the first animation frame
that has the correct image and revision. This includes generation of the
lookup and display command. It approximates presentation. No display
panel, input hardware or thermal sensors were measured.

Each backend starts a fresh browser and an uninitialized worker. The
uncached batch submits all 98 different pairs at 480 s serially. It includes
the initial worker start. The 96-hit batch alternates the last four exact
pairs. The addition and removal groups trigger form actions after clearing
both caches, with setup outside timing. Ten extra runs each recreate the
worker in a warm browser. The paced drag submits 90 changes at a target of
30 per second. It uses a new request at the first animation opportunity on
or after each scheduled time and waits for the final result. Only changed
8-bit output across levels present in the preview counts as a distinct
frame, even on 16F. Cancellations have no latency sample.

Each export group contains ten saves from a displayed requested recipe.
The timer surrounds the button click, encoding, browser download and
completed Playwright save to local disk. The editing group requests an
uncached change immediately after starting the export. The new result
must never change the captured revision. The load pass decodes the source
and records its histogram and CRC once before editing. A seeded random
RGB image stresses compression independently of the resized chart. Its
last two saved files on each backend are checked at every pixel against
the direct 16-bit sweep. The timing includes the harness copy of the
download and excludes preparing the source photo.

## Measured desktop performance

Each cell lists median, p95 and worst milliseconds. Quantiles use linear
interpolation. Counts are per backend. The paced drag counts only completed
correct frames. The [machine-readable report](editor-results-v1.json) also
gives worker-only latency and memory samples.

| Workload | n | CPU (ms) | Software WebGL 2 (ms) |
| --- | ---: | ---: | ---: |
| Different pairs, no hits | 98 | 49.85 / 83.00 / 105.40 | 52.75 / 90.22 / 194.20 |
| Exact hits | 96 | 20.75 / 31.63 / 80.90 | 32.50 / 50.47 / 83.30 |
| Add KBr | 12 | 49.70 / 55.87 / 61.70 | 50.95 / 68.20 / 70.40 |
| Remove KBr | 8 | 47.70 / 67.99 / 73.20 | 51.80 / 81.97 / 93.70 |
| New worker | 10 | 85.25 / 100.81 / 102.20 | 83.05 / 101.88 / 104.40 |
| Paced edits | 29 / 35 | 43.80 / 50.72 / 53.40 | 42.20 / 57.73 / 84.80 |
| 12 MP sample, save | 10 | 152.73 / 263.36 / 291.09 | 172.18 / 215.57 / 219.77 |
| 12 MP sample, save and edit | 10 | 136.29 / 156.87 / 165.29 | 161.59 / 199.74 / 225.23 |
| 12 MP noise, save | 10 | 570.46 / 642.58 / 651.60 | 606.57 / 740.46 / 744.40 |
| 12 MP noise, save and edit | 10 | 538.91 / 566.34 / 580.45 | 556.25 / 668.68 / 682.07 |

The first correct frame missed the strict 100 ms target in the worst case
on both backends. The 98 uncached pairs produced 18.50 and 17.03 distinct
previews per second respectively. Hits produced 44.61 and 28.70. In the
paced run, CPU presented 29 of 90 changes and cancelled 61, giving 9.56
distinct previews per second. WebGL presented 35, cancelled 55 and reached
11.59 per second. **Neither uncached path reached 30 distinct previews
per second.** These results include real numerical refinement when needed.
Only the last valid revision can finish an interrupted gesture.

All 80 completed saves took less than one second in this replay. In an
earlier high-entropy stress run, unconditional compression and longer blob
retention reached 1.29 s and 777 MB. The current encoder samples 16 rows
and uses stored DEFLATE blocks when the trial saves less than 20%. It
releases the download URL after a second. The chart used compression and
the noise input used stored blocks. The latter covered 63,542 different
input codes, all matching the independent output scan.

The harness sampled proportional set size (PSS) from Linux
`smaps_rollup` for all processes reported by each dedicated Chromium
instance at 100 ms intervals. This includes browser overhead, renderer
and software GPU. A single sample sums simultaneous readings. Component
peaks occur at different times and cannot be added. Some transients may
fall between samples. Real mobile GPU allocations require separate
instrumentation.

| Peak PSS, decimal MB | CPU | Software WebGL 2 |
| --- | ---: | ---: |
| Sample load | 456.51 | 455.45 |
| Editing and response checks | 485.55 | 475.75 |
| Sample export | 566.98 | 521.79 |
| Noise export | 546.37 | 548.61 |

Both desktop processes exceeded the 500 MB target during export. Across
the four browser runs all 1,026 samples succeeded. The actual phone
targets remain open. Repeat the complete trace on a named phone after
cold start and at thermal steady state, including display presentation,
hardware memory, file completion, interruptions and cancellations.

## Revision safety and offline behavior

Each backend started with an empty, isolated Chromium process. Playwright
fulfilled one top-level document in memory at a synthetic secure origin with
the browser offline. The harness rejected other requests and page errors.
The CSP denies network connections and restricts script execution to the
bundled hash, WebAssembly compilation and a local blob worker. A separate
test added whitespace to the JSON table and confirmed that the editor
refused to start. A direct local-file navigation on this managed host was
blocked by the browser administrator. The in-memory exercise tests the
actual generated bytes and their offline execution. Opening the standalone
file on a physical device remains a separate check.

The [editor exercise](../../../tools/check_phone_editor.cjs) uses the
real controls for adding 250 mg/L KBr, removing bromide, entering 1,625
mg/L Metol sulfate, undo, restore, changing time, and selecting the local
example. The 40-change gesture cancelled its first 39 requests and made a
single undo step. Each backend logged 42 cancellations overall and one
deliberately delayed, discarded worker reply. A damaged cached response and
an unavailable worker each withheld the preview until a clean restart.
The recovery checks include synthetic page hide, freeze, memory warning,
visibility changes and a forced WebGL context loss with CPU fallback.

A recipe with ascorbic acid or 0.250001 g/L KBr never received a nearby
response. Removing the last agent blocked even the solve command. The
[desktop import regression](../../../tools/check_mobile.cjs) used 0.3 g/L
KBr without hydroquinone to exercise the fallback outside the local range.
It rejected altered, incompatible and superseded imports. An exact matching
strip still imported successfully. For the uncertain 1.5 g/L Metol,
zero-bromide case at 720 s, the editor rejected the otherwise valid
0.3 g/L result. It accepted the matching desktop curve at 720 s. Undo
restored the withheld edit. Switching to 480 s triggered the refined
local path again. The independent stock export check matched all
12 million codes on both paths.

The save action retains the immutable numerical response and the input,
lookup and revision captured at request time. In one test the incoming
edit became an unsupported draft. In another it completed a different
local solve. Both original PNGs kept the requested revision. A simulated
full storage error, cancellation and interruption during encoding each
produced zero downloads. These tests cover errors before the browser takes
the file. A web page cannot guarantee the final OS write or remove a partial
file created by a download manager after handoff.

## Reproduction

Use a fresh output directory on the editor branch. These commands keep the
D1 release holdout and mixed tables out of the runtime and pytest fixture.
The measurement files under `out` are test inputs and outputs only.
Codex ran the simulation checks in the cloud on 25 December 2026.
This run used Linux x86-64, AMD EPYC 9V74, four CPU equivalents, 16 GiB RAM,
Python 3.13.5, NumPy 2.5.5, SciPy 1.18.1, Node 24.22.3, Playwright 1.62.1
and Chromium 156.0.8078.79. Use the locked dependencies and make
`require("playwright")` available to Node, for example via
`npm install --prefix out/test-tools playwright@1.62.1` and
`export NODE_PATH="$PWD/out/test-tools/node_modules"`. See the
[worker build](numerical-gate.md) for Zig 0.14.1 and the
[optical replay](exposure-v2.md) for native builds. No compiler is needed
to generate a viewer from the checked-in matched set.

```sh
uv sync --locked --group report --group digitize
export PATH="$PWD/.venv/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export CHROMIUM=/usr/bin/chromium
python tools/mobile_runtime.py out/replay/data
export DARKROOM_ATLAS_DATA="$PWD/out/replay/data"
atlas check-data
ruff check
pytest -q -o addopts= tests/mobile
NPY_DISABLE_CPU_FEATURES=X86_V4 pytest -q -o addopts= tests/mobile
atlas mobile-preview out/replay/editor.html
atlas mobile-curve --start docs/research/d1/d1-start-values.json \
  --set hydroquinone=0 --set potassium-bromide=0.3 > out/replay/desktop.json
atlas mobile-curve --start docs/research/d1/d1-start-values.json \
  --set hydroquinone=0 --set metol-sulfate=1.5 > out/replay/uncertain.json
python tools/mobile_reference.py out/replay/optics --workers 3
python tools/check_exposure.py out/replay/optics > out/replay/exposure.json
python - <<'PY'
from PIL import Image
import numpy as np
with Image.open("tests/assets/sample.png") as source:
    source.convert("RGB").resize((4000, 3000)).save("out/replay/photo.png")
rng = np.random.default_rng(150508)
noise = rng.integers(0, 256, (3000, 4000, 3), dtype=np.uint8)
Image.fromarray(noise).save("out/replay/noise.png", compress_level=1)
PY
python tools/check_phone_editor.py out/replay/refs --collect --workers 3
python tools/phone_photo_reference.py out/replay/pixels out/replay/photo.png --workers 3
python tools/phone_photo_reference.py out/replay/ramp --only requested --workers 3
```

The second dispatch command targets x86 machines with NumPy X86_V4.
The [direct collectors](../../../tools/mobile_reference.py) can resume
only on matching metadata. Keep the supplied draw for reproduction. A
different numerical build requires another freeze, new evidence and a new
draw before making any independent performance or accuracy claim.

```sh
html=out/replay/editor.html
photo=out/replay/photo.png
node tools/check_phone_worker.cjs "$html"
node tools/check_mobile.cjs "$html" out/replay/desktop.json "$photo" \
  out/replay/stock out/replay/uncertain.json
python tools/check_mobile_png.py "$photo" out/replay/stock/webgl.png
python tools/check_mobile_png.py "$photo" out/replay/stock/cpu.png
node tools/check_phone_editor.cjs "$html" "$photo" out/replay/main
node tools/check_phone_editor.cjs "$html" "$photo" out/replay/fallback --rgba8
node tools/bench_phone_editor.cjs "$html" "$photo" out/replay/main
node tools/bench_phone_editor.cjs "$html" out/replay/noise.png out/replay/noise --saves-only
python tools/check_phone_editor.py out/replay/refs \
  --viewer "$html" --source "$photo" --browser out/replay/main \
  --pixels out/replay/pixels --ramp out/replay/ramp --fallback out/replay/fallback \
  --noise out/replay/noise --noise-source out/replay/noise.png \
  --receipt out/replay/errors.json > out/replay/results.json
```

The direct probes take much longer than the editor. Finish them before
timing the browser. Repeating synthetic traces or scanner passes does not
increase the number of independent physical samples. The complete 25-metric
[measurement gate](../../d1.5-measurement.md) still applies, including
registered individual and simultaneous 95% bounds strictly below 5%,
instrument floors, sharpness, halation and grain. The proposed 3% model,
1% numerical and 0.8% rendering budgets are distinct. No model calibration,
blind acquisition, real handset, thermal steady state or release approval
is asserted here.

## Scope of regression testing

The complete mobile suite passed 94 tests with default NumPy dispatch and
94 with X86_V4 disabled. This includes the two cross-build regressions.
Both `tools/build_phone.py --check` runs produced the same manifest and
module. The [isolated wheel](../../d1.5-offline.md) matched the source
viewer. Schema and provenance checks used only the staged runtime files.

Two additional selections, using the default slow-test exclusions, reported
523 passes, eight deselections and one expected failure, then 668 passes,
seven deselections and three expected failures. The first selection
includes the non-slow mobile tests, so these counts cannot be added to
the full mobile count. Use the same staged environment as above.

```sh
pytest -q -ra tests/mobile tests/validate/test_mobile*.py tests/test_d0_regression.py \
  tests/data/test_provenance.py tests/chemistry tests/develop/test_schedule.py \
  tests/develop/test_rosenbrock.py tests/develop/test_column_batches.py \
  tests/develop/test_prepass.py tests/micro/test_measure.py tests/validate/test_image_profile.py
pytest -q -ra tests/emulsion tests/grain tests/imaging tests/latent tests/models \
  tests/optics tests/readout tests/scene tests/develop/test_ensemble.py \
  tests/develop/test_grid.py tests/develop/test_lateral.py tests/develop/test_post.py \
  tests/develop/test_step.py tests/develop/test_tank.py tests/test_end_to_end_bw.py
```

The four strict expected failures cover the lateral bromide prepass,
the grain-overlap tolerance at 0.01 D, nine-node latent quadrature and
comparison of a pixel-integrated scatter kernel with a continuous one.
All four were reproduced separately against archived, unmodified sources
and tests from `6d5d9d9e0678f2ee2139779903ca2995ca1f3819` with the same
runtime-only data. They remain open. The entire repository suite was
deliberately excluded to protect the reserved D1 release records.
