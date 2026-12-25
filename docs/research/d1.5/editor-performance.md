# Experimental offline Tri-X editor on a cloud desktop

**Eight minutes is the useful starting point.** The standalone editor
computed all 98 eight-minute edits locally on both backends. Each
series started with an empty cache. Every edit was a miss.
No recipe required a substitute curve. The longer slider runs exposed
a missed latency target and many superseded edits.
The 16F canvas and decoded 16-bit files passed the rendering comparison.
An 8-bit display surface cannot meet it across the tested range.

| Objective | Desktop observation | Decision |
| --- | --- | --- |
| Under 100 ms for each correct frame | 60.8 / 82.2 ms worst on the RGB8 photo, 114.0 ms on RGB16, 159.8 ms on a WebGL slider edit | Miss |
| At least 30 distinct uncached previews/s | 29.37 on CPU and 26.48 on WebGL in the 98-edit series | Miss |
| Under one second per 12 MP save | Up to 528.73 ms in the main run, 839.48 ms with denser sampling, 1067 ms for a separate loaded stock export | Pass in isolation only |
| Under 500 MB combined | 506.17 MB sampled on CPU after editing the RGB16 image | Miss |
| Under 1% numerical error | 0.34550% worst shown on the fourth draw, 0.42487% in the slider sweep | Pass on these draws |
| At most 0.8% rendering error | Including input rounding, 0.18496% on 16F and 0.12563% on PNG16, versus 3.14152% on RGBA8 | High precision only |

See the [replay commands](editor-replay.md), [published first run](editor-offline.md),
[PNG update](png-precision.md), [solver changes](solver-performance.md),
[rejected builds](highlight-gate.md) and [slider data](slider-check.md).
These are simulated tones. The tests cover neither a phone display nor
physical film.

## Build and independent inputs

The [fourth freeze](https://github.com/ChromiteCr/the_darkroom_atlas/commit/9005325a6e547dd9f5ca67e0040063909d9640fd)
precedes the [draw](editor-draw-v4.json), recorded at 19:19:33 UTC on
25 December 2026. It binds the two modules, worker, broker, tone code
and solver manifest. The full viewer and independently generated wheel
both produced the same HTML.

| File | SHA-256 |
| --- | --- |
| HTML | `b9bf9f7814abf09ed3d0feb53e255295574e1692bfdfac921cec3625fd5b6f2f` |
| Manifest | `759ae075f540aaa9343eedd4f6dad59c23be8012c5a4546c88c8fcb1da2301ab` |
| Fourth draw | `227d92cc04d30677bede0665c0c2ea63230279781055342d406b7eae5682c39c` |

The test began with **2.198072 g/L Metol sulfate and 0.063021 g/L KBr**
after removing hydroquinone. Operating-system entropy selected 64
interior pairs and eight each at zero KBr, just above zero, maximum KBr
and near the lower Metol boundary. The requested 1.625/0.250 example
and 2.000/0 removal are two disclosed controls. No draw, probe position
or corresponding solution is in the application. The [numerical plan](experiment-v1.json)
keeps the development and estimator pairs separate from this exercise.

Use the entire D1 wedge for each comparison. The 35 positive knots and
fog represent 36 cm² in the 3.785 L tank. Add quarter points and one
random point per interval. Use linear exposure from fog to the first
knot and log exposure thereafter. These 140 additional samples have
zero area. Check the weighted columns against an independent run
without probes. At 360, 480, 600 and 720 s, run the 5 s and 3 s caps
in full even when the application would stop early. Compare both binaries and
the independently executed JavaScript interpolator. Require **less than
1%** absolute relative error in unclipped linear luminance at every
point including interpolation. A shown result also needs an estimate at
least as high as the measured error and identical white decisions.

## Numerical limits

The [per-recipe errors](editor-errors-v4.json) record all 392 pairs
of attempts. Each attempt has 176 comparisons. The worst errors for
the primary and finer caps were 0.214660% and 0.456349% respectively,
rounded up. All 137,984 comparisons were below 1%. The finer time
step need not reduce the combined error from all approximations.
Six diagnostic clipping mismatches occurred on the second attempt
at 720 s. All six were withheld.

| Seconds | Primary shown | Refined shown | Drafts | Worst shown, % |
| ---: | ---: | ---: | ---: | ---: |
| 360 | 88 | 10 | 0 | 0.3454941 |
| 480 | 88 | 10 | 0 | 0.2924352 |
| 600 | 88 | 0 | 10 | 0.1036303 |
| 720 | 0 | 0 | 98 | — |

All 49,984 points on displayed curves agreed on clipping, and the
estimates covered every measured maximum. This is an empirical check.
If any knot reaches 0.99 in unclipped Y, the editor withholds the
whole curve even if the current photo is darker. The 12-minute
observations above need matching desktop results. Never exchange a
similar recipe or time for an unresolved one.

The [exposure replay](exposure-v2.md) was repeated with the matching
table. The 25 knots, 16 recipe midpoints, three variants and five
off-grid edits gave 196 curves and 27,440 added probes. At 12 minutes
the stock D-76 quarter points gave **1.11803349% linear** and
**0.09750096% PCHIP**. In the collector the stock key is
`grid-4-4` because odd indices represent midpoints. The worst
PCHIP error including recipe interpolation was 0.155903% with zero
clipping disagreements. The full JSON from the replay had SHA-256
`337a9df7d43d0789bbae3c0cbf1d3d443d4417944113a94f60350b00235cace5`.

The same replay with NumPy X86_V4 disabled gave identical packaged
exposures, HTML, decisions, counts and lookup codes. Retain both
sets of floating-point reports. The exposure comparison then had
SHA-256 `1fb70c10621d56b1ae89dd4248e61e38ce184c7c6d660d2d04823ce01ba2c589`.
Seventy-two percentages in that report, 38 cap errors, ten browser
summary fields, one JPEG preview comparison and one endpoint
percentage changed by at most
2.23 × 10⁻¹⁴ percentage points. The decoded Y for that endpoint changed
by 1.74 × 10⁻¹⁸ or less. Replaying the original exposure comparison
also gave dispatch-dependent percentages. No input digest or raw
measurement was replaced. See the [dispatch checks](editor-replay.md#dispatch-and-identity).

## From the photo to decoded pixels

Check the offline files against Python at native depth. Convert
unprofiled sRGB to linear luminance and quantize to the editor's
16-bit linear input. The numerical column below compares the solved
strip and its interpolation to D1 at those exact levels, before
clipping. The two rendering columns compare decoded intensities to
the clipped local solution. The last column compares the saved
16-bit file to the clipped D1 simulation. Each number is the maximum
relative error in percent over the applicable pixels, rounded to
five decimal places. Preview pixels sample the same source locations
as the editor. The API readback precedes the final display compositor.

| Input at 480 s, 0 EV | Distinct Y | Numerical | 16F preview | 16-bit export | Export vs D1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Photo, first new formula | 8,131 | 0.08189 | 0.09645 | 0.01195 | 0.08840 |
| Photo, requested edit | 8,131 | 0.11423 | 0.08326 | 0.01191 | 0.12062 |
| Photo, removal | 8,131 | 0.07569 | 0.09643 | 0.01187 | 0.08310 |
| Gray16 ramp, requested | 46,719 | 0.11423 | 0.08810 | 0.01194 | 0.12073 |
| RGB16 small, requested | 28,938 | 0.11024 | 0.07243 | 0.00836 | 0.11657 |
| RGB16 12 MP, requested | 60,865 | 0.11423 | 0.08810 | 0.01194 | 0.12073 |

For the three photo cases both SIMD and scalar files gave zero code
error. Both renderers agreed on each native high-bit file. The
requested recipe was also compared with D1 over **all 65,536 linear
inputs**, independent of the distinct levels actually present after
sRGB decoding. The worst numerical error was 0.114233%, the export
rendering error 0.011937% and the export difference from D1 0.120731%.
The white count, shape, revision and recipe have separate checks.

### Nonzero exposure and stock controls

The [additional exercise](editor-offsets-v4.json) drove the exposure
slider to −3, −1.3, +1.7 and +3 EV for the first new formula at 360,
480 and 600 s, one new zero-bromide formula at 480 s and the requested
edit at 480 s. The RGB16 fixture includes black, linear code one,
white, saturated primaries and random colors. For each of the five
settings per backend, clear both caches, supersede the zero-offset
request, then check three exact chemistry hits. Every new exposure
requires the correct lookup and revision. Across 40 downloads, all
2,621,440 lookup entries and all saved pixels agreed with independent
Python code. The largest error on 48 levels against direct D1 columns
was 0.136462%. The largest preview and export rendering errors were
0.089939% and 0.011937%.

A diagnostic `canvas.toDataURL` PNG exposed a rounding difference.
The raw half-float value 0.50048828125 times 65,535 is 32799.49951171875
in binary64. Chromium's binary32 product rounds to 32799.5 and the
PNG contains 32800. This affected 576 repeated pixels at one level
on each backend. A separate identity ramp checked every raw value
and all 65,536 conversions. On each backend all matched binary32 and
128 differed by one code from binary64. The verifier requires exact
agreement with this serialization rule. The raw framebuffer and the
editor's own 16-bit download are checked separately.

The [stock verifier](../../../tools/check_mobile_png.py) formerly
converted RGB16 to RGB8 through Pillow. It reported a spurious 264-code
error on both the [native PNG revision](https://github.com/ChromiteCr/the_darkroom_atlas/commit/0d5f3c2e04f782077cedce9a4978ed3220104e2a)
and this build. Decoding native channels resolves it. Both 12 MP RGB8
and RGB16 stock exports now give zero maximum code error on both
backends. On this build the RGB16 files have identical SHA-256
`efd4214e9c998a47e700229e39d0c78c7bdd9edc3a6f4b3d2e7ebef7b5e4c0f3`.
The checker rejects stale script, table, source luminance, process or
exposure identity and checks the integrity digest under optimized
Python as well.

### Include the first rounding step

The [input interval audit](editor-render-v4.json) compares a continuous
linear input to the implemented output. Use all 284 accepted curves,
all 61 EV slider positions and each of the 65,536 rounded input
codes. Regenerate the responses in Wasm and verify both browsers'
records. Evaluate the [shipped lookup](../../../src/darkroom_atlas/mobile/tone.js)
in Node. All 1,135,345,664 entries matched an independent forward
calculation with SciPy at the rounded centers.

For a given input code the displayed value is constant. The continuous
positive target increases monotonically across the corresponding
rounding interval. For fixed output O, the ratio O / Y decreases as Y
increases. The largest absolute error relative to the target therefore
occurs at one of the two ends. Check both sides of every tie, using
one-sided intervals at zero and full scale. Evaluate the PCHIP and
linear fog segments directly in binary64 at these endpoints.
The [test](../../../tools/check_phone_render.py) rejects clipping or
reversed targets. It reports the individual worst positions, all at
+3 EV in this run.

| Output compared to continuous local Y | Largest relative error, % |
| --- | ---: |
| Input quantization alone | 0.114814 |
| Including 16-bit sRGB export | 0.125628 |
| Including 16F preview | 0.184958 |
| Including RGBA8 preview | 3.141512 |

These are numerical endpoint checks for the listed curves and transfer
functions. They do not bound other recipes, physical behavior, source
color management or the display compositor. The browser checks above
verify the corresponding canvas representations and actual file codes.

A second set of D1 integrations used the 48 original RGB16 levels
before luminance rounding at the four nonzero EV settings. They kept
the weighted load fixed. The largest numerical error was 0.136462%.
When input rounding counts against rendering, the largest errors were
0.099391% on 16F and 0.103928% on export. Against the direct D1 target
they were 0.215825% and 0.139501% respectively. Maxima occur at
different inputs. The component errors can have opposite signs.

### Where eight bits fail

There are two distinct losses.

* **Input.** Decoding the same RGB16 photo through an 8-bit browser
  surface changed 11,909,659 of 12 million linear input codes and
  11,561,772 output codes. This alone changed the predicted output by
  up to 0.82721% on that image and 0.84107% on the gray ramp. Use a
  supported opaque sRGB PNG for native input. JPEG and WebP still
  use the labeled browser RGBA8 path. Native input cannot recover
  precision already lost in the file.
* **Display.** The forced RGBA8 preview reached 2.92801% on the
  requested photo. Even the best possible per-pixel grayscale sRGB8
  code exceeds 0.8% for 37,360 of the 65,536 inputs at this setting.
  At input 481, target Y is 0.01002578246. Adjacent codes 25 and 26
  miss by 3.03782% and 3.03259%. Monotonicity rules out a better
  grayscale code. Averaging neighboring pixels would change the test
  and the image detail.

The editor prefers a verified 16F surface, including 2D if only that
route supports it. An 8-bit-only preview is marked coarse. The
16-bit download uses the source and curve, bypassing the preview.
This preserves the export comparison even with a coarse surface.
It cannot qualify that display.

### Compare a native image with 8-bit files

For this [four-format test](editor-formats-v4.json), use the same
12 MP unprofiled RGB16 control. Round its **sRGB channels** to the
nearest eight-bit code independently before encoding an RGB8 PNG,
a lossless WebP and a quality-95 JPEG without chroma subsampling.
Run each of the four files through the actual Open photo control in
a fresh offline browser. Select the requested eight-minute example.
Begin the download and immediately change the Metol amount to 1.75 g/L.
Repeat on both backends and both surface precisions.

Python decoded each file and reproduced the entire linear input raster
including its SHA-256 and CRC32. PNG8 and lossless WebP had identical
input rasters. JPEG changed 12,605,566 of the 36 million channel codes
relative to the nearest-eight-bit image. All 16 fresh solves agreed
on the worker record. Every downloaded pixel agreed with the independent
lookup for **its decoded source**. The high and coarse previews produced
identical download pixels with different, correct precision metadata.

| File | Linear levels | Pixels with a changed Y code | Changed output codes | Largest source effect, % | Largest decoded file change, % |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original RGB16 PNG | 60,865 | 0 | 0 | 0 | 0 |
| Nearest RGB8 PNG | 48,880 | 11,879,036 | 11,465,594 | 0.50690 | 0.52315 |
| Lossless WebP | 48,880 | 11,879,036 | 11,465,594 | 0.50690 | 0.52315 |
| JPEG | 43,468 | 11,927,765 | 11,658,145 | 8.27856 | 8.27634 |

The denominator is the result for the original RGB16 file at that
pixel. The source column holds the strip and scan fixed and compares
unclipped local Y. The last column decodes the actual output codes
back to linear Y. At zero-based row 1080, column 3962 the JPEG changed
the input Y code from 6085 to 7630, the largest modeled effect.
The earlier 0.82721% browser comparison used the browser's own RGB16
conversion. The separately rounded PNG8 here uses a different input.

Across these files, the largest rendering errors relative to each
file's own local result were 0.08811% in 16F, 3.06245% in RGBA8 and
0.01194% in the saved 16-bit PNG, rounded up. Keeping a float canvas
or a 16-bit download cannot reverse source compression. Neither the
lossy example nor the nearest-eight-bit comparison is a general bound
on those formats.

## What got faster

Both runs used headless Chromium on an AMD EPYC 9V74 Linux cloud
desktop. The container had a four-CPU quota. Both the 2D canvas and
WebGL 2 used the ordinary Chromium compositor with software SwiftShader.
The viewport was 390 × 844 CSS pixels. The main input used the same
96 × 64 RGB8 sample enlarged to 4000 × 3000 as the [first run](editor-results-v1.json).
Each preview was 1100 × 825. The sample has only 8,131 linear levels
and compresses well. Use the additional RGB16 input and random RGB8
noise results when judging sensitivity to image content. A fresh offline browser received the
actual HTML from memory once. Further requests were blocked and the
harness required an empty network history beyond that one load.

The [main run](editor-results-v4.json) times input through an animation
callback and the following task. This is a frame opportunity. It
cannot measure the panel. Count distinct changed pixels on the sampled
preview at both half-float and 8-bit precision. Reconstruct the changed
codes independently in Python. All rates below divide actual changes by
elapsed time. The 98-edit series starts with a new worker. The other 97
unique recipes miss both caches. There were 88 primary results and ten
refinements. Ten separate cold edits each start a new worker. The 96
exact hits revisit four recipes. Addition and removal use real form
handlers with caches cleared first.

| 480 s workload | CPU median / p95 / worst ms | WebGL median / p95 / worst ms |
| --- | --- | --- |
| Original 98 misses | 49.85 / 83.00 / 105.40 | 52.75 / 90.23 / 194.20 |
| Fourth draw, 98 misses | 33.20 / 50.63 / 60.80 | 35.10 / 52.00 / 82.20 |
| Cold, 10 | 51.60 / 63.66 / 64.70 | 64.00 / 73.87 / 79.00 |
| KBr addition, 12 | 31.20 / 33.51 / 33.90 | 33.00 / 35.00 / 35.50 |
| KBr removal, 8 | 29.60 / 33.10 / 33.10 | 32.60 / 44.00 / 49.60 |
| Exact hit, 96 | 16.60 / 18.88 / 20.80 | 19.90 / 33.45 / 48.10 |
| Paced completions | 31.20 / 36.57 / 56.30 | 33.30 / 42.90 / 48.10 |

| Distinct previews/s | Original CPU | Current CPU | Original WebGL | Current WebGL |
| --- | ---: | ---: | ---: | ---: |
| Serial misses | 18.50 | 29.37 | 17.03 | 26.48 |
| 90 edits paced by animation callbacks | 9.56 | 28.61 | 11.59 | 26.83 |
| Exact hits | 44.61 | 60.01 | 28.70 | 45.00 |

The new 90-edit runs showed 87 and 81 distinct frames respectively.
Three and nine solves were cancelled. Both discarded two late replies,
already accounted for in cancellations. The first serial miss took
60.80 and 64.10 ms. The estimates screened the complete strip before
display. **Neither backend sustained 30 uncached previews/s** in the
main run.

### Exercise the 12 MP RGB16 input throughout

The save-only RGB16 test starts with a new browser. In a separate
experiment, run the **entire** edit and save sequence on this image
with a fresh process and the ordinary 100 ms memory sampler. The full
file contains 60,865 distinct linear levels and its preview has 57,997.
The verification code traverses all preview levels to count changes.
Every serial record and every draft at every time matched the RGB8 run.

| RGB16 workload | CPU median / p95 / worst ms | WebGL median / p95 / worst ms | Distinct/s, CPU / WebGL |
| --- | --- | --- | --- |
| Serial misses, 98 | 32.40 / 52.62 / 114.00 | 33.10 / 49.21 / 68.30 | 26.26 / 27.70 |
| Exact hits, 96 | 15.00 / 20.68 / 43.60 | 17.95 / 33.92 / 44.10 | 59.04 / 46.62 |
| Cold, 10 | 61.70 / 68.27 / 68.90 | 66.95 / 73.35 / 77.40 | — |
| KBr addition, 12 | 33.35 / 68.44 / 79.00 | 30.95 / 35.77 / 38.90 | — |
| KBr removal, 8 | 31.45 / 35.09 / 35.90 | 32.55 / 45.64 / 49.70 | — |
| Paced completions | 31.40 / 41.12 / 50.00 | 33.30 / 45.42 / 49.90 | 26.32 / 22.88 |

CPU showed 79 of 90 paced inputs and canceled 11. WebGL showed 69
and canceled 21. On each backend five late replies were discarded
within those counts. One CPU miss took **114 ms**, exceeding the
target even before the larger slider exercise is considered.

### Separate the calculation from drawing

The first and fourth draws differ. For a matched comparison, the
[phase profiler](../../../tools/profile_phone_edits.cjs) also ran both
published HTMLs on the same nine development pairs and same photo.
The [profiles](editor-profile-v4.json) include nine cold starts, five
further passes without hits and 45 matched worker calls with no redraw.
Every stationary call had to reproduce the corresponding edit's
worker checksum. Times are medians in ms for the primary path.

| Phase | Original CPU | Current CPU | Original WebGL | Current WebGL |
| --- | ---: | ---: | ---: | ---: |
| Worker, still image | 28.5 | 12.7 | 27.6 | 12.4 |
| Worker, editing | 36.8 | 18.1 | 36.3 | 19.2 |
| 65,536-entry lookup | 6.7 | 1.2 | 6.7 | 1.1 |
| Edit through frame opportunity | 50.1 | 32.5 | 49.7 | 33.6 |

The CPU profiles and [integration changes](solver-performance.md)
led to paired equilibrium solves, safer early rejection of doomed primary
trials and an exact monotone lookup. The renderer writes a packed RGBA
word per pixel on CPU. WebGL updates one channel of a fixed tone texture.
Status changes no longer shift controls at the tested widths. The preview
stays labeled while solving. A failed GPU update redraws on CPU or leaves
a draft. The loss and allocation tests check that a new revision cannot
claim the previous pixels.

Over the 54 edits, the measured browser processes consumed about 101 ms
of CPU time per edit on 2D and 152 ms on WebGL. The GPU process alone
used 56 and 108 ms respectively. These are cumulative thread times.
Changing only the compositor with `--disable-gpu` dropped the 2D cost
to 47 ms and gave 31.15 serial misses/s. Its paced rate was 27.52 and
one cold diagnostic edit took 116.8 ms. This setting is a diagnostic,
outside the primary comparison.

A separate Linux scheduling diagnostic found throttling in 0/20 quota
periods on 2D and 1/22 on WebGL. The whole group averaged 2.35 and 3.31
busy cores while editing, falling to 1.09 and 1.10 with the image held
still. The synchronous WebGL error check took 1.00 / 9.47 / 31.60 ms
over 54 edits, including 31.60 of a 31.70 ms draw. It can wait on prior
GPU work. Keep it to detect failed uploads. These observations support
software rendering contention as one contributor. They cannot explain
a specific outlier in a different trace.

### Check revisions and failure paths

The [browser trace](editor-results-v4.json) exercises actual ingredient
additions, removal of hydroquinone, zero bromide, undo and restore.
Removing the last agent, changing a fixed ingredient or leaving the
tested range blocks local export. A second revision completed before
an intentionally delayed earlier response. Releasing the old response
left the new revision on screen. Forty immediate slider events canceled
39 requests, then undo restored the prior result in one gesture.

In the main interactive replay both backends recorded 43 cancellations,
one discarded late reply and no active job at exit. There were 34
completions on CPU including 14 hits and 35 on WebGL including 15 hits.
The extra WebGL case exercises surface recovery. Page suspension, a
simulated memory-pressure event and a corrupted cache reply all required
fresh verified solves before reuse. Tests also exercised a missing
runtime, simulated encoder failure, cancellation and export during edits.
These injected events cannot establish behavior under real OS pressure.

The [replay checker](../../../tools/check_phone_editor.py) rebuilds the
viewer, recomputes worker hashes using ECMAScript number spelling and
checks the complete PNG run against the original capture, source,
revision and solver. Preview dimensions, storage, readout and encoding
are mandatory even without a separate preview capture. The check rejects
one-code differences and recomputed checksums over inconsistent fields.
Unkeyed digests do not authenticate the author of a file.

### Extended slider workload

In the [single-axis exercise](slider-check.md), each backend handled
1,808 inputs across serial, 30, 40 and 60 Hz conditions. Serial Metol
and KBr runs gave 29.40 and 32.88 changes/s on CPU, 27.44 and 27.22 on
WebGL. A WebGL edit at 0.095 g/L KBr took **159.8 ms**, including
19.8 ms in the worker. The next input can arrive before presentation.
In the 60 Hz KBr run only two changed opportunities survived on each
backend. Under the stricter timing rule both counts were zero.
Every final edit settled on its own verified record.

The direct controls for the 451 unique slider positions cover both
attempts at all four times, 635,008 numerical comparisons. All 451
passed at eight minutes. The largest displayed error over all times
was 0.424868%. The numerical screen withheld 15 ten-minute cases and
all twelve-minute cases. See the [all-time decisions](editor-times-v4.json).

## What a full save costs

Start with the requested 1.625/0.250 recipe visibly ready. Measure from
the click invocation through Playwright's completed save to local disk.
Each cell gives median / p95 / worst ms for ten downloads. The editing
group starts a new 1.75/0.250 solve with both caches cleared immediately
after clicking. All of these files must describe the revision on screen
at the click, even after the later revision completes. Check every saved
record, byte digest and filename. Decode the final file of each group
and check every pixel.

| 12 MP input | CPU save | CPU save and edit | WebGL save | WebGL save and edit |
| --- | --- | --- | --- | --- |
| RGB8 photo | 144.71 / 191.82 / 210.65 | 137.35 / 173.69 / 185.08 | 155.76 / 203.91 / 216.82 | 142.64 / 161.11 / 168.96 |
| RGB8 noise | 283.02 / 318.98 / 327.34 | 246.11 / 299.71 / 304.58 | 283.41 / 378.31 / 415.66 | 232.91 / 283.20 / 284.81 |
| RGB16, save only | 432.87 / 487.40 / 498.11 | 407.90 / 447.00 / 451.38 | 408.82 / 478.75 / 505.32 | 429.24 / 508.70 / 528.73 |
| RGB16, after edits | 469.17 / 551.34 / 575.25 | 489.52 / 667.67 / 716.85 | 444.97 / 486.82 / 509.93 | 435.36 / 470.42 / 472.65 |

The slowest of the first 120 saves was 528.73 ms. The 40 RGB16
downloads after the full edit workload reached 716.85 ms. The original run's
slowest save was 744.40 ms on noise. That run did not include RGB16.
The additional 80 saves under denser memory sampling peaked at 839.48 ms
on CPU while editing the noise fixture. Results depend on competing work.
In a separate stock D-76 RGB16 regression, the harness switched modes after
starting the save while several Python integrations were active. One save
per backend took 724 ms on CPU and **1067 ms on WebGL**. This exceeds
one second. The bytes were identical. These two loaded observations
cannot estimate a percentile or isolate a cause.

### Download requests and completions

In a repeat of the **small** offset correctness test the CPU path
received ten files in 850 ms. Download 11 did not arrive within 30 s.
The 192 × 144 input allows much faster exports than a 12 MP photo.
To isolate the failure, alternate 0 and +1 EV on that input, starting
a save as soon as the next edit is ready after the preceding request.
Count events, matching filenames and successful downloads. Also try
16 requests at least 150 ms apart in the same browser.

| Build and recipe | CPU rapid | WebGL rapid | CPU spaced | WebGL spaced |
| --- | --- | --- | --- | --- |
| [main](https://github.com/ChromiteCr/the_darkroom_atlas/commit/6d5d9d9e0678f2ee2139779903ca2995ca1f3819), stock | 10/16 | 10/16 | 16/16 | 16/16 |
| [First editor](https://github.com/ChromiteCr/the_darkroom_atlas/commit/54b1f24af3e43d5e827619d3e8116456396bdfae), local | 10/16 | 10/16 | 16/16 | 16/16 |
| Fourth freeze, local | 10/16 | 10/16 | 16/16 | 16/16 |

On every path Chromium reported only the first ten files during the
rapid sequence. All 16 requests had reached the editor's download
handoff. The page can report a request but cannot certify a completed
filesystem write. The [offset test](../../../tools/check_phone_offsets.cjs)
now waits 150 ms after a completed download before the next tiny-image
request. It reproduced all 40 earlier files and measurements with
no retries. The shared save helper, app and timed 12 MP tests are
unchanged. Retain this limitation for device testing.

### Memory

Sample proportional set size across Chromium's processes, including
the renderer and software GPU, via Linux `smaps_rollup`. Values are
decimal MB. The first two rows compare the same RGB8 inputs as the
first run. A separate repeat samples more often during load, save and
readback. It changes the workload and must agree on the files.

| Peak sample | Original CPU | CPU | Original WebGL | WebGL |
| --- | ---: | ---: | ---: | ---: |
| Photo, 100 ms | 566.98 | 480.50 | 521.79 | 469.14 |
| Noise, 100 ms | 546.37 | 482.50 | 548.61 | 491.76 |
| RGB16, save only, 100 ms | — | 475.70 | — | 479.15 |
| RGB16 with edits, 100 ms | — | 506.17 | — | 488.90 |
| Noise, 20 ms | — | 483.42 | — | 488.93 |
| RGB16, 20 ms | — | 477.47 | — | 495.58 |

A native PNG decoder transfers the final luminance array from a
short-lived worker and releases compression buffers before subsequent
operations. The encoder limits the incompressible path to bounded slabs
and reuses the export's source, curve and lookup. Save-only samples
missed a problem after the full RGB16 workload. Sampled CPU totals
reached 449.22 MB on load, 481.57 MB on edit, **506.17 MB on save**
and 501.60 MB on diagnostic readback. WebGL reached 447.47, 467.68,
488.90 and 479.49 MB respectively. These costs include browser
infrastructure and in-page test allocations. The longest interval
between samples was 323 ms normally and 85 ms in the denser runs.
A short allocation could escape either measurement. The physical GPU
and true combined peak remain unmeasured.

### Investigate the excess memory

A separate diagnostic added a Chromium DevTools Protocol session to
the CPU run. It read `Runtime.getHeapUsage` after load, after all
edits, after each of the 20 saves and after readback. Both sessions
kept network emulation offline. Each variant used a new process, the
same RGB16 source and all 392 formula/time decisions. The raw answers
and final compressed image chunks agreed. All sizes are decimal MB.

| Diagnostic | Backing storage after edits | Highest backing sample after a save | Highest browser PSS |
| --- | ---: | ---: | ---: |
| Unmodified viewer and comparison | 36.63 | 56.56 | 490.36 |
| 64-row CPU draw buffer | 29.94 | 49.86 | 510.78 |
| Group PNG blocks into 256 KiB Blobs | 36.64 | 56.56 | 495.65 |
| Both changes | 29.71 | 49.87 | 508.94 |
| Only reuse the test's two comparison arrays | 36.87 | 60.71 | 509.70 |
| Group and detach consumed output buffers | 36.64 | 39.65 | 532.68 |

With an 1100 × 825 RGBA16F image the smaller scratch buffer saves
6,696,800 bytes, but requires 13 writes to the canvas. Reusing only
the test arrays reduced the editing-stage PSS from 474.34 to 454.60 MB.
The later save-stage peak still exceeded 500 MB. Releasing consumed
buffers reduced JavaScript backing storage without bounding memory in
the other processes. The trials were single runs and the variation
in total memory is larger than the expected scratch savings. None
demonstrated a reliable combined improvement. Retain the original
renderer and comparison workload. Keep the **506.17 MB** observation
in the main decision.

## Scope of the remaining work

These tests use uncalibrated D1 starting values and training or synthetic
conditions. The reserved paired T-Max records are outside the staged
runtime. Keep the D1 freeze and validation gates open. Numerical
agreement with D1 tells us how well the experiment reproduces a model.
It cannot measure what the film would do.

For the next device test, use the exact HTML digest above on a named
phone in airplane mode. Confirm local file launch, blob workers, the
chosen module and the surface depth. Keep cold, novel, cached and
canceled edits separate. Instrument actual presented frames and
completed filesystem writes, including failures. Count shared CPU and
graphics buffers once. Repeat under interruption, low storage and
memory pressure, and maintain the edit and save workload until the
temperature stabilizes. Record power, throttling and drop counts. A
headless desktop browser cannot provide these measurements.

Follow the [measurement plan](../../d1.5-measurement.md) before any
claim about real film. Reserve independent rolls, baths and scenes.
Preregister acquisition, observed instrument floors and sample counts.
All 25 observables, including sharpness, halation and grain, need
individual and simultaneous 95% error bounds strictly below 5% for
both preview and export. The proposed 3% physical, 1% numerical and
0.8% rendering budgets remain separate. There is no release approval.
