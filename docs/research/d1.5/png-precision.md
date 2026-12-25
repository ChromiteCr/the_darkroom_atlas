# Offline image precision and memory

These results concern the [first PNG decoder update](https://github.com/ChromiteCr/the_darkroom_atlas/commit/0d5f3c2e04f782077cedce9a4978ed3220104e2a).
See the [current editor measurements](editor-performance.md) for the
new worker, the same high-precision inputs and a denser memory check.

## Input, preview and export are separate measurements

The [first editor](editor-offline.md) decoded photos using an 8-bit canvas.
On a grayscale ramp containing every unsigned 16-bit sRGB code, this reduced
the input to 256 distinct linear luminance codes. Exporting more bits could
not restore the missing levels. The [new decoder](../../../src/darkroom_atlas/mobile/viewer.js)
streams opaque non-interlaced PNGs at 8 or 16 bits per component. It
checks dimensions, chunk boundaries, CRCs, filter types, row counts and
opacity, reconstructs individual big-endian channels, applies the sRGB
transfer function and sums linear RGB with coefficients 0.2126, 0.7152
and 0.0722. It retains a single full-resolution 16-bit linear Y plane.

Untagged PNGs are assumed to be sRGB. An sRGB chunk or matching standard
chromaticity and gamma tags are supported. A 16-bit file with an unsupported
profile, transparency, interlacing or orientation tag is rejected. A failed,
cancelled or superseded decode leaves the last valid source intact. For
JPEG, WebP and browser-managed color conversion the editor reports the
8-bit decoded channel depth. Version 4 of the embedded PNG record binds
the decoder, input depth and, for direct PNGs, the color type. The source
CRC is over the decoded big-endian linear Y codes. The run checksum and
solver identity remain separate checks.

The [browser exercise](../../../tools/check_phone_input.cjs) opens the
actual file with the normal editor. It also replays the original browser
8-bit decoder on the same input, keeping the high-precision lookup and
solver result fixed. “Input loss” below measures the worst relative
difference in decoded export luminance between these two paths. It does
not include solver error or display quantization.

| 16-bit input | Distinct Y, native / browser | Y changes | Export changes | Input loss |
| --- | ---: | ---: | ---: | ---: |
| Gray ramp | 46,719 / 256 | 64,887 | 62,871 | 0.841063% |
| RGB ramp | 28,938 / 252 | 65,225 | 63,409 | 0.404303% |
| 4,000 × 3,000 RGB | 60,865 / 48,924 | 11,909,659 | 11,562,660 | 0.827206% |

The [independent decoder](../../../tools/phone_photo_reference.py) reads
native PNG samples using imagecodecs. The [replay](../../../tools/check_phone_editor.py)
checks source CRC, every decoded output pixel and every raw preview sample.
It recomputes the tone mapping with SciPy and compares with direct D1
development of every input level at 1.625 g/L Metol sulfate, 0.250 g/L KBr,
no hydroquinone and 480 s. The fixed film load remains 36 cm². Only the
additional reference probes have zero area.

| Input | PNG code difference | Export rendering | Float preview rendering | Export vs D1 |
| --- | ---: | ---: | ---: | ---: |
| Gray ramp | 0 | 0.011985% | 0.088240% | 0.094883% |
| RGB ramp | 0 | 0.008366% | 0.072017% | 0.092220% |
| 12 MP RGB | 0 | 0.011985% | 0.088240% | 0.094897% |

These are pointwise maxima on the tested images. Rendering compares decoded
luminance with the local scan after clipping. There were no disagreements
on clipping. The CPU and WebGL previews and exports matched each other.
The preview grid uses at most 1,100 pixels on the long edge. These tests
sample the canvas before the display compositor and do not measure the
screen, camera or real film.

## Fallback and resource use

A missing JavaScript Float16Array constructor does not imply an 8-bit
graphics surface. The editor converts each normalized 16-bit code directly
to the nearest binary16 value. All 65,536 conversions matched the browser's
half-float constructor. Where WebGL cannot store float16 but the CPU can,
the editor switches to the floating-point 2D canvas. If neither can, it
shows a visible 8-bit warning and keeps export at full precision. Removing
both float surface capabilities produced **2.927224%** rendering error on
the requested example and up to **2.961547%** across the three photo
edits, above the 0.8% budget.
Inspect the 16-bit PNG on a suitable display. No display mode can restore
detail missing in an 8-bit source.

A short-lived worker handles input stream buffers and transfers the finished
linear Y array. When a worker cannot be created, the same decoder can run
on the main thread. A single 64-row scratch slab now feeds the PNG writer.
The browser receives the download before the object URL is revoked after
150 ms. The browser controls final file handling, which still needs testing
on the target device. A trial that explicitly detached individual output
blocks after wrapping them in Blob objects retained more memory during
repeated saves and was rejected.

The [full report](editor-input-v1.json) uses the same headless Chromium,
390 × 844 viewport, SwiftShader and 98-edit draw as the [original run](editor-offline.md).
The numerical report was byte-identical across all 392 cases. The serial uncached group
includes the first worker request. During the 30 Hz drag, 19 of
90 requests reached a distinct CPU frame opportunity and 32 reached one
on WebGL. The remaining 71 and 58 were cancelled. The serial benchmark
showed all 98 distinct revisions. The worst uncached latency still missed
100 ms. Throughput still missed 30 uncached previews per second.

| Metric | CPU before | CPU after | WebGL before | WebGL after |
| --- | ---: | ---: | ---: | ---: |
| Uncached, median / p95 / worst ms | 49.85 / 83.00 / 105.40 | 50.85 / 84.04 / 135.90 | 52.75 / 90.23 / 194.20 | 52.55 / 83.77 / 128.70 |
| Distinct serial frames/s | 18.50 | 17.80 | 17.03 | 17.68 |
| Chart peak MB | 566.98 | 491.13 | 521.79 | 461.25 |
| Noise peak MB | 546.37 | 488.97 | 548.61 | 498.53 |

The largest of 80 completed 12 MP chart and noise saves took 712.21 ms.
The clock includes the browser download and the test's copy to disk.
Sampled PSS includes the whole dedicated browser process tree, including
the software GPU and the extra canvas readback. The report separates
readback from editing and save. The largest sample is close to the 500 MB
budget. A 100 ms sampling interval can miss transients. This is a desktop
observation only. Physical qualification, sustained performance on a
named phone and its combined CPU/GPU memory limit remain open.

## Reproduction

Use the staged data, lock, toolchain, original draws and references in the
[editor replay](editor-offline.md). At the PNG follow-up revision, regenerate
the viewer and all browser captures in an empty output directory, then
add the following high-bit tests before the analysis command. The synthetic
fixtures and D1 results stay outside the application.

```sh
python tools/phone_photo_reference.py out/replay/precision --make-inputs
for image in ramp rgb large; do
  node tools/check_phone_input.cjs "$html" "out/replay/precision/$image.png" \
    "out/replay/precision/$image"
done
python tools/check_phone_editor.py out/replay/refs \
  --viewer "$html" --source "$photo" --browser out/replay/main \
  --pixels out/replay/pixels --ramp out/replay/ramp --fallback out/replay/fallback \
  --noise out/replay/noise --noise-source out/replay/noise.png \
  --precision out/replay/precision --receipt out/replay/errors.json > out/replay/results.json
cmp out/replay/errors.json docs/research/d1.5/editor-errors-v1.json
```
