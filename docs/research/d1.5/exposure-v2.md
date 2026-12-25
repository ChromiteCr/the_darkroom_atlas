# Replaying a strip and checking exposure interpolation

## Decision and scope

Use the actual binary64 exposure columns of the build as reusable **inputs**.
These are 36 × 4 volume and surface exposures for ISO daylight on one film.
They contain no bath responses. The mobile solver can read them only when
every generating configuration field matches, including model source, consumed
models, development schedule, film, 35 log exposures, process, start file,
numeric dependencies, precision and interpolation. The table records the same
shape and little-endian byte hash as before. The constructor checks this hash
before use. The cache key and each outgoing response independently hash the
arrays actually passed to development. A one-bit mutation changes that key.
An incompatible configuration uses fresh native optics under its own metadata.
The full D1 model and its native exposure calculation are unchanged.

The table is a trusted build artifact. Wheel integrity protects its bytes.
As before, an imported strip uses an unkeyed SHA-256 envelope over every field.
Only accept files from a trusted producer. A checksum cannot prove origin or
that a malicious author ran a simulation. The viewer compares exact metadata
and checks the envelope, shape, monotonicity, composition and pending revision.
A native hash mismatch has no tolerance or alias. Do not edit a digest to
transfer a result. Build a new matched set from source. Regenerating from
native inputs is deliberately allowed to produce a different build.

## Baseline and reproduction

The run used Linux x86-64 AMD EPYC 9V74, Python 3.13.5, NumPy 2.5.5, SciPy
1.18.1, uv 0.13.9 and Node 24.22.3. The base was
`6d5d9d9e0678f2ee2139779903ca2995ca1f3819`. Lockfile SHA-256 was
`ffb3b20b5b7f1fd5f6b0f00260dd878fc370e0cc01b1339b9db9c552aa2b8663`.
On that unmodified revision the 14 mobile tests passed at default dispatch.
With `NPY_DISABLE_CPU_FEATURES=X86_V4`, both
`test_pack_matches_model_and_process` and
`test_host_strip_integrity_in_offline_script` failed. The native hashes were

- default, `405313f685592358988f5253932874a42ab15d05be565f2666327f576be0f192`
- V4 disabled, `f1c08184dda5b589b7e4b89006f5258cab6ac8116261fe8c85c80f806f6351d6`

With V4 disabled, both native and frozen stock curves differed from the
default-dispatch table by at most 8.88 × 10⁻¹⁶ D. Identical optical inputs
do not imply identical downstream transcendental functions. This comparison
is numerical only. Each strip retains its own integrity digest.

Run from a clean checkout of this change with fresh output paths. Always
stage the runtime-only root *before* invoking the selected tests, since
`tests/conftest.py` copies its entire data root. Only the two runtime
sensitivity curves are included. No D1 held-out records are required.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
uv sync --locked --group report --group digitize
.venv/bin/python tools/mobile_runtime.py out/mobile-data
export DARKROOM_ATLAS_DATA="$PWD/out/mobile-data"
.venv/bin/atlas check-data
.venv/bin/ruff check
.venv/bin/pytest -o addopts= -q tests/mobile
NPY_DISABLE_CPU_FEATURES=X86_V4 .venv/bin/pytest -o addopts= -q tests/mobile
.venv/bin/python tools/mobile_reference.py out/probes --workers 3
.venv/bin/python tools/check_exposure.py out/probes > out/exposure-report.json
```

The second dispatch test is for x86 hosts with NumPy X86_V4. To make a
different build explicitly, run `.venv/bin/python tools/build_mobile.py
--native-exposure --workers 3` **before** generating any viewer, host strip
or test archive. It recalculates the arrays, all 44 direct recipes and the
validation results and publishes one table by atomic replacement. Run the
checks above on the new build and generate both files again with
`atlas mobile-preview` and `atlas mobile-curve`. Do not ship a viewer from
another build or reuse an old archive after a model change.

## Probe design

The [registration](experiment-v1.json) identifies the numerical cases.
This test covers 25 recipe knots, 16 independent recipe midpoints, the three
individual variants, the edited example and four more off-grid concentrations.
For each recipe the independent D1 run couples all columns to 3.785 L with
exactly 1 cm² per original column, including fog. The 105 published quarter
probes plus 35 additional seeded random probes have zero tank weight. Check
both visual and scan densities against a separate 36-column solve (absolute
tolerance 10⁻¹⁰ D). Repeat at 360, 480, 600 and 720 seconds.

The checker runs the shipped JavaScript in Node, first with the directly
solved nodes, then with the actual grid/preset paths. It compares each
evaluation with SciPy PCHIP and separately with the direct probe. Fog to
the first node is linear in H. All other intervals are cubic Hermite in
log₁₀ H. Score errors in unclipped linear Y before transfer and quantization.
Test slope by consecutive dense-grid secants and speed by the interpolated
crossing 0.1 D above fog. Count clipping separately at linear Y ≥ 1. No
point can reach 1% error. Report changes in clipping even when the unclipped
numerical limit passes. The GPU and CPU use the same 65,536-entry lookup.

## Results for this build

The rebuilt table SHA-256 was
`b264da84f7b4623166ee6d471d62efcbd133898fa2f85f6993f9b0313465f980`.
All 196 curves remained monotone and bracketed the speed point. The
27,440 extra measurements per method include 6,860 new non-quarter
locations. All were within their neighboring density bounds. Neither method
of choosing PCHIP nodes changed any clipping decision among the 11,657
clipped positive samples or the other tested samples.

| Maximum error | Direct nodes + PCHIP | Recipe interpolation where applicable + PCHIP |
| --- | ---: | ---: |
| Unclipped Y across all points | 0.154067% | 0.155903% |
| Y at independent non-quarter points | 0.082365% | 0.106771% |
| Y for log H below −2.5 | 0.088245% | 0.088245% |
| Y for log H above 0 | 0.154067% | 0.155903% |
| Scan density | 0.000374411 D | 0.000378868 D |
| Fog | 0 D | 0.000000930 D |
| Speed crossing | 0.000531 log H | 0.000531 log H |
| Secant slope | 0.009722 D per log H | 0.009722 D per log H |

The largest combined error was at the 1.875 / 5.25 g/L recipe midpoint
after 480 s. The original 12 minute stock quarter probes gave 1.11803349%
linear and 0.09750096% PCHIP. The edited example at 480 s gave 0.24542848%
and 0.05471225%. The independent 16-midpoint visual maximum at the nodes
was 0.000107243 D. These are accepted for **experimental interpolation**
only. They do not cover reduced chemistry, new films, continuous ranges,
physical accuracy or a fitted D1 reference.

The [offline browser exercise](../../d1.5-preview.md) on Chromium with
software WebGL 2 and forced CPU produced byte-identical 4000 × 3000
16-bit PNGs for the stock edit during a later removal. All decoded pixels
matched the independent Python check, with maximum code error zero. Single
host save observations were 240 and 252 ms. The offline wheel check passed
with 127 runtime assets. A broader selected check passed 451 tests with
seven slow deselections and the existing expected bromide trajectory failure.
The unrestricted suite would include reserved records and was not run.
B01, E03 and phone qualification remain open.

```sh
.venv/bin/pytest -q tests/mobile tests/validate/test_mobile*.py \
  tests/test_d0_regression.py tests/data/test_provenance.py tests/chemistry \
  tests/develop/test_schedule.py tests/develop/test_rosenbrock.py \
  tests/develop/test_column_batches.py tests/develop/test_prepass.py \
  tests/micro/test_measure.py tests/validate/test_image_profile.py -ra
UV_CACHE_DIR="$PWD/.cache/uv" .venv/bin/python tools/check_offline_wheel.py
```

The final focused mobile selection passed 21 tests with each dispatch,
including the two previously failing checks, both independent direct
regressions, the frozen-input mutation tests and the full luminance lookup.
