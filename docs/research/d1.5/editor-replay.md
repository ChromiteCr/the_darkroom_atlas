# Reproduce the full-wedge editor checks

Use the checkout containing the [fourth freeze](https://github.com/ChromiteCr/the_darkroom_atlas/commit/9005325a6e547dd9f5ca67e0040063909d9640fd)
and the subsequent fourth-draw tests. The [results](editor-performance.md)
refer to simulated tone on a desktop. The editor itself needs no Python,
network, compiler, measurements directory or saved response.

## Prepare a clean environment

Use the [locked versions and native tools](editor-offline.md#reproduction).
The replay used Zig 0.14.1, Python 3.13.5, NumPy 2.5.5, SciPy 1.18.1,
Node 24.22.3, Playwright 1.62.1 and Chromium 156.0.8078.79. Check out the
whole review stack. Use new output paths. The runtime staging command
intentionally excludes the reserved D1 data and mixed reference tables.
Keep the environment variable set for every command, including pytest.
Install a C11 compiler and Chromium separately. Resolve the locked
packages and Hatchling into the uv cache before the offline wheel check.
Zig and Playwright are build and test tools only.

```sh
uv sync --locked --group report --group digitize
export PATH="$PWD/.venv/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export CHROMIUM=/usr/bin/chromium
out="$PWD/out/fourth"
mkdir -p "$out"
uv pip install --target "$out/compiler" ziglang==0.14.1
export ATLAS_ZIG="$out/compiler/ziglang/zig"
npm install --prefix "$out/test-tools" playwright@1.62.1
export NODE_PATH="$out/test-tools/node_modules"
python tools/mobile_runtime.py "$out/data"
export DARKROOM_ATLAS_DATA="$out/data"
atlas check-data
ruff check .
pytest -q -o addopts= tests/mobile
NPY_DISABLE_CPU_FEATURES=X86_V4 pytest -q -o addopts= tests/mobile
python tools/build_phone.py --check
NPY_DISABLE_CPU_FEATURES=X86_V4 python tools/build_phone.py --check
python tools/check_offline_wheel.py
```

### Dispatch and identity

Use the two dispatch modes on an x86 host with X86_V4. The
[exact optical replay](exposure-v2.md) and [build instructions](numerical-gate.md#reproduction-and-provenance)
explain how to keep native inputs separate from packaged ones.
Never transpose a digest onto a numerically similar exposure. The two
binaries and their enclosing manifest are checked even on a scalar browser.
The matched table and unreacted film are the only fixed numerical inputs.
The Metol-only path cannot use a solved stock curve.

To repeat the alternate check, set `NPY_DISABLE_CPU_FEATURES=X86_V4`
in a fresh shell with the same staged runtime. Rebuild the HTML into
a new path. Compare its bytes. Rerun `check_exposure.py`,
`check_phone_editor.py`, `check_phone_profile.py` and
`check_phone_render.py` on the **same captures**, saving their outputs
to different files. On the tested host the HTML and profile agreed
byte for byte. The [numerical reports](editor-performance.md#numerical-limits)
contain several last-bit floating differences. Check exact identity,
code, count, clipping and decision fields separately from measured
floating residuals. Keep both raw reports and the original controls.

## Collect controls and compare both Wasm implementations

```sh
python tools/mobile_reference.py "$out/optics" --workers 3
python tools/check_exposure.py "$out/optics" > "$out/exposure.json"
python tools/check_phone_chemistry.py --sanitize
python tools/build_phone.py --calibrate "$out/gate" --workers 3 --report "$out/calibration.json"
python tools/check_phone_strip.py "$out/gate" --only portable --sanitize --out "$out/portable.json"
python tools/build_phone.py --check
```

Run calibration on a disposable checkout of the same build. It writes
the matching assets and evidence again. Expect identical module, gate
and manifest bytes before continuing. Hardware timings can vary. Do not
edit the draw to match a changed build. A numerical change needs new
calibration, a new committed freeze and a new draw.

```sh
html="$out/editor.html"
photo="$out/photo.png"
atlas mobile-preview "$html"
atlas mobile-curve --start docs/research/d1/d1-start-values.json \
  --set hydroquinone=0 --set potassium-bromide=0.3 > "$out/desktop.json"
atlas mobile-curve --start docs/research/d1/d1-start-values.json \
  --set hydroquinone=0 --set metol-sulfate=1.5 > "$out/uncertain.json"
python - "$out" <<'PY'
import sys
from pathlib import Path
import numpy as np
from PIL import Image
root = Path(sys.argv[1])
with Image.open("tests/assets/sample.png") as source:
    source.convert("RGB").resize((4000, 3000)).save(root / "photo.png")
noise = np.random.default_rng(150508).integers(0, 256, (3000, 4000, 3), dtype=np.uint8)
Image.fromarray(noise).save(root / "noise.png", compress_level=1)
PY
python tools/phone_photo_reference.py "$out/precision" --make-inputs
python tools/check_phone_highlights.py "$out/second" --collect --workers 3
python tools/check_phone_highlights.py "$out/second" > "$out/second.json"
python tools/check_phone_times.py "$out/third" --regression-v3 --collect --workers 3
python tools/check_phone_times.py "$out/third" --regression-v3 > "$out/third.json"
python tools/check_phone_slider.py "$out/sweep" --collect --workers 3
python tools/check_phone_times.py "$out/sweep" > "$out/times.json"
python tools/check_phone_editor.py "$out/refs" --collect --workers 3
python tools/phone_photo_reference.py "$out/pixels" "$photo" --workers 3
python tools/phone_photo_reference.py "$out/ramp" --only requested --workers 3
```

These are full D1 integrations. Collection can take hours. Repeating
the same command can resume complete records after checking their
metadata. The fixed 1.625/0.250 control at 480 s and 0 EV is identical
across the second, third and fourth draws. The measured ramp for that
control was reused only after exact metadata and weighted-column checks.
The novel recipe and its photo levels use new measurements. Finish the
reference jobs before timing the browser.

## Exercise the standalone HTML

The harness creates a new offline browser per backend. It supplies the
HTML once in memory at `https://offline.invalid/viewer`, blocks service
workers and rejects further requests. The worker test also exercises an
isolated document. Neither path starts a web server.

```sh
node tools/check_phone_worker.cjs "$html"
node tools/check_mobile.cjs "$html" "$out/desktop.json" "$photo" "$out/stock" "$out/uncertain.json"
for api in cpu webgl; do
  python tools/check_mobile_png.py "$photo" "$out/stock/$api.png"
done
node tools/check_mobile.cjs "$html" "$out/desktop.json" "$out/precision/large.png" \
  "$out/stock-high" "$out/uncertain.json"
for api in cpu webgl; do
  python -O tools/check_mobile_png.py "$out/precision/large.png" "$out/stock-high/$api.png"
done
node tools/check_phone_editor.cjs "$html" "$photo" "$out/main"
node tools/check_phone_editor.cjs "$html" "$photo" "$out/scalar" --scalar
node tools/check_phone_editor.cjs "$html" "$photo" "$out/fallback" --rgba8
for input in ramp rgb large; do
  node tools/check_phone_input.cjs "$html" "$out/precision/$input.png" "$out/precision/$input"
done
node tools/bench_phone_editor.cjs "$html" "$photo" "$out/main"
node tools/bench_phone_editor.cjs "$html" "$out/noise.png" "$out/noise" --saves-only
node tools/bench_phone_editor.cjs "$html" "$out/precision/large.png" "$out/large" --saves-only
node tools/bench_phone_slider.cjs "$html" "$photo" "$out/slider"
node tools/bench_phone_editor.cjs "$html" "$out/precision/large.png" "$out/active-high"
python tools/check_phone_editor.py "$out/refs" --viewer "$html" --source "$photo" \
  --browser "$out/main" --pixels "$out/pixels" --ramp "$out/ramp" \
  --scalar "$out/scalar" --fallback "$out/fallback" --noise "$out/noise" \
  --noise-source "$out/noise.png" --precision "$out/precision" --high-saves "$out/large" \
  --high-edits "$out/active-high" --receipt "$out/errors.json" > "$out/results.json"
python tools/check_phone_offsets.py "$html" "$out/refs" "$out/ev" > "$out/offsets.json"
python tools/check_phone_formats.py "$html" "$out/refs" "$out/ramp" \
  "$out/precision/large.png" "$out/formats" --capture > "$out/formats.json"
python tools/check_phone_render.py "$out/refs" "$out/main" > "$out/render.json"
python tools/check_phone_slider.py "$out/sweep" --viewer "$html" --source "$photo" \
  --browser "$out/slider" > "$out/sliders.json"
```

The [format check](../../../tools/check_phone_formats.py) uses the
same RGB16 source, a nearest-eight-bit PNG, lossless WebP and a
quality-95 JPEG. Omit `--capture` to verify the recorded downloads and
preview readbacks in place. It verifies all 16 rasters independently.
The small offset exercise requires an actual download per edit and
paces those requests after a [reproduced missing event](editor-performance.md#download-requests-and-completions).
That waiting time never enters the 12 MP benchmark.

The additional RGB16 editing exercise repeats the main sequence once
on the full 4000 × 3000 synthetic color input. Keep the original
96 × 64 sample enlargement and the save-only runs as separate
controls. Compare every response and draft to the original sequence,
reconstruct the change counts at the new preview levels and check the
final downloads in both groups against the linear ramp. Retain the
same timings and cancellation counts even if a target is missed.

The [exposure-offset test](../../../tools/check_phone_offsets.py)
creates a new RGB16 image and independent zero-area D1 exposures.
Keep its output directory separate. It verifies every lookup entry,
the raw canvas, the browser's own diagnostic RGBA PNG and the editor's
16-bit grayscale download. A second integration uses the native linear
inputs before rounding. The [rounding interval audit](../../../tools/check_phone_render.py)
checks the continuous target on both sides of every input code across
all accepted curves and EV slider positions. This takes several minutes.
The stock verifier regenerates a viewer
from the current checkout to compare the exact script identity.
Use it only with exports from that build.

## Profile the original and current builds

Generate the first HTML from the exact source below. It needs no
calibration run. The profiler rejects a changed original viewer or photo.
The output folder names within `extra` are inputs to the comparison.

```sh
mkdir -p "$out/first"
git archive 54b1f24af3e43d5e827619d3e8116456396bdfae src tools phone \
  docs/research/d1/d1-start-values.json docs/research/d1.5 pyproject.toml | tar -x -C "$out/first"
PYTHONPATH="$out/first/src" python - "$out/first.html" <<'PY'
import sys
from pathlib import Path
from darkroom_atlas.mobile.viewer import write_viewer
write_viewer(Path(sys.argv[1]))
PY
node tools/profile_phone_edits.cjs "$out/first.html" "$photo" "$out/extra/original" --original
node tools/profile_phone_edits.cjs "$html" "$photo" "$out/extra/profile"
node tools/profile_phone_edits.cjs "$html" "$photo" "$out/extra/software" --software-compositor
node tools/bench_phone_editor.cjs "$html" "$photo" "$out/extra/software" --software-compositor
node tools/bench_phone_editor.cjs "$html" "$out/noise.png" "$out/extra/dense" --dense-memory --saves-only
node tools/bench_phone_editor.cjs "$html" "$out/precision/large.png" "$out/extra/dense-high" \
  --dense-memory --saves-only
python tools/check_phone_profile.py "$out/extra" --results "$out/results.json" \
  --browser "$out/main" --noise "$out/noise" --high-saves "$out/large" \
  --source "$photo" > "$out/profile.json"
```

The diagnostic comparison verifies the same warm answers with and without
a redraw. The extra compositor and denser sampling runs must preserve all
applicable revisions, worker checksums and saved bytes. They do not replace
the primary test. File and script SHA-256 values establish exact build and
record consistency. They are unkeyed, so trusted distribution of the
offline HTML is still required.

### Test for host scheduling limits

On a Linux host with CPU accounting in cgroup v2, run this separate
diagnostic with the group otherwise idle. It reads the quota, usage
and throttling counters around all 54 edits, then around the 45
warm repeats with the editor held still. The WebGL run also times
the synchronous error check. This can include a wait for work
previously submitted. The diagnostic leaves the check in place.
The results directory must contain the original, profile, software and
two dense runs above. The Python check requires the same viewer and the
same worker answers as in those runs.

```sh
node tools/profile_phone_edits.cjs "$html" "$photo" "$out/extra/quota" --scheduling
node tools/profile_phone_edits.cjs "$html" "$photo" "$out/extra/quota-soft" \
  --software-compositor --scheduling
python tools/check_phone_profile.py "$out/extra" --scheduling --results "$out/results.json" \
  --browser "$out/main" --noise "$out/noise" --high-saves "$out/large" \
  --source "$photo" > "$out/profile-linux.json"
```

### Reproduce the third build's rejections

The third and fourth builds have identical numerical modules and D1
model identity. Only the admission decision changes. Use the same
checked controls for the comparisons. Run the old tools inside an
archive, outside the active tree, with its own Python path. Both old
runs should report a rejection. The archived CLI exits with status
one on a failed numerical screen. Inspect the JSON before attributing
a nonzero exit to that cause.

```sh
mkdir -p "$out/old"
git archive dfc3c4886e4a0f0389e24c2400a700edc58e6409 src tools phone \
  docs/research/d1/d1-start-values.json docs/research/d1.5 pyproject.toml | tar -x -C "$out/old"
(
  cd "$out/old"
  export PYTHONPATH="$PWD:$PWD/src"
  python - "$out/third" <<'PY' > "$out/joint-v3.json"
import json, sys
from pathlib import Path
from tools.check_phone_editor import check_plan
from tools.check_phone_times import assess
print(json.dumps(assess(Path(sys.argv[1]), check_plan()), indent=2, allow_nan=False))
PY
  status=0
  python tools/check_phone_times.py "$out/sweep" > "$out/times-v3.json" || status=$?
  test "$status" = 1
)
python - "$out" <<'PY'
import json, sys
from pathlib import Path
def read(name):
    return json.loads((Path(sys.argv[1]) / (name + ".json")).read_bytes())
for before, after in (("joint-v3", "third"), ("times-v3", "times")):
    old, new = read(before), read(after)
    assert old["status"] == "rejected" and old["exceptions"]
    assert new["status"] == "passed" and not new["exceptions"]
    for cap in ("primary", "refined"):
        assert old["numerical"][cap] == new["numerical"][cap]
PY
```

Recheck the three slider disagreements in the first archived build
above. Recompute their independent D1 probes with the same seed and
compare the original app's decisions. Each of these selected 720 s
curves disagreed once on clipping.

```sh
(
  cd "$out/first"
  export PYTHONPATH="$PWD:$PWD/src"
  python - "$out" <<'PY' > "$out/first-sweep.json"
import json, sys
from pathlib import Path
from tools.check_phone_editor import MOBILE, check_plan, chosen, controls, references, score

root = Path(sys.argv[1]).resolve()
prior = json.loads((root / "times-v3.json").read_bytes())
assert prior["status"] == "rejected" and prior["exceptions"]
assert check_plan()["solver"] == "0e522a945ca3cc91d29107167358b08bda2ae48f"
pairs = {}
for row in prior["exceptions"]:
    label, index = row["case"].split("-")
    assert label in ("met", "br") and row["seconds"] == 720
    pairs[row["case"]] = [int(index)/200, 0] if label == "met" else [1.625, int(index)/1000]
plan = {"seed": prior["seed"], "metol_kbr_g_per_l": pairs}
folder = root / "first-sweep"
controls(folder, plan, 3)
refs = dict(references(folder, plan))
scores = score(refs, json.loads((MOBILE / "phone.json").read_bytes()))
report = {}
for name in pairs:
    selected = chosen(scores[name, 720])
    report[name] = None if selected is None else {
        key: selected["stats"][key] for key in ("combined_pct", "clip_mismatches")
    }
print(json.dumps(report, indent=2, allow_nan=False))
assert len(report) == 3 and all(r["clip_mismatches"] == 1 for r in report.values())
PY
)
```

## Wider regression selection

Keep the staged data root above. The default pytest selection excludes
slow cases. The two explicit mobile runs above include them. This wider
selection avoids the mixed tables and tests that can restore the normal
data root. Do not unset the root or point it at the reserved records.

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

## Validation record

The cloud validation on 25 December 2026 used the [fourth solver
freeze](https://github.com/ChromiteCr/the_darkroom_atlas/commit/9005325a6e547dd9f5ca67e0040063909d9640fd)
and [final replay tools](https://github.com/ChromiteCr/the_darkroom_atlas/commit/ad00a6892bbcb8270144e7079e80708ac20d4386).
The selected results overlap. Do not add the test counts together.

| Check | Result |
| --- | --- |
| All mobile tests including slow tests | 132 passed, 108.79 s |
| Same tests with NumPy X86_V4 disabled | 132 passed, 112.74 s |
| First wider selection above | 560 passed, 9 deselected, 1 expected failure |
| Second wider selection above | 668 passed, 7 deselected, 3 expected failures |
| Chemistry sanitizer | 16,641 states, largest charge residual 7.95 × 10⁻¹⁶ |
| Strip sanitizer | 25 finite strips, maximum balance residual 3.37 × 10⁻⁹ mol/L µm |
| Runtime check | 127 packaged inputs, all 22 packages compatible |
| Saved standalone against archived captures | 60 binary files identical across paired, scalar and forced 8-bit paths |

The four strict expected failures also occurred on [main](https://github.com/ChromiteCr/the_darkroom_atlas/commit/6d5d9d9e0678f2ee2139779903ca2995ca1f3819).
They concern the lateral bromide prepass, the Siedentopf limit at
D = 0.01, nine-node Gauss–Hermite convergence and the sampled scatter
kernel versus the continuous transfer. See the [baseline selection](editor-offline.md#scope-of-regression-testing).
Keep those limits open.

`ruff check .`, the formatting check over all 37 changed Python
files and `git diff --check` passed. Repository-wide `ruff format
--check .` still flags two historical plans or specifications in
`docs/superpowers`, `tests/calibrate/test_objective.py` and
`tests/test_smoke.py`. These same four files were flagged on main
and were left untouched.

The [synthetic worksheet](../../d1.5-measurement.md) intentionally
failed `atlas assess-mobile docs/d1.5-measurement-example.json` with
exit 1. The highlight comparison at 5% is a failure. A synthetic
worksheet cannot approve a device. The complete repository suite
was deliberately excluded to protect the reserved D1 records.
