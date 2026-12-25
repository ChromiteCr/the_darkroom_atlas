# Experimental numerical gate v1

This is a numerical screening rule, with no physical confidence claim.
It is specific to the [experimental plan](experiment-v1.json) and the
[finite-tank solver](reduced-strip.md). It only covers the four listed
event times and the same film, chemistry and tank geometry. A film
measurement or a real device qualification requires separate evidence.

## Rule fixed before comparing the separate estimator cases

Use the eight estimator pairs and probe seed 150408. Run the same Wasm
program at both the 5 s primary and 3 s refined caps, in binary64. Keep
the original 36 cm² load. Compare each of the 176 outputs at each time
with independent D1 development and probes. Measure combined error in
unclipped linear luminance. Refuse a build if any calibration result
reaches 1%. Do not consume any post-freeze editor draw at this stage.

For each solved curve, remove each interior positive knot in turn,
interpolate its two neighbours with weighted harmonic PCHIP slopes and
measure the largest resulting absolute relative change in linear
luminance in percent. Add 100 times the largest accepted normalized local
reaction defect times the square root of the accepted step count. Call
this positive dimensionless diagnostic P. It is an indicator of exposure
curvature and time integration difficulty. It is not a proof of an
error bound.

For each cap separately, store the following aggregate quantities across
all estimator pairs and times. Store no calibration curves in the app.

- E is the largest observed combined error in percent.
- R is the largest observed ratio of combined error in percent to P.
- U is the maximum P.
- S is the maximum fraction of local Metol consumed by a source term.

The screening estimate in percent is 1.75 × max(E, R × P). The multiplier
is a fixed engineering margin, without a statistical coverage guarantee.
Accept only if the estimate is strictly below 1%, P ≤ 1.25 U and the
consumption fraction is at most S for the primary run or 1.10 S for the
refined run. A separate hard half-supply limit applies to every step.
Always require valid process identity, finite monotone results and all
conservation and equilibrium checks. For an uncertain primary run,
restart from the original bath at the refined cap. If unresolved, ask
for a matching desktop curve or keep the edit as a draft. Never return
the previous revision or a nearby recipe. Check both caps on the nine
development pairs too, and report the separate editor draws later.

## Measured screening results

The [calibration receipt](wasm-gate-v1.json) stores the individual errors
and indicators in the repository. It is outside the viewer and the wheel.
The [builder](../../../tools/build_phone.py) re-derives the aggregate limits
from it and checks the whole matched build. The separate development cases
do not set those limits.

| Eight estimator pairs × four times | Primary | Refined |
| --- | ---: | ---: |
| E in percent | 0.212585 | 0.462824 |
| R | 1.167199 | 2.767170 |
| U | 0.386088 | 0.381260 |
| S | 0.303048 | 0.183158 |
| 480 s kernel median in ms | 29.07 | 34.82 |
| 480 s kernel p95 in ms | 40.05 | 54.90 |
| 480 s kernel worst in ms | 44.62 | 64.40 |

Times are eight separate, uncached Node 24.22.3 integrations per cap
on one cloud AMD EPYC 9V74 core. They exclude startup, message delivery,
rendering and export. A refinement incurs both costs. The Wasm linear
memory was 458,752 bytes. There are no Wasm host imports.

Both caps on both splits total 136 curves × 176 points. All 23,936
unclipped comparisons were strictly below 1% with zero clip disagreements.
The maximum Wasm to native C density difference was 4.44 × 10⁻¹⁶ D.
The largest error versus D1 across the nine development recipes at the
primary cap was 0.214981%. The refined maximum was 0.465704%. Refining
reduces the per-step consumption but need not reduce the difference from
discretized D1.

All 32 estimator curves passed the primary screen. On the 36 separate
development curves the primary screen accepted 24, the second solve
accepted six, and six were withheld. For the two 1.5 g/L endpoints and
the 1.517 g/L low-KBr case, the 10- and 12-minute results remained drafts.
The highest observed error among accepted development results was
0.358786%. No accepted measurement exceeded its screening estimate.
Every tested 8-minute recipe passed one of the two paths. This small
calibration exercise cannot establish statistical coverage or qualify any
physical observable.

## Offline execution

The application assembles a single HTML file with the measured solver
and an inline script restricted by its SHA-256 CSP hash. The policy
allows the local blob worker and WebAssembly compilation. Network
connections are disabled. The broker checks the packaged model, table,
worker and build identities. The worker verifies the module bytes, rejects
imports and checks every result. A new revision cancels queued work.
A running job checks for interruption between agitation periods. The
main thread checks the ticket, revision, full input key and response
checksum before accepting a result. It never waits on a blocking solver.

Only one selected development time is computed. A completed response may
enter an eight-entry in-memory LRU. The key contains the exact ordered
formula, time and build digest. The [manifest](../../../src/darkroom_atlas/mobile/phone.json)
binds the model, actual optics, latent probabilities, all 36 weights,
temperature, volume, agitation, stop/fix/wash, precision, numerical
settings, scan gradient, interpolation, compiler, kernel, worker and
screening evidence. Explicit zero and removal are equivalent. Adjacent
binary64 concentrations are distinct. Invalid, interrupted and uncertain
results never enter the cache. A failed cache checksum causes a fresh
solve. These unkeyed checks detect mismatches and corruption. Trust the
source of the bundle.

Headless offline Chromium passed an empty-cache run, exact cache hits,
distinct adjacent edits and times, refinement, an unresolved case, invalid
ingredients, rapid replacement, cancellation and restart. The worker
test saw only its synthetic in-memory document. The cloud browser blocked
direct file navigation by administrator policy. No local-file launch or
device performance qualification is inferred from that test.

## Reproduction and provenance

The Wasm program is 151,206 bytes. Its SHA-256 is
`435b07dab8527b6d10eae8e07658cb0393534324504f100afa2a2167853f3711`.
The manifest SHA-256 is
`3680130a7a376437e0d503c61848daa32d8d16a31b4f492f46a7d80b82d26f19`.
The assembly change affected the conservative Python source identity,
so all 25 knots, 16 midpoints and three variants were regenerated from
source, as were all 17 development and estimator references.

Even with a fixed exposure hash, default and X86_V4-disabled NumPy
dispatch gave different native class geometry and latent probabilities.
Their native latent hashes were
`91ee255dec9098769a1b98a21193dd8b3cf84cc6fe9fd80e9e041a1bd7f879c3`
and `9bd966a3407076826d8e538c9519606c07784b469c051037e62e21766186b831`.
The initial native-only recompile correctly failed the matching-build
check. The [fixed film inputs](../../../phone/fixed-film.json) now archive
the actual geometry, constants and 36 × 4 × 6 × 17 unreacted probabilities
of this build as binary64. No response values belong in that file. Replay
requires the complete matching model, exposure hash, generator, dimensions
and checksum. Both dispatch modes reproduced identical Wasm and manifest
bytes after replay. This is a separate control from the Python optical
replay, and neither control aliases two native hashes.

Start with the [locked runtime-only environment](exposure-v2.md). The
viewer and wheel already include the compiled program. Rebuilds need Zig
0.14.1, a native C11 compiler and Node. The browser check additionally
uses Playwright and a local Chromium.

```sh
uv pip install --target out/compiler ziglang==0.14.1
export ATLAS_ZIG="$PWD/out/compiler/ziglang/zig"
python tools/build_phone.py --check
NPY_DISABLE_CPU_FEATURES=X86_V4 python tools/build_phone.py --check
pytest -q -o addopts= tests/mobile
python tools/check_offline_wheel.py
atlas mobile-preview out/check.html
CHROMIUM=/usr/bin/chromium node tools/check_phone_worker.cjs out/check.html
```

To regenerate the numerical evidence from new D1 runs on the shared
inputs, choose a fresh reference directory and run

```sh
python tools/build_phone.py --calibrate out/refs --workers 3 --report out/wasm.json
```

For a deliberate native rebuild, regenerate the entire matched set.
Do this on a branch and inspect all changes. A different native build can
have different hashes and must rerun the comparisons.

```sh
python tools/build_mobile.py --workers 3 --native-exposure
python tools/build_phone.py --native-film --calibrate out/native-refs --workers 3 --report out/native.json
python tools/build_phone.py --check
```

Do not patch a digest, round an exposure to a different input or reuse
a calibration receipt with changed numerical sources. The physical
reference remains unfrozen. Independent film measurements and named
device trials are pending.
