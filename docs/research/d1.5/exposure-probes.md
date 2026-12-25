# Exposure interpolation for the D1.5 phone solver

The [next milestone](../../d1.5-phone-solver.md) needs a numerical reference for formulas outside the editor's two ingredient axes. This development experiment isolates the cost of reusing the wrong recipe and the error from estimating density between exposures. Both comparisons use the D1 starting values. No physical measurements or D1 release holdouts enter this calculation.

## Reference conditions

The run used commit `1f328d97545951914cd27368fcfef7cc31fb6f8d` on Linux x86-64, Python 3.13.5, NumPy 2.5.5 and SciPy 1.18.1. The strip solver uses double precision and deterministic exposures. The [process and bath](../../d1.5-response.md) use a 3.785 L large tank, 36 cm² of film, 20 °C and the D1 calibration schedule. The unexposed patch contributes to depletion.

| Artifact | SHA-256 |
| --- | --- |
| [Starting values](../d1/d1-start-values.json) | `faf8398f981438056368fc6fc476cdf03681820d96020b4df16dca00724dccaa` |
| [Bundled table](../../../src/darkroom_atlas/mobile/trix.json) | `99ee33fd2ab1e5cd7cbccef527293597d0ca353a790b64ce15cb7a40d25b6ae2` |
| Edited response, [canonical strip digest](../../../src/darkroom_atlas/mobile/integrity.py) | `2e631d8984b260ece07a760aa705de137d8a0d5c636822f60f25f05c06ee3eba` |

## What changes when one ingredient is wrong

The target contains 1.625 g/L Metol sulfate, zero hydroquinone and 0.250 g/L potassium bromide. All other D-76 stock amounts stay fixed. Three uncached strip calls took 5.83 s, 5.22 s and 6.97 s on the host for all four development times after solver setup. These individual timings exclude the viewer, photo and file write. Record the distribution on physical phones before drawing any performance conclusion.

Use the target as the denominator. For each corresponding scan density, the [fixed positive scan](../../../src/darkroom_atlas/readout/scan.py) gives relative error in percent as `100 × |10^((D_estimate − D_target) / 0.56) − 1|`. Compare linear Y before clipping and display encoding. Both scans use the same film base. The table shows eight-minute maxima and counts across the 36 original samples.

| Alternative with no hydroquinone | Full strip | Samples at or above 5% | Samples within the 0 EV input range, maximum |
| --- | ---: | ---: | ---: |
| 2 g/L Metol sulfate, no KBr | 34.6674% | 23 | 19.3292% |
| 2 g/L Metol sulfate, 250 mg/L KBr | 21.7738% | 18 | 8.2441% |
| 1.625 g/L Metol sulfate, no KBr | 12.2345% | 21 | 10.1478% |

The first alternative is the editor's removal preset. Its fresh solution matches the bundled curve. The editor currently refuses to substitute that preset for the target. The differences describe what a substitution would do. They do not measure current preview errors. The [input mapping](../../../src/darkroom_atlas/mobile/tone.js) bounds exposure at zero EV by `(10 / 400) / 0.18` lux seconds. The corresponding values at +3 EV are eight times as large. These range tests describe continuous input exposure, before luminance quantization.

## What changes between exposure samples

The experiment adds quarter, half and three-quarter points to each of the 34 log-exposure intervals, plus three points in linear exposure between fog and the first positive sample. Thus each of two formulas at four development times contributes 105 comparisons. The two methods use linear exposure below the first positive sample. Above it they interpolate scan density against log exposure. PCHIP is SciPy's shape-preserving piecewise cubic Hermite interpolator.

**Control the load.** The [standard strip path](../../../src/darkroom_atlas/validate/sensitometer.py) defaults to one square centimeter per column. Passing the larger array to that path would change depletion. The experiment uses [coupled columns](../../../src/darkroom_atlas/develop/prepass.py) with weight 1/36 on each original column and zero on every added probe. The probes see the same time-varying bath but cannot change it. Both sets undergo stop, fixation and washing. The script checks the 36 original densities at each time to within 10⁻¹⁰ D. A reduced set of columns must preserve both total load and its distribution, or quantify the error from changing them.

| Formula | Minutes | Linear maximum | PCHIP maximum | Linear maximum through +3 EV | PCHIP maximum through +3 EV |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stock | 6 | 0.48287% | 0.12443% | 0.48287% | 0.02872% |
| Stock | 8 | 0.70178% | 0.12855% | 0.70178% | 0.04450% |
| Stock | 10 | 0.91507% | 0.11752% | 0.91507% | 0.06206% |
| Stock | 12 | 1.11803% | 0.09750% | 1.11803% | 0.08038% |
| Edited | 6 | 0.18858% | 0.04914% | 0.14238% | 0.00814% |
| Edited | 8 | 0.24543% | 0.05471% | 0.23133% | 0.01348% |
| Edited | 10 | 0.33053% | 0.05653% | 0.33053% | 0.01960% |
| Edited | 12 | 0.43605% | 0.05584% | 0.43605% | 0.02628% |

At 12 minutes with stock D-76, three linear estimates reached or exceeded 1%. The largest error occurred at log₁₀ H = −2.725, within the input exposure range. No PCHIP probe reached 1%. These maxima cover the sampled points only. This calculation omits 16-bit input quantization, output transfer, spatial chemistry, grain, platform precision and device display. The 0.0441% reported in the [earlier experiment](../../d1.5-response.md) is a separate recipe-axis measurement. Retest all approximations together at independent locations.

## Sequence of feature reviews

1. **Exposure tests and interpolation, E03 to E05.** Preserve these cases as regressions. Before selecting the interpolation method, repeat on the 25 knots, 16 recipe midpoints, three variants and new off-grid edits. Include intermediate exposures chosen independently of the quarter points. Check monotonicity, fog, speed, slope, extrema and clipped regions. Include changes in response format or interpolation mode in the cache and exported record.
2. **Local chemistry and reduction, C04 and D01 to D05.** Profile the full strip first. Compare a double-precision local implementation with the host on pH, species totals, active reactions, silver, bath flux and density. Check the zero-bromide boundary and keep hydroquinone absent. Reject missing rate laws and invalid states. Vary time steps, depth resolution, grain classes and quadrature individually before combining reductions. For the proposed 1% luminance allowance, a conservative density screen is `|ΔD| < 0.56 × log10(1.01)`, about 0.00242 D. Score linear luminance directly for the decision.
3. **Uncached editor path, D08 to D09 and E04 to E09.** Test a local worker with network access disabled, including the offline content security policy. Compare coarse and refined outputs at independent exposures, using pilot cases to calibrate the error estimate. Where it cannot bound error, refine or keep the draft. Require the complete formula, load, exposure geometry, timing, data, solver, precision and interpolation version to match before reuse. Test reordered edits, interrupted calculations, background resume and export during a new edit. Report new solves separately from cache hits.
4. **Independent qualification, A to B and F to H.** Freeze the physical protocol and reserve samples before fitting. Resolve the [reference](../../d1.5-reference.md) and [image tests](../../d1.5-image-profile.md), then repeat on calibrated parameters. A 1,100-pixel preview across 36 mm samples at most 15.3 cycles/mm by Nyquist. For 20, 30 and 50 cycles/mm, test registered full-resolution crops at a pitch below 10 µm or leave the metric unresolved. For each named phone, record median, 95th percentile and worst latency from input to presentation, distinct frames, memory, heat and full save times. A download request alone does not confirm the write. Keep all experimental outputs outside [verified coverage](../../d1.5-measurement.md).

## Reproduction

Use a checkout of the reference revision with the repository lockfile. After `uv sync --locked`, run this Python block from the root with `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. The script uses internal interfaces tied to that revision. The artifact digests identify that reference run; they are not cross-platform numerical tolerances. In particular, the exposure hash includes the exact floating-point bytes and can differ between hosts even with the same source and lockfile. Stop for any other metadata mismatch. If only the exposure hash differs, print both identities and calculate fresh controls locally. Compare the stock and removal-preset densities with the bundled table to within 10⁻¹⁰ D before accepting the numerical comparison. Compare the reported errors with the tables above to their stated precision. This is a research-only reproduction path: no digest is rewritten, and a response from a different exposure identity is not compatible with the existing viewer. For imports, regenerate the [table](../../d1.5-response.md) and [viewer](../../d1.5-preview.md) together on the same solver environment; do not relax integrity checks.

An independent run on Linux x86-64 (AMD EPYC 7763, the same pinned Python/NumPy/SciPy versions) produced exposure hash `f1c08184dda5b589b7e4b89006f5258cab6ac8116261fe8c85c80f806f6351d6` and edited strip digest `f60524d9aa69a7f75bab70d3ba4d1283e40eecdeca12abfb50fae1cf77544657`. The maximum stock density difference from the bundled table was 8.88 × 10⁻¹⁶ D; the removal preset and both probe controls passed the 10⁻¹⁰ D check. All published substitution and interpolation results reproduced to their stated precision. This confirms the numerical comparisons, not bitwise identity, physical accuracy or phone performance.

```python
import json
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.chemistry.editor import IngredientEdit
from darkroom_atlas.data.library import Library
from darkroom_atlas.develop.ensemble import Members
from darkroom_atlas.develop.prepass import coupled_columns
from darkroom_atlas.develop.step import _conditions
from darkroom_atlas.mobile.response import CONDITION, TIMES, StripSolver, _Edited
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.readout.densitometer import density_frame
from darkroom_atlas.readout.products import scan_product
from darkroom_atlas.readout.scan import SCAN_G_REF
from darkroom_atlas.validate import sensitometer as sen

solver = StripSolver(Library(), Path("docs/research/d1/d1-start-values.json"))
table = json.loads(Path("src/darkroom_atlas/mobile/trix.json").read_text())
metadata = solver.metadata()
mismatched = {k for k, v in metadata.items() if table[k] != v}
assert mismatched <= {"exposureHash"}, mismatched
print("Reference exposure hash:", table["exposureHash"])
print("Local exposure hash:", metadata["exposureHash"])
edits = [
    IngredientEdit(species="hydroquinone", amount=0),
    IngredientEdit(species="metol-sulfate", amount=1.625),
    IngredientEdit(species="potassium-bromide", amount=0.25),
]


def percent(estimate, reference):
    return 100 * np.abs(10 ** ((estimate - reference) / SCAN_G_REF) - 1)


start = perf_counter()
trial = solver.response(edits)
print("Uncached four-time strip, seconds", perf_counter() - start)
print("Trial digest", trial["integrity"]["sha256"])
target = np.array(trial["curves"])
for slug, met, kbr in [("preset", 2, 0), ("omit bromide", 1.625, 0), ("keep Metol", 2, 0.25)]:
    changes = [
        edits[0],
        IngredientEdit(species="metol-sulfate", amount=met),
        IngredientEdit(species="potassium-bromide", amount=kbr),
    ]
    other = np.array(solver.response(changes)["curves"])
    if slug == "preset":
        np.testing.assert_allclose(other, table["variants"]["off"]["curves"], rtol=0, atol=1e-10)
    err = percent(other[1], target[1])
    at_zero = np.r_[True, solver.log_h <= np.log10((10 / 400) / 0.18)]
    print(
        slug,
        "8 min max %",
        err.max(),
        "count >=5%",
        (err >= 5).sum(),
        "0 EV max %",
        err[at_zero].max(),
    )


def probe(name, changes, control):
    bath = solver.editor.prepare(changes, volume_l=3.785).bath
    library = _Edited(solver.library, bath)
    ctx = RunContext(library, profile="calibration", workers=1)
    step = sen._develop_step(replace(CONDITION, developer=bath.id), TIMES[-1], 36)
    c = _conditions(
        solver.film.material,
        "135",
        CONDITION.exposure_time_s,
        ctx.profile,
        step,
        bath,
        library,
        TIMES,
    )
    x = solver.log_h
    fractions = np.array([0.25, 0.5, 0.75])
    low = x[0] + np.log10(fractions)
    interior = (x[:-1, None] + np.diff(x)[:, None] * fractions).ravel()
    probes = np.r_[low, interior]
    light = sen.photons_per_lux_s(CONDITION.illuminant, ctx.grid)
    v, s = sen._column_exposures(solver.film, light, probes, zero=False)
    members = Members(np.vstack([solver.ev, v]), np.vstack([solver.es, s]), "columns")
    weights = np.r_[np.ones(36) / 36, np.zeros(probes.size)]
    run = coupled_columns(
        c.film, c.solution, c.kin, c.schedule, members, weights, c.tank, False, method=c.method
    )
    for j, t in enumerate(TIMES):
        snap = run if t == TIMES[-1] else run.snapshots[t]
        state = sen._post(sen._state(solver.film, snap, ctx), ctx)
        d = density_frame(state, scan_product(state.grid))[0][0]
        np.testing.assert_allclose(np.r_[d[35], d[:35]], control[j], rtol=0, atol=1e-10)
        near_zero = d[35] + fractions * (d[0] - d[35])
        for method, estimate in [
            ("linear", np.interp(interior, x, d[:35])),
            ("PCHIP", PchipInterpolator(x, d[:35])(interior)),
        ]:
            err = percent(np.r_[near_zero, estimate], d[36:])
            reachable = probes <= np.log10((10 / 400) * 2**3 / 0.18)
            print(
                name,
                t // 60,
                method,
                "max %",
                err.max(),
                "at log H",
                probes[err.argmax()],
                "count >=1%",
                (err >= 1).sum(),
                "reachable max %",
                err[reachable].max(),
            )


stock = np.array(solver.response([])["curves"])
print("Stock max density diff", np.max(np.abs(stock - table["grid"][2][2])))
np.testing.assert_allclose(stock, table["grid"][2][2], rtol=0, atol=1e-10)
probe("Stock", [], stock)
probe("Trial", edits, target)
```
