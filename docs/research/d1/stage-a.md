# Stage A developer pH calibration

The [D1 model](../../superpowers/specs/2026-11-21-d1-bw-chain-model.md) uses developer pH to constrain chemical activity corrections and three uncertain ingredient amounts. This training check covers eleven pH measurements. It leaves the packaged kinetic constants and developer concentrations unchanged.

## Formulas and weights

The [published D-76 file](../../../data/developers/d-76-published.yaml) gives Carlton and Crabtree's standard formula and five changes to individual stock concentrations. The historical readings share one colorimetric offset and each has σ = 0.10. The temperature was unspecified. We assumed 25 °C.

The [XTOL patent formula](../../../data/developers/xtol.yaml) includes a separate batch for Part A. Its four ingredient masses are divided by 0.85 L with no Part B ingredients. The measurement is 10.19 ± 0.05. We assumed 25 °C and used σ = 0.30 in the objective because the DTPA form is uncertain. The calculation retains the Dimezone S acid step, unlike the simplified example in D1 §12.4. The final XTOL stock has its own pH measurement and σ = 0.05.

The calibration uses each bath's full file hash. A formula ID distinguishes measurements with the same dilution. The same pH observations enter the chemistry stage. A developer edited from either bath starts with no pH evidence.

## Exploratory fit

We compared two fits starting from [D1 training values](d1-start-values.json) on Linux x86-64 with Python 3.13.5. Each used one start, at most 10 robust and 20 linear evaluations and the original bounds and priors. Both converged with zero penalized residuals. Rank uses the weighted data Jacobian at the solution. The data χ² excludes prior terms.

| Amine activity correction | Free parameters | Rank | Data χ² | Including priors |
| --- | ---: | ---: | ---: | ---: |
| Free, fitted value −0.06101 kg/mol | 8 | 7 | 20.476 | 24.190 |
| Fixed at zero | 7 | 7 | 20.817 | 24.365 |

The data cannot separate the amine correction from the sulfur dioxide and potassium hydroxide amounts. The free fit flagged all three as loose. Stage A now holds that correction at zero following §7.5. Existing warm starts still load all eight registered values for exact replay. The default Stage A fit replaces the amine value with zero, records it as an assumption and carries it into subsequent stages. Stage F analyzes the seven free parameters.

| Solution | Reference pH | Fixed-amine fit |
| --- | ---: | ---: |
| Packaged D-76 | 8.50 | 8.353 |
| Published D-76 | 8.50 | 8.496 |
| No borax | 8.10 | 8.186 |
| Borax 6 g/L | 8.90 | 8.871 |
| Borax 20 g/L | 9.20 | 9.140 |
| Metol sulfate 4 g/L | 8.10 | 8.114 |
| No hydroquinone | 8.60 | 8.593 |
| HC-110 A, pre-2019 | 8.90 | 8.900 |
| T-MAX Developer 1+4 | 8.37 | 8.461 |
| XTOL stock | 8.20 | 8.330 |
| XTOL Part A | 10.19 | 10.478 |

The [exploratory Stage A values](stage-a-values.json) include all eight entries for replay. Overlay them on the D1 start file when comparing the two parameter sets.

The six published D-76 predictions include the shared offset of −0.05862. The pH change from 0 to 20 g/L borax increased from 0.407 at the starting values to 0.954, against 1.10 measured. The offset cancels in this comparison.

Both fits reached the lower bound of 0 g/L boric oxide in packaged D-76 and the upper bound of 89.5 g/L sulfur dioxide in T-MAX concentrate. Packaged D-76 and XTOL stock still miss their targets by −2.94σ and +2.60σ. The borate and organic activity corrections remain prior dominated under §7.5. Review those residuals and formula assumptions before the full fit. The experiment provides no film validation.

## Reproduction

Run from the checkout with the pre-calibration data. This calculation uses the training view and writes no files.

```sh
OPENBLAS_NUM_THREADS=1 uv run python - <<'PY'
import numpy as np
from darkroom_atlas.calibrate.fit import fit_stage, load_start_values, start_library
from darkroom_atlas.calibrate.objective import Objective, stage_observations
from darkroom_atlas.calibrate.parameters import parameter_specs
from darkroom_atlas.data import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.reference import training_observations
from darkroom_atlas.validate.splits import TrainingLibrary

training = TrainingLibrary(Library())
ctx = RunContext(library=training, profile="calibration")
base = start_library(training, load_start_values("docs/research/d1/d1-start-values.json"))
obs = stage_observations(training_observations(training), "A")
for parameters in (None, [s.name for s in parameter_specs(base, "A")]):
    fit = fit_stage("A", base, ctx, starts=1, observations=obs, parameters=parameters)
    print(fit.record, fit.values, np.linalg.matrix_rank(fit.jacobian))
    result = Objective(fit.specs, obs, fit.library, ctx).evaluate(fit.theta)
    for row, prediction in zip(obs, result.simulated, strict=True):
        print(row.item_id, row.y[0], prediction[0])
PY
```
