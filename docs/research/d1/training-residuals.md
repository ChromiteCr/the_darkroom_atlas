# D1 training residuals after grain integration and the pH input update

Use the [serialized start](d1-start-values.json) as a reproducible control. The second experiment changes only the eight [Stage A entries](stage-a-values.json), including the fixed amine correction. Neither run optimizes the film or rate constants. The purpose is to separate a change to the training measurements from a change in the parameters.

## What changed

| Run | Observations | Data χ² | pH χ² | Film χ² |
| --- | ---: | ---: | ---: | ---: |
| Historical checkout `8487f4e`, original 5 pH readings | 114 | 651.02 | 16.30 | 634.72 |
| Updated software, same 114 observations | 114 | 658.07 | 16.30 | 641.77 |
| Control including all 11 pH readings | 120 | 691.96 | 50.19 | 641.77 |
| Stage A overlay with all 11 pH readings | 120 | 7087.54 | 20.82 | 7066.73 |

The historical run used the serialized values and the earlier midpoint rule. It differs by 4.42 from the 646.6 recorded in the start file. The original subfit environment and full precision of every intermediate result are unknown. The updated software includes D1.5 changes, so the shift of 7.05 on the common observations cannot be attributed solely to grain integration. The six new pH measurements contribute another 33.90 with the same parameters.

The control has 432 finite predictions. With the pH-only update, the Tri-X 0.0001 s reciprocity row cannot be computed. Its 0.5-stop objective penalty contributes 11.11 to χ². The JSON preserves a null prediction and the index of the penalty. The affected group's RMS stays undefined. The two D-76 density groups alone contribute 5946.85, about 84% of the updated total. Neither the missing prediction nor the increase in the number of anchors explains the loss of agreement.

## Measurements

Each current run covers 120 observations, 432 scalar residuals and 196 effective observations. The [diagnostic](../../../tools/d1_residuals.py) evaluates the union of stages C and D once, with the calibration profile, the original fitting grids and no priors. The table sums the objective's weighted squared residuals. RMS pools unweighted point errors within a row. MTF uses small-signal percentage points, grain uses the delta-method expectation, reciprocity uses stops and density uses optical density. These are fitting diagnostics. The validation report has its own sampling and scoring rules. Stage B spectral shapes, ISO speed, internal checks and reserved observations are outside this calculation.

| Film | Developer | Quantity | Points | Control χ² | Stage A χ² | Control RMS | Stage A RMS |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Tri-X | T-MAX | Density | 120 | 214.10 | 216.20 | 0.0540 | 0.0542 |
| T-Max | D-76 | CI table | 28 | 89.87 | 105.35 | 0.0682 | 0.0825 |
| Tri-X | D-76 | Density | 120 | 70.89 | 4509.73 | 0.0310 | 0.2424 |
| T-Max | D-76 | Grain | 1 | 51.56 | 37.50 | 4.3083 | 3.6743 |
| T-Max | D-76 | Density | 45 | 50.20 | 1437.12 | 0.0421 | 0.2234 |
| All | All | pH | 11 | 50.19 | 20.82 | 0.1980 | 0.1135 |
| Tri-X | D-76 | CI curve | 10 | 42.01 | 226.76 | 0.0662 | 0.1537 |
| Tri-X | D-76 | MTF tail | 5 | 33.14 | 34.63 | 6.9940 | 7.8652 |
| Tri-X | D-76 | CI table | 10 | 21.83 | 197.41 | 0.0567 | 0.1579 |
| Tri-X | HC-110 | CI curve | 5 | 15.76 | 16.37 | 0.0573 | 0.0584 |
| Tri-X | HC-110 | CI table | 9 | 11.37 | 10.79 | 0.0444 | 0.0427 |
| T-Max | D-76 | CI curve | 15 | 10.43 | 95.54 | 0.0331 | 0.1002 |
| Tri-X | XTOL | CI table | 15 | 9.76 | 4.87 | 0.0293 | 0.0381 |
| Tri-X | XTOL | CI curve | 10 | 7.63 | 26.36 | 0.0282 | 0.0524 |
| Tri-X | D-76 | Reciprocity | 6 | 6.13 | 14.94 | 0.1516 | undefined |
| T-Max | D-76 | MTF tail | 7 | 2.83 | 103.61 | 1.2719 | 7.6946 |
| Tri-X | T-MAX | CI table | 4 | 1.86 | 2.04 | 0.0279 | 0.0292 |
| Tri-X | T-MAX | CI curve | 5 | 1.56 | 1.65 | 0.0180 | 0.0186 |
| T-Max | D-76 | Reciprocity | 6 | 0.84 | 25.85 | 0.0562 | 0.3114 |

**Keep the Stage A values experimental.** On D-76 the mean density errors shift to −0.209 D for Tri-X and −0.186 D for T-Max. The control still has a substantial format discrepancy in T-MAX Developer and relatively small errors in its CI curves. Changing one shared developer rate to repair that discrepancy would put the other constraints at risk. Recover the joint D-76 density and contrast response with the pH constraints active, monitor short-exposure reachability and preserve the unexposed-patch check. Compare against this baseline before changing either film's optics.

Compare the [matched Tri-X format differences](trix-formats.md), [T-Max base and curve shape](tmax-density.md), [T-Max density and grain trade-off](tmax-granularity.md) and [numerical profile differences](../../d1.5-reference.md#full-profiles-at-the-saved-starts) separately.

## Reproduction

From the checkout on the pre-calibration data, run the following commands. Each writes a per-observation JSON file and prints the totals and group summaries. Run them sequentially so the simulation pools do not contend for cores.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
uv run python tools/d1_residuals.py out/control.json --workers 2
uv run python tools/d1_residuals.py out/updated.json --overlay docs/research/d1/stage-a-values.json --workers 4
```

For the historical row, run the same control script against `8487f4e` with its data. To compare the common observations, retain the original five pH IDs when summing the current control. Python 3.13.5, NumPy 2.5.5 and SciPy 1.18.1 were used on Linux x86-64. SciPy emitted a subdivision warning in halation integration during MTF evaluation.
