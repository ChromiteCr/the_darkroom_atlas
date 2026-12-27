# D-76 contrast in the training data

**Start with the contrast difference between continuous agitation and small-tank inversion.** T-Max 100 has two stock D-76 table entries where the rotary and small-tank processes use exactly the same time and temperature. The model predicts substantially higher contrast in the rotary tube. Tri-X 400 also has a small-tank error, but its size depends on dilution and development time. A correction to the common D-76 activity would affect both films.

The control uses the [D1 start values](d1-start-values.json) and the current calibration profile. The second run adds the [Stage A pH fit](stage-a.md) in memory. Both use the same grain integration rule and training data. Neither run refits the film or development kinetics. This investigation uses five CI(t) curves and 38 cells from development time tables in [D1 §7.6](../../superpowers/specs/2026-11-21-d1-bw-chain-model.md). The ledger uses the registered objective weights and uncertainties. All changes remain in memory.

## Contrast curves at 20 °C

All errors are simulated minus reference contrast index (CI). Each curve has five equally spaced samples across its own time span. RMS and maximum absolute errors use the raw differences. The §8.3 training limits are 0.03 RMS and 0.05 maximum per curve.

| Film and tank | Dilution | Time (min) | Control first → last | Control RMS | Control max | Stage A RMS | Stage A max |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| T-Max small | stock | 6.30–9.10 | −0.0009 → −0.0268 | 0.0123 | 0.0268 | 0.1339 | 0.1689 |
| T-Max small | 1+1 | 9.40–13.30 | +0.0506 → +0.0280 | 0.0482 | 0.0549 | 0.0311 | 0.0542 |
| T-Max large | stock | 7.10–10.30 | +0.0264 → +0.0139 | 0.0286 | 0.0350 | 0.1060 | 0.1338 |
| Tri-X small | stock | 5.42–10.83 | −0.1001 → −0.0756 | 0.0784 | 0.1001 | 0.1926 | 0.2120 |
| Tri-X small | 1+1 | 5.42–18.42 | −0.0964 → +0.0171 | 0.0511 | 0.0964 | 0.1008 | 0.1356 |

The control meets both limits on T-Max stock in small and large tanks. All five diluted T-Max errors are positive. For Tri-X stock all five are negative, and even the closest is low by 0.0582. Tri-X at 1+1 starts almost as low, then crosses the reference late in the series. These patterns separate a persistent stock error from a time-dependent dilution error.

## Contrast at Kodak's tabulated times

Each number under a temperature is a signed control error against 0.56. F-4017 gives this aim for Tri-X. For T-Max the aim is an assumption under §7.2. A dash means the table cell is absent from training. In particular, the small-tank 68 °F observations already enter as CI(t) curves. Identical roll and sheet conditions appear once in the temperature columns. The RMS columns retain all registered cells. Small tanks use 473 mL with inversion. Large tanks use 3,785 mL with a lift cycle.

| Film and tank | Dilution | 65 °F | 68 °F | 70 °F | 72 °F | 75 °F | Control RMS | Stage A RMS |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| T-Max small | stock | +0.0155 | — | −0.0245 | −0.0261 | −0.0394 | 0.0277 | 0.1306 |
| T-Max large | stock | +0.0314 | +0.0398 | +0.0322 | +0.0145 | −0.0156 | 0.0269 | 0.0987 |
| T-Max tray | stock | +0.0567 | +0.0504 | +0.0545 | +0.0522 | +0.0338 | 0.0502 | 0.0718 |
| T-Max rotary | stock | +0.1197 | +0.0999 | +0.1094 | +0.1133 | +0.0698 | 0.1039 | 0.0296 |
| Tri-X small | stock | −0.0793 | — | −0.0737 | −0.0875 | −0.0862 | 0.0819 | 0.1872 |
| Tri-X large | stock | −0.0266 | −0.0377 | −0.0390 | −0.0239 | −0.0337 | 0.0328 | 0.1446 |
| Tri-X large | 1+1 | — | −0.0031 | — | — | — | 0.0031 | 0.0676 |

The limits of 0.03 RMS and 0.05 maximum apply to all table cells pooled by film and developer. In the control, T-Max reaches 0.0682 RMS and 0.1197 maximum. The rotary rows contribute 71.39 of the 89.87 table χ². Tri-X reaches 0.0567 RMS and 0.0875 maximum. Its small-tank errors stay below −0.07 at all four temperatures. The lone diluted large-tank cell gives no information about temperature dependence.

At 65 °F and 450 s the T-Max rotary CI exceeds the small-tank CI by 0.10417. At 75 °F and 255 s the difference is 0.10918. Each exceeds twice the allowed maximum error. Even with a different shared aim at each of those temperatures, both tanks could not meet the 0.05 limit at these predictions.

Across all 28 T-Max cells, the best possible RMS under any single shift of the assumed aim is 0.04779, obtained by centering the signed errors on their mean. The lowest possible maximum absolute error is half the range, 0.07955. These bounds hold the predictions fixed and use different optimizing shifts. They rule out a shared aim error as the sole explanation.

## Effect of the Stage A fit

All 63 D-76 CI predictions in the second run are below their references. Their combined χ² rises from 164.15 to 625.07. The ledger's sole penalized point is a separate Tri-X reciprocity observation at 0.0001 s. Every CI prediction is finite in both runs.

The lower predictions improve rotary RMS from 0.1039 to 0.0296. The T-Max table RMS rises to 0.0825 and the Tri-X table RMS to 0.1579. The equal-time rotary minus small-tank differences remain +0.09146 and +0.09267 at 65 and 75 °F respectively. The Stage A overlay shifts the level of contrast much more than it changes the tank difference. Reassess that difference after refitting development kinetics to the updated chemistry.

## What repeated cells contribute

D1 assigns sheet and roll conditions the same 135 film base for these strips. The T-Max large-tank roll and sheet times agree at all four temperatures outside 20 °C. The rotary roll and sheet times agree at all five temperatures. The nine pairs also match in simulated CI, reference aim, uncertainty and weight. Tri-X has ten distinct table conditions.

A sensitivity calculation keeps one copy per condition and recomputes the off-20 °C class sizes in [the table uncertainty rule](../../../src/darkroom_atlas/validate/reference.py). In each repeated class, half as many cells have twice the weight per cell, so their χ² stays the same. The 20 °C cells each have full weight. All the change in χ² therefore comes from counting the 20 °C rotary condition once. The registered calculation still uses every cell.

| T-Max tables | Cells | Control RMS | Control χ² | Stage A RMS | Stage A χ² |
| --- | ---: | ---: | ---: | ---: | ---: |
| Registered | 28 | 0.0682 | 89.87 | 0.0825 | 105.35 |
| Distinct conditions | 19 | 0.0623 | 66.86 | 0.0874 | 103.80 |

Counting each condition once still leaves the control table RMS over twice the 0.03 limit. The large-tank 68 °F sheet time of 435 s has no roll table counterpart in training. Interpolation of the large-tank CI(t) reference at that time gives 0.57108, or 0.01108 above the assumed sheet aim. The curve starts at 426.006 s with CI 0.56. These observations are close in time and distinct in the calculation.

## Matched strips

At 20 °C the T-Max stock times are 345 s for the tray and 375 s for the rotary tube. D1 assigns them 1,000 mL and 250 mL respectively. We crossed both times and volumes using the control parameters. The same strip and exposure are used in every run. The [agitation schedule](../../../src/darkroom_atlas/develop/schedule.py) treats both tray and rotary as continuously agitated. Small-tank inversion agitates for 5 s every 30 s.

| Model schedule | Volume (mL) | CI at 345 s | CI at 375 s |
| --- | ---: | ---: | ---: |
| Tray | 250 | 0.60914 | 0.65995 |
| Rotary | 250 | 0.60914 | 0.65995 |
| Inversion | 250 | 0.50960 | 0.55420 |
| Tray | 1,000 | 0.61042 | 0.66148 |
| Rotary | 1,000 | 0.61042 | 0.66148 |
| Inversion | 1,000 | 0.51036 | 0.55513 |

At 345 s, decreasing the tray volume to 250 mL changes CI by −0.00127. Switching from tray to rotary at that volume has zero effect. Extending development to 375 s adds 0.05080. The resulting difference between table conditions is +0.04953, matching the training calculation to within 0.000001 CI. Switching from rotary to inversion at 375 s and 250 mL lowers the model CI by 0.10575. This isolates the schedule effect in the 20 °C simulation. The comparisons at 65 and 75 °F include both schedule and volume changes. Physical flow rates remain unknown.

## Next experiment

Vary the two existing liquid boundary-layer thicknesses one at a time in memory. The control starts at 99.958 µm for `transport.delta_agit`, just below its [100 µm upper bound](../../../data/chemistry/kinetics.yaml). Use a one-sided perturbation toward smaller values there. Probe both sides of the 386.52 µm start for `transport.delta_max`. Keep the chemistry and film parameters fixed.

Measure the rotary minus small-tank differences at 65 and 75 °F, then check both films' stock and diluted CI(t) curves, density errors and D-76 MTF tails. The same transport parameters affect all three observables. A smaller rotary discrepancy at the cost of larger Tri-X or MTF errors would identify a trade-off to investigate during the joint training analysis.

## Reproduction

Run from a research checkout with the pre-calibration data. If both training ledgers already exist, only the last command is needed. For a control-only summary, omit `out/updated.json` from that command. Omitting `--match` skips the strip simulations and the reference-curve interpolation.

```sh
mkdir -p out
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
uv run python tools/d1_residuals.py out/control.json --workers 2
uv run python tools/d1_residuals.py out/updated.json --workers 4 \
    --overlay docs/research/d1/stage-a-values.json
uv run python tools/d1_ci_study.py out/control.json out/updated.json \
    --match docs/research/d1/d1-start-values.json
```
