# Reciprocity on the twelve training rows

Both films remain within the provisional one-third-stop limit at the [saved start](d1-start-values.json). Changing just the [Stage A parameters](stage-a.md) makes the 1/10,000 s row fail on both films. For Tri-X the simulation can no longer reach one of the two density criteria. For T-Max the required correction increases to 1.079 stops against a reference of 0.3333.

## Short-exposure check

The objective uses the mean exposure shift in stops for net densities 0.10 and 0.80 relative to 1/100 s. The development changes paired with Kodak’s exposure corrections are included. For Tri-X at 1/10,000 s the development time is 405 × 1.15 = 465.75 s. For T-Max it is 390 s.

| Film and input | Maximum net density on the standard wedge | On the extended wedge |
| --- | ---: | ---: |
| Tri-X, control | 0.92843 | — |
| Tri-X, Stage A | 0.71054 | 0.71087 |
| T-Max, control | 1.07094 | — |
| T-Max, Stage A | 0.85205 | — |

The standard wedge runs from log H −4 to +1.1 in 0.15 increments. For the missing Tri-X crossing, the diagnostic also tried the long wedge through +3.05. The sampled maximum occurs at +2.30. Even there the curve is 0.089 D short of 0.80. The reported training prediction stays undefined. The objective charges the prescribed penalty of (0.5/0.15)² = 11.11. The finite lower-density result cannot stand in for both criteria.

## Errors by exposure

Errors are simulation minus reference, in stops. The last column changes only the number of Gauss–Hermite nodes used for the latent lifetime distribution, from 9 to 41 at the T-Max control parameters. Grain integration remains fixed at six Gaussian classes.

| Film | Exposure (s) | Reference | Control error | Stage A error | T-Max change, 41 minus 9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tri-X | 0.0001 | 0.5 | −0.1344 | undefined | — |
| Tri-X | 0.001 | 0 | −0.3063 | −0.2649 | — |
| Tri-X | 0.01 | 0 | 0 | 0 | — |
| Tri-X | 0.1 | 0 | +0.1467 | +0.1158 | — |
| Tri-X | 1 | 1 | −0.0596 | −0.0477 | — |
| Tri-X | 10 | 2 | −0.0303 | +0.0194 | — |
| T-Max | 0.0001 | 0.3333 | −0.0154 | +0.7455 | −0.0015 |
| T-Max | 0.001 | 0 | +0.0000 | +0.0393 | −0.0023 |
| T-Max | 0.01 | 0 | 0 | 0 | 0 |
| T-Max | 0.1 | 0 | +0.0831 | +0.0602 | −0.0055 |
| T-Max | 1 | 0.3333 | −0.0874 | −0.1363 | +0.0042 |
| T-Max | 10 | 0.5 | +0.0644 | −0.0465 | −0.0061 |

The maximum lifetime-quadrature shift is 0.00611 stops at 10 s. That check covers the broad log-lifetime spread of 3.83 for T-Max at this starting point. It gives no general convergence guarantee for other parameter values. Recheck the shortest exposures as the D-76 development rate recovers during the joint fit. Keep the failed row visible and the existing density criteria intact.

## Reproduction

Generate the two [training residual files](training-residuals.md#reproduction) first. The optional `--shortest` repeats the wedge check. The optional `--nodes 41` repeats the T-Max lifetime study, including the 1/100 s reference at the same order.

```sh
OPENBLAS_NUM_THREADS=1 uv run python tools/d1_reciprocity.py out/control.json out/updated.json --shortest --nodes 41
```
