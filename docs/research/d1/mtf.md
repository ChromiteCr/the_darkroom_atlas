# D-76 MTF tail

The Stage A overlay raises MTF by 4.90% across the Tri-X tail and 8.80% across the T-Max tail. The RMS error rises from 6.99 to 7.87 percentage points for Tri-X and from 1.27 to 7.69 for T-Max. Against the 3-point target, Tri-X misses at both starts and T-Max misses after the overlay.

Both ledgers use the D1 calibration profile with six grain classes under Gaussian quadrature and the 135-format training tails from §6.7 at 20 °C, stock D-76 and mean net density 1.0. Tri-X uses daylight and a large tank at 465 s. T-Max uses illuminant A and a small tank at 390 s. The control uses the serialized start. The second run adds the Stage A values only. The data contain five and seven frequencies respectively. The peak bands are excluded. Errors are simulated minus reference MTF in percentage points.

These times come from the Kodak tables. The objective holds them fixed. Independent strips under the MTF illuminants gave contrast indices of 0.522 → 0.411 for Tri-X and 0.584 → 0.467 for T-Max from control to Stage A. The nominal aim is 0.56. The overlay therefore changes the development state substantially before chemistry and film recalibration.

| Film | Cycles/mm | Reference % | Control error | Stage A error | Change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tri-X | 30 | 91.39 | -5.58 | -1.38 | +4.20 |
| Tri-X | 40 | 73.74 | -3.42 | +0.02 | +3.45 |
| Tri-X | 50 | 55.31 | +1.81 | +4.61 | +2.80 |
| Tri-X | 60 | 38.86 | +7.64 | +9.92 | +2.28 |
| Tri-X | 70 | 26.32 | +11.83 | +13.70 | +1.87 |
| T-Max | 50 | 99.82 | +2.71 | +11.73 | +9.02 |
| T-Max | 60 | 92.55 | +1.69 | +9.98 | +8.29 |
| T-Max | 70 | 85.22 | +0.78 | +8.35 | +7.57 |
| T-Max | 80 | 78.11 | +0.04 | +6.91 | +6.88 |
| T-Max | 100 | 64.76 | -0.64 | +5.01 | +5.64 |
| T-Max | 120 | 52.79 | -0.16 | +4.47 | +4.63 |
| T-Max | 150 | 39.29 | +0.34 | +3.83 | +3.49 |

## Time-step sensitivity

Changing only the maximum time step shifted MTF by up to 8.03 percentage points. We repeated the small-signal endpoint pairs at the Stage A mean exposures from the baseline. With H₀ in lux·s, log₁₀ H₀ was −0.51041634 for Tri-X and 0.04497607 for T-Max. Both runs use the independent halation quadrature below.

| Film | Cycles/mm | 3 s cap, % | 1 s cap, % | Change in points |
| --- | ---: | ---: | ---: | ---: |
| Tri-X | 30 | 90.009 | 93.395 | +3.39 |
| Tri-X | 70 | 40.025 | 41.541 | +1.52 |
| T-Max | 50 | 111.548 | 119.583 | +8.03 |
| T-Max | 150 | 43.115 | 46.220 | +3.11 |

The endpoint ratio changes by less than 0.00012 for each film. The amplitude still needs a convergence study. Check finer time steps and the adaptive reference, solving for net density 1.0 at each resolution before drawing conclusions about the absolute MTF. The fixed-exposure check here does not establish which schedule is accurate.

## Halation and modulation

SciPy reached 500 subdivisions in the halation integral only for T-Max at 120 and 150 cycles/mm. Integrating independently with `u = tan(θ)` and 24-point Gauss–Legendre panels changed the transfer by at most 4.74 × 10⁻¹³ at 150 cycles/mm and 8.96 × 10⁻¹⁵ across Tri-X. Raising the subdivision limit to 2000 brought all twelve values within 9 × 10⁻¹⁵ of the panel result. The 12- and 24-point panels agreed within 2 × 10⁻¹⁷ at all twelve frequencies. Both films also passed the zero-frequency check against the total halation fraction to 10⁻¹³.

Replacing the transfer in the Stage A small-signal simulation changed developed MTF by at most 5 × 10⁻¹¹ percentage points. The quadrature warning cannot explain either discrepancy at these inputs.

A separate Tri-X check replaced the column pairs with 32-column periodic strips at modulation 0.4. At 30 and 70 cycles/mm this changed the Stage A prediction by −0.879 and −0.078 percentage points respectively. The high-frequency miss remained +13.63. This test held the calibration grid and time schedule fixed to isolate the measurement method. The full adaptive reference check is still open.

## What to investigate

With lateral diffusion disabled, the largest absolute change between starts falls from 4.20 to 0.093 points for Tri-X and from 9.02 to 0.002 for T-Max. The ratio of the standard response to the response without lateral diffusion is nearly constant across each tail. It increases from 1.256 to 1.320 for Tri-X and from 1.414 to 1.538 for T-Max. Recheck the chemistry and contrast indices before interpreting the new T-Max miss. Its 150-to-50 cycles/mm response ratio is 0.387 at both starts, close to 0.394 measured.

Tri-X has a separate shape discrepancy. Its simulated 70-to-30 cycles/mm ratio is 0.445 at both starts, versus 0.288 measured.

The [scatter model](../../../src/darkroom_atlas/optics/psf.py) gives a 70-to-30 cycles/mm transfer ratio of 0.445 at the Tri-X start. The smallest ratio available to this optical component alone is 0.324, at unit scattered weight and the 5 µm length bound. This follows from `P(f) = 1 − w + w/(1 + (2πaf)²)`, with f in cycles/µm. Adding an unscattered component raises the ratio. With w = 1 the ratio decreases as a grows. Chemistry and the measurement assumptions also affect it. This comparison isolates a possible shape limitation without fitting the optical kernel to developed MTF.

Review the scatter shape through the full development model alongside the [source uncertainty](emulsion-optics.md#24-kodak-mtf-curves-digitised). Kodak used an older Tri-X emulsion (5063), the high-frequency tail depends on plot registration, and mean net density and modulation are assumed. Keep the present conclusion specific to these training inputs.

## Reproduction

From the checkout, use the same pre-calibration data, [start](d1-start-values.json), [Stage A values](stage-a-values.json) and two outputs from [the residual script](../../../tools/d1_residuals.py). The physical runs develop the training tails, repeat them with the independent quadrature, then disable lateral diffusion in memory. They also measure the Tri-X endpoints with finite modulation. Omit both `--physical` and `--step-check` to check only the ledgers and quadrature.

```sh
export OPENBLAS_NUM_THREADS=1
uv run python tools/d1_mtf.py --physical
uv run python tools/d1_mtf.py --overlay docs/research/d1/stage-a-values.json \
    --ledgers out/control.json out/updated.json --physical --step-check
```
