# T-Max 100 granularity and density in D-76

**Thinner grains bring the model closer to Kodak's granularity of 8 but raise
density errors.** At the starting geometry the sampled and expected values
agree within one sampling standard error under both chemistry inputs. The gap
to Kodak is much larger. Check the development condition and the joint
density and granularity response before changing the geometry bounds.

## Training check

Kodak F-4016 (June 2018, p. 8) gives diffuse RMS granularity **8** at net density
1.00 with a 48 µm aperture in D-76 at 20 °C. Kodak omits the development time
and tank. The D1 training condition assumes 390 s in a small tank with stock
developer and 35 mm film. The objective assigns a scale of 0.6 to this datum.
That scale is separate from the sampling error below.

The calibration profile uses six grain classes with `truncated-normal-gauss-v1`.
Both columns start from `docs/research/d1/d1-start-values.json`. The Stage A
column overlays only `docs/research/d1/stage-a-values.json`. Each trial changes
one input from its baseline. The screen leaves the calibration unchanged.

## Results

Each cell gives expected G, sampled G ± one standard error, and density RMSE
in D. The three density curves contribute 15 points each at 360, 450 and 600 s.
The Stage E simulation includes the CI snapshots sharing the strip. Only
density samples enter the RMSE.

| Input changed | Start | With Stage A |
|---|---:|---:|
| Baseline | 12.308, 12.391 ± 0.133, 0.0421 | 11.674, 11.787 ± 0.126, 0.2234 |
| Thickness 0.08 µm | 8.951, 9.025 ± 0.097, 0.1292 | 8.651, 8.732 ± 0.094, 0.2470 |
| Thickness 0.15 µm | 18.286, 18.386 ± 0.197, 0.1182 | 16.769, 16.834 ± 0.180, 0.2857 |
| Aspect ratio 8 | 12.305, 12.393 ± 0.133, 0.0421 | 11.671, 11.786 ± 0.126, 0.2234 |
| Aspect ratio 14.27316 | 18.645, 18.738 ± 0.201, 0.1538 | 17.364, 17.433 ± 0.187, 0.3104 |
| Log spread 0.20 | 12.308, 12.391 ± 0.133, 0.0421 | 11.674, 11.787 ± 0.126, 0.2234 |
| Log spread 0.70 † | 24.656, 24.430 ± 0.262, 0.2371 | 21.392, 21.374 ± 0.229, 0.3897 |

† At log spread 0.70 the sampled values are biased. The model clips 1.99% and
0.83% of pixels respectively, above its 0.1% warning threshold. The other
12 patches all reach the target density and agree with their expected G
within one standard error for this seed.

The baseline has thickness 0.105092 µm, aspect ratio 8.00311 and log spread
0.200000002. The median diameter is aspect ratio times thickness. The high
aspect ratio stops at 14.27316 to keep that diameter at 1.5 µm, inside the
model's penalty limits. The other endpoints use the registered bounds.
At fixed aspect ratio and spread, volume scales as thickness cubed. Holding
silver coverage fixed, 0.08 µm therefore gives 2.27 times as many grains per
area as the baseline and moves the median diameter from 0.841 to 0.640 µm.

At 0.08 µm the granularity term ((expected G − 8) / 0.6)² falls from 51.6 to 2.5 at the
start and from 37.5 to 1.2 with Stage A. The corresponding weighted sums of
squared density residuals rise from 50.2 to 480.7 and from 1,437.1 to 1,756.5.
These are two terms of the objective. A joint fit could move other parameters.

## Reproduction

Run from the repository root with the project environment active.

```sh
OPENBLAS_NUM_THREADS=1 python tools/tmax_granularity.py --workers 2 > tmax_granularity.csv
```

`rms_granularity` solves the exposure for each case. Its delta-method expectation
feeds the calibration objective. The sampled readout uses a 3.2 mm
square simulated patch at 4 µm pitch and reports 1,000 times the standard
deviation of aperture density. The 4,356 non-overlapping apertures give an
approximate standard error of sampled G divided by √(2 × 4,355). All cases
reuse seed 0, so their sampling errors can be correlated. The [recorded CSV](tmax_granularity.csv) includes
actual net densities, the aperture-bias estimate, pixel truncation, warnings,
individual curve errors and Σ weight × (density residual / σ)².
