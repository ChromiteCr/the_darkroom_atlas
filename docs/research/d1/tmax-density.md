# T-Max 100 in D-76, base density and curve shape

**The starting base is already too dense for the fog check.** The 135-format [processed base](../../../src/darkroom_atlas/data/models.py) adds 0.148821 D of clear film from the [D1 starts](d1-start-values.json) to 0.10 D of [grey dye](../../../data/films/kodak/t-max-100.yaml). This puts the floor at 0.248821 D before any developed silver. The [six-minute reference](../../../data/reference/kodak/t-max-100/char-d76-06min.csv) begins at 0.2085 D. Under §8.3 the unexposed patch must stay at or below 0.2285 D. Even with zero fog from development, the base alone misses by 0.020321 D. At the current grey density, the clear density has to be at most 0.1285 D to allow that limit.

The simulated zero patch is 0.24983 D at six minutes. Its excess over the reference left endpoint is 0.04133 D. The seven-and-a-half and ten-minute excesses are 0.03674 and 0.02725 D. The [Stage A overlay](stage-a.md) changes these by less than 0.00002 D. Lowering the chemical fog rate alone cannot satisfy the three limits.

## What a density offset could achieve

For an error vector e, adding any constant c gives mean square error `variance(e) + (mean(e) + c)²`. The smallest possible RMS is the population standard deviation. The smallest maximum absolute error is half the range. These are generous lower bounds because they allow separate shifts for each curve and each statistic. They apply to an additive readout correction, without changing the optical exposure, emulsion or chemistry.

| Minutes | Points | Mean error | RMS | Lowest possible RMS | Lowest possible maximum | Base ceiling from left endpoint |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 100 | +0.02232 | 0.02533 | 0.01197 | 0.01738 | 0.2285 |
| 7.5 | 105 | −0.03442 | 0.04312 | 0.02598 | 0.04787 | 0.2331 |
| 10 | 64 | −0.02418 | 0.05271 | 0.04684 | 0.08741 | 0.2426 |

At ten minutes, both lower bounds exceed the provisional limits of 0.03 D RMS and 0.08 D maximum. Decreasing the density to meet the fog constraint would move the seven-and-a-half-minute and ten-minute mean errors further from zero. In contrast, the series speed point error is 0.0293 log H, inside 0.05. The next fit should check the unexposed patch explicitly alongside the time dependence and shape of the high-exposure response.

Updating only Stage A increases the three RMS errors to 0.1598, 0.2360 and 0.2385 D. Even the three independent lower bounds rise to 0.0887, 0.1105 and 0.1188 D. The model needs a joint check of the rates and chemistry. This calculation leaves the physical parameters untouched.

## Reproduction

The inputs are the corrected training density CSVs for the 35 mm D-76 series at 20 °C. Use a fresh output directory per parameter set. The combined file below comes from the [Tri-X comparison](trix-formats.md#reproduction), which merges the same two parameter files for both films.

```sh
for start in docs/research/d1/d1-start-values.json out/format-a/combined-start.json
do
  dest="out/tmax-$(basename "$start" .json)"
  uv run --group report atlas validate kodak/t-max-100 --pair d-76 --only char- --start "$start" -o "$dest"
  uv run python tools/d1_tmax_density.py "$dest" --start "$start"
done
```
