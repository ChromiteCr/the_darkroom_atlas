# Tri-X 400 density by format

The largest discrepancy is at high exposure. On the [35 mm](../../../data/reference/kodak/tri-x-400/char-35mm-tmax-dev-11min.csv) and [120](../../../data/reference/kodak/tri-x-400/char-120-tmax-dev-11min.csv) curves in T-MAX Developer at 11 minutes, the last common point is log H = +0.35. Kodak gives 3.0215 and 3.0548 D respectively. The simulation puts 35 mm **0.1722 D above** 120 at the [training starts](d1-start-values.json). Kodak puts it **0.0333 D below**. Their difference of 0.2055 D exceeds even two opposite errors at the 0.08 D per-curve limit. Any correction identical for the two formats at that point cancels in their difference.

## Matched exposures

For each development time, take the overlap of the two reported exposure ranges. Each starts at its own reference left-end density plus 0.10 D. Interpolate both CSV curves with PCHIP on 101 equally spaced log H points including the two endpoints. All gaps below are 35 mm minus 120. Mean gap error is the simulated gap minus the reference gap, averaged over those points. This diagnostic gives equal weight to the four times per developer. The report scores each source curve separately on its original grid.

Both runs use the Gaussian grain integration and calibration profile. The second adds only the [Stage A pH coefficients and ingredient amounts](stage-a.md) to the saved starting values. All film and development rate parameters are held fixed.

| Developer | Minutes | Mean reference gap | Mean error at start | Mean error after Stage A | Reference gap at high end | Simulated gap at high end, start |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| D-76 | 6 | +0.1751 | −0.0051 | −0.0071 | +0.1585 | +0.1701 |
| D-76 | 8 | +0.1608 | +0.0117 | +0.0093 | +0.1425 | +0.1716 |
| D-76 | 10 | +0.1752 | −0.0006 | −0.0032 | +0.1489 | +0.1721 |
| D-76 | 12 | +0.1907 | −0.0145 | −0.0170 | +0.1267 | +0.1717 |
| T-MAX | 6 | +0.1064 | +0.0654 | +0.0653 | +0.0436 | +0.1712 |
| T-MAX | 7 | +0.0990 | +0.0742 | +0.0742 | +0.0182 | +0.1721 |
| T-MAX | 9 | +0.0851 | +0.0903 | +0.0903 | −0.0151 | +0.1730 |
| T-MAX | 11 | +0.0904 | +0.0866 | +0.0866 | −0.0333 | +0.1722 |

The T-MAX mean gap error changes from +0.07911 D to +0.07908 D. The D-76 mean changes from −0.00213 D to −0.00449 D. A constant shift of −0.07911 D on 35 mm at the saved starts would leave 0.03660 D RMS in the T-MAX gap and introduce −0.08124 D mean error in the D-76 gap. A single base-density offset cannot reconcile these curves.

Absolute D-76 density responds strongly to the pH fit even though the format gap is stable. The eight D-76 curve RMS errors rise from 0.0093–0.0458 D to 0.1910–0.2832 D. The pH coefficients and the rate constants have to be evaluated together before any write-back.

## Individual curves

For the control run the per-curve density RMS errors are below. The provisional training threshold is 0.03 D. The last column is the magnitude of the speed point error across each development series, in log H, with a limit of 0.05.

| Developer and format | 6 min | 8 or 7 min | 10 or 9 min | 12 or 11 min | Speed error |
| --- | ---: | ---: | ---: | ---: | ---: |
| D-76 35 mm | 0.0458 | 0.0205 | 0.0261 | 0.0336 | 0.0358 |
| D-76 120 | 0.0359 | 0.0093 | 0.0281 | 0.0247 | 0.0638 |
| T-MAX 35 mm | 0.0229 | 0.0431 | 0.0617 | 0.0361 | 0.0339 |
| T-MAX 120 | 0.0470 | 0.0346 | 0.0442 | 0.0763 | 0.0265 |

The [film data](../../../data/films/kodak/tri-x-400.yaml) assume different base and backing densities. The F-4017 T-MAX figures specify small-tank agitation, 20 °C and time. They leave dilution, illuminant and exposure duration unstated. The simulation assumes 1+4, ISO daylight and 0.02 s. The D-76 series uses a large tank, so the control also changes agitation. The evidence does not distinguish a format-dependent exposure effect from differences in development or source conditions. A useful next measurement is a paired 35 mm and 120 wedge with the same light, verified dilution, agitation and densitometer, including an unexposed patch. Keep the shared base and rate parameters unchanged pending that check.

## Reproduction

From the checkout with the report dependencies installed, generate both sets of training CSVs. Omit `--generate` and `--overlay` to reread the CSVs. Use separate directories for each setting.

```sh
uv run --group report python tools/d1_formats.py out/format-control --generate
uv run --group report python tools/d1_formats.py out/format-a --generate --overlay docs/research/d1/stage-a-values.json
```
