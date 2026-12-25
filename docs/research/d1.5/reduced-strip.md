# Experimental local strip

## Numerical decision

Use all 36 weighted columns, four emulsion cells, the overcoat, six liquid
cells, six grain classes, nine quadrature nodes, 17 latent bins, binary64,
a 5 s step cap and a 2 × 10⁻⁵ local curvature threshold. This is a
**tone-only** development calculation for the [locked simulation
plan](experiment-v1.json). It runs without a server. The optics are shared
only for identical exposures and geometry. The chemistry and strip are
computed from the full formula on every fresh run.

The nine development pairs include all four corners of the Metol sulfate
1.5–2.5 g/L × KBr 0–0.250 g/L rectangle. Hydroquinone is absent. Fixed
ingredients, temperature, film, process and load are as in the plan. The
8-minute target and three additional event-aligned times were tested
individually. There are 36 curves and 6,336 comparisons per configuration.
Each has the original 35 positive exposures and fog, 105 quarter positions
and 35 seeded independent positions. Every extra D1 probe has zero weight.
The Python control also repeats the 36-column strip without the probes.

The largest absolute relative change in **unclipped linear scan luminance**
must be strictly below 1% at every point, including fog and interpolation.
Evaluate 100 × |10^((Dlocal − Ddesktop)/0.56) − 1| on the independent D1
densities, without rescaling, clipping or subtracting a fitted fog. Use
SciPy PCHIP as the independent interpolation implementation and compare the
shipped JavaScript at every probe to 2 × 10⁻¹⁴ D. Check monotonicity and
report clipping separately.

| Time | Worst combined change |
| --- | ---: |
| 6 min | 0.214981% |
| 8 min | 0.147533% |
| 10 min | 0.082020% |
| 12 min | 0.095381% |

The worst case was 2.5 g/L Metol sulfate with 0.250 g/L KBr at 6 minutes.
The 1.625 and 0.250 g/L example at 8 minutes reached **0.117848%**.
Across all 36 curves the maxima were 0.203630% at positive knots, 0.001818%
at fog, 0.214788% at the quarter probes and 0.214981% at the other probes.
There were zero clip disagreements, including 236 clipped control points.
These comparisons pass the **numerical development** criterion. The
separate estimator cases and post-freeze editor draws play no part in this
choice.

## What the kernel computes

The original desktop D1 calibration profile remains unchanged. It uses the
exploratory starting values. The reference still needs convergence work,
calibration and a formal freeze. For the desktop comparison, a warmed
36-column 480 s development and readout took 3.292 s on one AMD EPYC 9V74
core with 248 steps. The Linux process high-water mark was 132,208 KiB,
including Python, material models, loaded libraries and profiling. A separate
profile of the same call measured 2.936 s. Times below are inclusive and
overlap.

| Profile region | Seconds |
| --- | ---: |
| Coupled integration | 2.919 |
| Evaluate rates, diffusion and Jacobian | 1.118 |
| Column stage solve | 0.756 |
| LU solves | 0.705 |
| pH solves | 0.654 |
| Construct factorizations | 0.651 |

[The profiler](../../../tools/profile_phone_strip.py) saves the full filtered
call tree, setup time and peak RSS. The time-refinement run subdivides every
D1 step over 0.75 s while preserving events and records. It changes the
36 original knots by up to 0.0993% versus standard D1. The selected portable
kernel differs from those tighter controls by at most 0.152465%. The D1
diagnostic minimum scaled concentration still reaches about −0.000232 in
the initial transient. This is an existing reference limitation. No D1
physical tolerance or input has been altered.

[The film generator](../../../tools/phone_film.py) emits the actual
recipe-independent unreacted geometry, transport constants and latent
probabilities, without response values. The latent probabilities are indexed
by exposure, depth, grain and latent size. Tests regenerate them independently
at opposite recipe corners. Hazards, diffusivities, speciation and surface
rates vary with the bath and are recomputed locally.

For each class and depth, the latent-weighted first moment X obeys

    F = sum_n p_n (1 − exp(−hazard_n × Lambda))
    dLambda/dt = lambda
    dX/dt = specific_surface × kappa × (F − X)

The summation commutes with the linear growth equation at fixed surface
conditions. The grain variance has no feedback to this mean. Track dissolved
and physically deposited silver, and the integrated sulfonation cost, on
each depth. Apply the D1 stop to the depth-merged class fractions and the
end-of-development growth rate. Apply the fixed wash and fix factors and
the D50 spectral product for base and residual dye. This reduction cannot
predict grain noise or spatial effects.

[The C kernel](../../../phone/strip.c) uses a semi-implicit, variable-step
BDF2 formula. For step length h and previous-step ratio r = h / h_previous,

    b = r² / (1 + 2r)
    a = h (1 + r) / (1 + 2r)
    y_new = y + b (y − y_old)
            + a (transport_new + source + r (source − source_old))

Use r = 0 at each discontinuity. Use D1's mean swelling over each actual
interval and harmonic finite-volume conductances. Each component has a
tridiagonal factorization shared by all columns. At fixed transported totals,
solve a coupled tridiagonal system for pH with Newton iteration. The proton
flux carries the mobile families, H⁺ and −OH⁻. Bound gelatin stays put.
The dry gelatin is nearly fully protonated. Directly subtracting two
nearly equal totals could prevent convergence to 10⁻¹² pH in binary64.
Computing the small deprotonated fraction separately resolved 831 failures
in a 16,641-state dry-gel stress sweep while retaining that tolerance.

The top-face flux updates a finite 3.785 L tank with the same time formula.
Each of the 36 columns has area 1 cm². At agitation start the upper liquid
inventory rejoins the tank. The denominator for tank changes includes the
volume of the held cells until agitation ends. Restart at 0.05 s on entry
and 0.5 s on exit, grow at most 1.6× and hit each transition exactly.
Halve and retry on an inadmissible state, Newton failure, consumption of
more than half of the local Metol estimate or excessive curvature. The
curvature diagnostic compares the extrapolated and recomputed developed
silver rates times a, relative to available coating concentration. There
is no accepted negative species concentration, artificial source, final
density adjustment or state clipping. TOTH is a signed proton excess.

The independent final audit includes the tank, all liquid and gelatin cells,
and the silver in each state. It reconstructs Metol electrons, sulfite and
ligands, bromide, iodide, dissolved silver, protons, borate and DTPA.
A failure discards the solve, including failures below 1 µs, over 2,000
retries or over 20,000 steps. Request a matching desktop result if a local
solve fails or is uncertain. A missing developing agent is an error.

| Check on the selected kernel | Maximum observed | Acceptance limit |
| --- | ---: | ---: |
| Initial net charge in mol/L | 3.47 × 10⁻¹⁶ | < 10⁻⁹ |
| Proton transport residual in mol/L | 4.00 × 10⁻¹³ | ≤ 4 × 10⁻¹³ |
| Species budget in mol/L × µm | 2.17 × 10⁻⁹ | ≤ 10⁻⁷ |
| Silver closure in g/m² | 8.81 × 10⁻¹⁶ | ≤ 10⁻¹² |
| Fraction of available Metol in one source step | 0.318 | ≤ 0.5 |
| Normalized curvature | 1.84 × 10⁻⁵ | ≤ 2 × 10⁻⁵ |

## One-axis and combined trials

The table changes one setting at a time relative to C on the original mesh
with a 3 s cap, then combines reductions. Every result is compared **directly**
with the same Python controls. Errors from separate substitutions are never
added to certify the result. The time column is median native wall time in
milliseconds over nine uncached 480 s calls, including the ctypes boundary
and output checks. The workspace is 183,552 bytes for the selected kernel.
It takes 194 accepted steps at 480 s. There were two retries on the example.
For these nine runs the 95th percentile was 23.20 ms and worst was 23.33 ms.
The phone, browser, photo rendering and export have separate costs.

| Experiment | Max Y % | Max ΔD | Max silver g/m² | Max tank mol/L | Clip mismatches | ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Chosen, liquid 6 and 5 s** | 0.21498 | 0.000523 | 0.000406 | 1.55e-09 | 0 | 21.06 |
| Original mesh and 3 s | 0.40291 | 0.000978 | 0.000696 | 2.05e-09 | 2 | 34.35 |
| Depth 3 | 0.38091 | 0.000925 | 0.000735 | 2.79e-09 | 3 | 25.50 |
| Depth 2 | 1.08647 | 0.002628 | 0.002168 | 7.78e-09 | 4 | 22.68 |
| Liquid 6 | 0.46570 | 0.001135 | 0.000932 | 2.97e-09 | 0 | 27.59 |
| Liquid 4 | 2.00151 | 0.004917 | 0.004057 | 1.23e-08 | 3 | 24.84 |
| Grain 5 | 4.06935 | 0.010104 | 0.004992 | 5.54e-09 | 6 | 29.01 |
| Grain 4 | 11.15240 | 0.028758 | 0.014384 | 1.65e-08 | 27 | 29.91 |
| Grain 3 | 25.22420 | 0.070694 | 0.036858 | 4.59e-08 | 92 | 29.54 |
| Quadrature 7 | 0.40291 | 0.000978 | 0.000696 | 2.05e-09 | 2 | 31.59 |
| Quadrature 5 | 0.40291 | 0.000978 | 0.000696 | 2.05e-09 | 2 | 33.09 |
| Quadrature 3 | 0.40291 | 0.000978 | 0.000696 | 2.05e-09 | 2 | 31.01 |
| Time cap 1 s | 0.41401 | 0.001009 | 0.000815 | 3.07e-09 | 0 | 78.19 |
| Time cap 4 s | 0.51799 | 0.001257 | 0.000930 | 2.69e-09 | 4 | 35.26 |
| Time cap 5 s | 0.67077 | 0.001626 | 0.001240 | 3.61e-09 | 5 | 31.58 |
| Time cap 8 s | 0.74174 | 0.001797 | 0.001387 | 3.24e-09 | 5 | 26.99 |
| Time cap 12 s | 0.70286 | 0.001703 | 0.001303 | 3.03e-09 | 5 | 28.72 |
| 19 output knots | 0.46911 | 0.001138 | 0.000696 | 2.05e-09 | 3 | 37.40 |
| Refine up to 33 output knots | 0.46911 | 0.001138 | 0.000696 | 2.05e-09 | 3 | 37.76 |
| Liquid 6 time 4 s | 0.31831 | 0.000775 | 0.000637 | 2.09e-09 | 0 | 30.91 |
| Depth 3 time 4 s | 0.46829 | 0.001136 | 0.000907 | 3.40e-09 | 4 | 32.57 |
| Depth 3 liquid 6 time 4 s | 0.45077 | 0.001099 | 0.000917 | 1.84e-09 | 0 | 20.64 |
| Depth 3 liquid 6 time 5 s | 0.33656 | 0.000820 | 0.000688 | 1.50e-09 | 0 | 19.35 |
| Depth 2, liquid 4, Q5, 5 s | 2.78292 | 0.006864 | 0.005762 | 8.62e-09 | 3 | 16.73 |

Reject every row at or above 1%. The cap alone does not determine the
step count, since larger steps invite rejection. The chosen liquid and
time changes have partly opposing errors. Rechecking that same liquid grid
at 4 and 3 s gave 0.318309% and 0.465704% with zero clip disagreements.
A smaller step need not bring the result closer to a discretized reference.
These results are empirical checks on this tested range.

The output-knot trials withhold every other positive knot and, for the
adaptive trial, reinsert the omitted point with the largest PCHIP defect
until each omitted value is within 0.04% of its computed value. They
preserve all physical weights. Neither reduced output saves a strip solve,
and both had clipping mismatches. Retain the full 36. Quadrature affects
the one-time generation of the latent input. Lowering it saves no work
per edit. Keeping the four emulsion depths and six classes also preserves
the original optical inputs. The cases with modified depth or classes use
newly computed exposure arrays with their own distinct hashes.

## Reproduce

Start at the strip PR with the [isolated runtime root and lock](exposure-v2.md).
Use one BLAS thread, a C11 compiler, Node, NumPy and SciPy. The development
split uses seed 150305. The SHA-256 of the little-endian binary64 latent
array in this build is
`91ee255dec9098769a1b98a21193dd8b3cf84cc6fe9fd80e9e041a1bd7f879c3`.
The actual exposure hash is
`405313f685592358988f5253932874a42ab15d05be565f2666327f576be0f192`.
The output files include the input/model identity, raw reference controls
and per-case maxima. Choose fresh directories after a model change.

```sh
python tools/check_phone_chemistry.py --sanitize > out/chemistry.json
python tools/check_phone_strip.py out/probes --collect --workers 3 --only portable --sanitize --out out/portable.json
python tools/profile_phone_strip.py out/probes --workers 3 --out out/profile.json
python tools/check_phone_strip.py out/probes --refined out/profile.json --out out/reductions.json
pytest -q -o addopts= tests/mobile/test_phone_chemistry.py tests/mobile/test_phone_strip.py
```

The sanitizer sweep includes 16,641 bath and dry-gel states and 25 complete
strips. The additional regression probes use seed 422990. These checks
cover a training strip in a large tank. Long stand development, heavy
loads, spatial coupling, edges, MTF, halation, granularity, physical
qualification and real-phone measurements remain outside this result.
No held-out calibration pair is needed.
