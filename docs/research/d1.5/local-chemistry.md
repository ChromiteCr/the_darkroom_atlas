# A portable Metol-only bath

## Experimental decision

The [C11 kernel](../../../phone/chemistry.c) accepts the exact modeled stock
forms from the [development plan](experiment-v1.json), at 20 °C only, with
hydroquinone and boric oxide absent. The starting overlay sets the latter
to zero. A complete formula supplies all seven g/L slots, including zeros.
The two variables are Metol sulfate in [1.5, 2.5] and KBr in [0, 0.25].
This boundary is inclusive. Unsupported agents, changes of the fixed
ingredients, dehydration or dilution changes, and different temperatures
cannot use this kernel. No developer, invalid concentration, failed
equilibrium, exhausted supply and out-of-range edits are distinct failures.
Solubility and precipitation remain unmeasured. Do not infer real-world
mixing safety or film behavior.

The [build step](../../../tools/phone_model.py) resolves the pinned species,
salt stoichiometry, gelatin and single ETA reaction topology through the
training overlay. It rejects a missing kinetic class. It serializes the
thermodynamic pKa values at 293.15 K, activity coefficients' parameters,
molar masses and kinetic constants as exact hexadecimal binary64 literals.
Temperature-dependent constants are compiled for this one temperature.
No solved bath, film response or per-recipe rate is stored. The Python D1
reference and data remain unchanged.

Each edit dissolves the ingredients, counts both Metol ions and the sulfate
counterion, and iterates ionic strength to the original 10⁻⁶ mol/L criterion.
The safeguarded pH solve checks the proton residual and buffer derivative.
An independent sum of ionic charges must also close below 10⁻⁹ mol/L.
Local cells use those initial conditional constants while their concentrations,
gelatin buffer, pH, active Metol, adsorbed halides and oxidation change.
Removing hydroquinone eliminates regeneration. The ETA still occupies sites
in its oxidized form. Silver dissolution and deposition couple sulfite,
released halides and dissolved silver. Oxidizing one Metol consumes two
electron equivalents. TOTH is a signed proton excess. A requested finite
increment that would overdraw any nonnegative component is rejected atomically.

## Evidence on the development host

Base `ecae29f5624f567ae90c5fed0fe29596dbafdd57`, GCC 14.2.0 with
`-O3 -fno-fast-math -ffp-contract=off`, Python 3.13.5, Linux x86-64 AMD EPYC
9V74. Same [lockfile and runtime-only data](exposure-v2.md). The generated
model header SHA-256 was
`f427114d927976edfe5459d854d9d7d1a4eb6a28342213e58447dddd39b7acca`.
The 34 comparisons used the nine registered development pairs and 25
independent draws with NumPy seed 150204. They include min/max, zero and
low bromide. The worked example gave pH 8.48385545084 and ionic strength
2.39707678122 mol/L under the exploratory D1 constants.

| Quantity | Maximum absolute difference or residual |
| --- | ---: |
| Dissolved totals, including TOTH | 0 mol/L |
| pH | 1.78 × 10⁻¹⁵ |
| Ionic strength | 1.34 × 10⁻¹⁵ mol/L |
| Buffer capacity | 1.39 × 10⁻¹⁶ mol/(L pH) |
| Form fractions | 3.61 × 10⁻¹⁵ |
| Adsorption | 1.34 × 10⁻¹⁵ |
| Growth and initiation rates | 8.68 × 10⁻¹⁹ s⁻¹ |
| Silver saturation | 1.39 × 10⁻¹⁷ mol/L |
| Charge residual | 5.12 × 10⁻¹⁶ mol/L |
| Proton residual | 6.60 × 10⁻¹⁷ mol/L |
| Ionic fixed point residual | 1.05 × 10⁻¹⁰ mol/L |

The numerical test checks the arrays themselves, using absolute 10⁻¹²
and relative 10⁻¹¹ comparisons plus tighter checks on rates and totals.
It samples dissolution on both sides of saturation. Ten successive finite
increments depleted Metol and increased bromide while each new pH and rate
agreed with the independent Python functions. A separate ASan/UBSan sweep
of 16,641 preparations found no sanitizer failures. Maximum charge residual
was 7.24 × 10⁻¹⁶ mol/L. This accepts the **local chemistry building block**
for strip experiments. General C04, film calibration, mass-transport accuracy
and phone measurements remain open.

Median / p95 / worst wall time for 3,400 calls including ctypes, one fresh
bath and one surface evaluation was 2.524 / 2.706 / 119.88 µs. Python editor
preparation including formula validation took 3.586 / 4.440 / 5.303 ms over
34 calls. A repeat before the sanitizer sweep had a longer scheduling tail
(2.624 / 3.976 / 2,687.311 µs native and 3.699 / 6.537 / 17.747 ms Python).
The operations and timing boundaries differ. These are component
costs on a development host, excluding film development, rendering and saving.

## Reproduction

Use the runtime-only environment from [the exposure checks](exposure-v2.md).
The optional sanitizer command needs GCC or compatible sanitizer libraries.

```sh
.venv/bin/python tools/check_phone_chemistry.py
.venv/bin/python tools/check_phone_chemistry.py --sanitize
.venv/bin/pytest -q tests/mobile/test_phone_chemistry.py tests/chemistry tests/mobile/test_response.py
.venv/bin/ruff check
.venv/bin/atlas check-data
```

266 tests passed with one slow deselection. The C tests require a C11 compiler.
Ruff and the 127-input runtime check passed. No paired D1 holdouts were opened.
