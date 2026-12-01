# Matched-level tube excess energies

Six archived zero-strain relaxation endpoints support four same-composition
energy comparisons. For each functional and tube orientation, the quantity is

\[
E_{\mathrm{excess}}/\mathrm C
=\frac{E_{\mathrm{tube},\mathrm C_{48}}-8E_{\mathrm{sheet},\mathrm C_6}}{48}.
\]

The primary convention is the final compact **uncorrected** total energy.
Each comparison uses the same exchange–correlation functional and identical
light carbon species settings. The final HSE06-intermediate tube production
energies are **not** subtracted from HSE06-tight sheet production energies.

## Results

| Level | Tube | Static excess (meV/C) | Corrected-convention change (meV/C) | Stage-final mean radius (Å) | Radius standard deviation (Å) | C–C bond CV (%) |
|---|---|---:|---:|---:|---:|---:|
| PBE-light | Armchair | 47.835708 | +0.055258 | 5.783913 | 0.011840 | 1.629905 |
| PBE-light | Zigzag | 65.855604 | −0.047200 | 4.818312 | 0.041413 | 1.688494 |
| HSE06-light | Armchair | 51.464170 | +0.066905 | 5.740547 | 0.013340 | 1.671824 |
| HSE06-light | Zigzag | 71.063531 | −0.015192 | 4.782749 | 0.040272 | 1.755207 |

The corresponding sheet C–C bond CV is 1.673233% at PBE-light and 1.723896%
at HSE06-light. The tube axial periods also relax: PBE-light armchair/zigzag
periods are 3.757303/4.511385 Å, and HSE06-light periods are
3.729170/4.478074 Å. Their changes relative to the corresponding separately
relaxed sheet periods are −0.042405/−0.258959% at PBE-light and
−0.164687/−0.166857% at HSE06-light.

These are **static excess energies relative to the separately relaxed sheet**.
They include changes in bond lengths, angles, axial period, radius and all other
allowed structural coordinates. They do not isolate a pure curvature term.
The zigzag and armchair models have different radii; their numerical ordering
does not establish a universal chirality preference, a kinetic rolling barrier,
or a bending rigidity. No radius-scaling fit is supported by two differently
oriented tube models. No vibrational free energy or finite-temperature stability
is calculated.

## Source and geometry audit

The chosen source is the nominal-zero tensile directory for each model:

- Sheet: `AIMS-run/strain/Strain-x/0.0%/`.
- Armchair tube: `AIMS-run/nanotubes/armchair/strain/0.0%/`.
- Zigzag tube: `AIMS-run/nanotubes/zigzag/strain/0.0%/`.

Each has the two stage subdirectories
`input_files_pbe_light/input_files/` and
`input_files_HSE06_light/input_files/`.

All six `aims.out` files terminate normally, report SCF convergence and report
geometry convergence. The largest final maximum force component is
0.00294485 eV/Å, below the requested 0.005 eV/Å threshold. Each final compact
energy agrees with its separately printed end-of-run total-energy summary
within that summary's rounding. The analysis preserves source line numbers,
exact energy strings, whole-file SHA-256 hashes and calculation UUIDs.

For every source, the **final printed fractional geometry and lattice match
`geometry.in.next_step` exactly at archived precision**, and the restart UUID
matches the energy-log UUID. The printed Cartesian and fractional coordinate
representations differ by at most 2.74 × 10⁻⁷ Å owing to their printed precision.
The energy lies before this final geometry block and before the separate
end-of-run energy summary, linking the converged energy and final structure.

Radius and bond diversity are recomputed from each energy calculation's own
final geometry. In particular, the HSE06-light tube radii above are **not** the
PBE-light radii associated with the production HSE06-intermediate band spectra.
This is a separate, explicitly matched-level auxiliary comparison. The
PBE-light tube endpoints happen to be the ones used for those production
spectra; the HSE06-light tube endpoints are different completed relaxations.

For tubes, radius is the mean perpendicular carbon distance from the centroidal
axis parallel to the stage-final periodic lattice vector. Vacuum directions
are unwrapped before projection. C–C bond CV is 100 times the population
standard deviation divided by the mean of unique periodic C–C distances below
1.80 Å. The graph has 9 undirected edges for each C6 sheet and 72 for each C48
tube; all atoms have carbon degree three. Selected distances are below 1.60 Å,
and the nearest excluded contact exceeds 2.00 Å, so the same graphs result
throughout that cutoff interval. Individual edges and lengths are exported.

The zero-strain tube relaxations hold the two transverse vacuum lattice vectors
fixed and allow the axial vector to relax. The sheet zero-strain relaxations
do not mark any lattice vector as fixed. The analysis therefore compares the
archived relaxed endpoints with their documented constraints, not prescribed
identical axial periods or an artificially unrolled tube geometry.

## Settings and numerical limits

- All six executed carbon species definitions have the same normalized SHA-256:
  `5a63a8a627ddd58342c23f6f3ff0514e9a2fec5241122c6cffb2a48d6e7616dd`.
- PBE references are compared only with PBE tubes. HSE06 references are compared
  only with HSE06 tubes, with the same 0.11 bohr⁻¹ screening and 0.25 exchange
  coefficient.
- All calculations use one spin channel and scalar atomic ZORA.
- The sheet uses 12 × 12 × 1 k points; both tubes use 1 × 1 × 12. Different
  dimensionalities require different grids. This comparison does not certify
  k-point, basis-set or vacuum convergence.
- All six actual Gaussian widths are 0.05 eV, following the automatically
  adjusted width rather than the initial 0.01 eV default printed in the logs.
- Default density thresholds differ with the system setup and atom count; the
  source cache and state table preserve these thresholds, last density
  residuals and last SCF energy changes. Small last-step changes are not an
  independently established total-energy error bound.

Both printed corrected and electronic-free energies are retained. The largest
change in the excess energy under the corrected convention is 0.066905 meV/C;
the largest under the electronic-free convention is 0.133810 meV/C. These are
algebraic smoothing-convention sensitivities, not uncertainty bounds, a physical
temperature assignment, or a validated zero-temperature extrapolation. The
primary values remain the uncorrected energies.

## Outputs and verification

- `overleaf/scripts/analyze_tube_excess_energy.py`.
- `overleaf/data/tube_excess_source_cache.json.gz`: self-contained energy
  records, line numbers, source hashes, executed controls, exact final log
  geometries and complete restart geometry text for all six calculations.
- `overleaf/data/tube_excess_states.csv`: six stage endpoints and their settings,
  energy triplets, force diagnostics, coordinates' provenance and geometry metrics.
- `overleaf/data/tube_excess_summary.csv`: four matched-level excess comparisons.
- `overleaf/data/tube_excess_bonds.csv`: 306 unique periodic C–C edges and lengths.
- `overleaf/data/tube_excess_validation.json`.
- `overleaf/figures/tube_excess_energy.pdf` and `.png`: 7.2 × 2.8 inches, vector
  PDF and 300 dpi PNG; primary energies and exact-stage radius/CV annotations.

From the manuscript directory, run `python scripts/analyze_tube_excess_energy.py`
to regenerate every derived output without the repository. To repeat extraction,
add `--repo /absolute/path/to/repo`.

An independent analyst read all six raw final energy triplets, parsed the final
printed and restart geometries separately, enumerated periodic C–C pairs and
recomputed axial projections. Raw energies agreed within 10⁻¹⁰ eV; final lattice
and fractional coordinates matched exactly; all bond CVs agreed within
10⁻¹⁰ percentage points; tube mean and standard-deviation radii agreed within
10⁻¹² Å. All four energy triplets were independently reproduced.

Suggested caption: “Static tube excess energies relative to the separately
relaxed biphenylene sheet, evaluated as $(E_{\mathrm{tube}}-8E_{\mathrm{sheet}})/48$
for a C48 tube and C6 sheet cell. Each comparison uses a common functional and
identical light carbon species settings. Radii and C–C bond-length coefficients
of variation (CV) are calculated from the corresponding energy calculation's
own relaxed geometry. The excess includes all allowed structural relaxation;
the two tube radii and orientations do not separate curvature and chirality
effects.”
