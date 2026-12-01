# Deformation energies from the archived final HSE calculations

The completed analysis extracts all 252 final HSE single-point energies, checks
them against the canonical band-run table, and plots the 12 branch-specific
energy differences in a 2 × 3 figure. No new DFT calculation or TeX edit was made.

## Definition and comparability

The primary ordinate is

\[
\Delta E_{\rm C}(\epsilon) =
\frac{E_{\rm uncorr}(\epsilon)-E_{\rm uncorr}(0;\text{same branch})}{N_{\rm C}}.
\]

The numerator is the **whole-cell** total energy, including hydrogen for the
ribbons; its normalization is the carbon count. Every tensile or compressive
branch uses its own zero-strain calculation. Compositions and carbon counts are
constant within each branch. Absolute energies of different compositions are
never compared. These quantities are energy differences along the archived
geometry paths, rather than relaxed HSE elastic energy curves.

All 252 logs terminate normally and report SCF convergence. The final compact
uncorrected energy matches the canonical energy exactly in binary floating-point
arithmetic. The source cache preserves the exact printed numbers, their 1-based
line numbers, full-file SHA-256 hashes, calculation UUIDs, echoed executed inputs,
and the occupation-width adjustment history. CSV energies use 17 significant
digits for round-trip preservation.

The normalized **executed SCF input and species settings** are identical within
each of the 12 branches. There are three overall SCF-input groups: sheet
(tight, 24 × 24 × 1), nanotube (intermediate, 1 × 1 × 24), and ribbon
(intermediate, 1 × 24 × 1). Output directives and the band-only
`exx_band_structure_version` setting are excluded from this comparison. This is
an input-consistency check, not evidence of basis or k-grid convergence.

The actual Gaussian occupation width is 0.05 eV for 240 states and 0.01 eV for
12 states. The latter are:

- Zigzag nanotube compression: nominal 12, 13, 20%.
- Zigzag nanotube tension: nominal 18, 19, 20%.
- Armchair ribbon tension: nominal 9, 10, 11, 12, 13%.
- Zigzag ribbon compression: nominal 20%.

All runs initially report the 0.01 eV default. The parser follows the later
automatic width adjustment when present; it does not mistake the default for the
width actually used. Thus the occupation widths are **not** identical throughout
four of the twelve branches. Gaussian widths are numerical broadening parameters,
not assigned thermodynamic temperatures.

## Principal states

The signed path separation is positive for a sampled gap and negative for
overlap. A positive sheet path gap is not a certified full-Brillouin-zone gap.

| Structure / branch | Nominal magnitude (%) | Actual signed strain (%) | ΔE / C (eV) | Signed path separation (eV) | Width (eV) |
|---|---:|---:|---:|---:|---:|
| Sheet x tension, principal gap maximum | 9 | 8.996418 | 0.133372376 | 0.14315 | 0.05 |
| Armchair ribbon tension, principal gap maximum | 10 | 9.877161 | 0.186105547 | 0.38626 | 0.01 |
| Zigzag ribbon compression, principal gap maximum | 7 | −7.708700 | 0.096611974 | 0.11541 | 0.05 |
| Zigzag nanotube compression, near-circular | 19 | −19.050883 | 0.789105325 | −0.78775 | 0.05 |
| Zigzag nanotube compression, ovalized endpoint | 20 | −20.050255 | 0.768353401 | 0.58289 | 0.01 |
| Zigzag ribbon compression, near-planar | 19 | −19.617255 | 0.912828228 | −0.81021 | 0.05 |
| Zigzag ribbon compression, buckled endpoint | 20 | −20.609634 | 0.832124097 | 1.25560 | 0.01 |

The three principal gap maxima therefore occur at about **133, 186 and 97 meV
per carbon**, respectively. These are energy differences to each branch's own
reference, not activation barriers or the work of a specified experimental
loading apparatus.

From nominal 19% to 20% compression:

- The zigzag nanotube energy decreases by **20.751924 meV/C** while the
  second-moment ovality changes from 0.0000178114 to 0.364730454, and the sampled
  electronic separation changes from −0.78775 to +0.58289 eV.
- The zigzag ribbon energy decreases by **80.704130 meV/C** while its
  periodic-axis-constrained carbon plane RMS displacement changes from
  0.00788697 to 1.45652897 Å, and the sampled separation changes from −0.81021
  to +1.25560 eV.

These observations place the large endpoint gaps alongside both shape changes
and a decrease between successive stored energy values. **The two geometries
have different imposed strains.** Their energy difference does not show that a
reshaped state is preferred over an unreshaped state at the same strain, locate
an instability threshold, or determine a barrier. Those questions require
matched competing geometries and appropriate stability calculations.

## Numerical diagnostics and limits

The cache also retains the final `Total energy corrected`, `Electronic free
energy`, and last printed `Entropy correction`. The final compact corrected
energy is the midpoint of the uncorrected and electronic-free values to within
5.82 × 10⁻¹¹ eV, consistent with the printed Gaussian-smearing convention.

Changing the reported relative-energy convention from uncorrected to corrected
changes ΔE/C by at most **0.103972 meV/C** across the 252 states. Using the
printed electronic-free value instead changes it by at most **0.207944 meV/C**.
These are algebraic diagnostic differences, **not** independently established
error bounds or physical zero-/finite-temperature energies. The aims output
explicitly warns against relying on its corrected value outside periodic metals.
The endpoint 19→20 decreases would change by +0.125833 meV/C for the nanotube
and +0.060348 meV/C for the ribbon under the corrected convention. The arithmetic
signs remain negative, but this is not a fixed-width SCF convergence test and
does not bound changes in self-consistent density induced by the different
occupation widths.

Three small-compression points have slightly lower HSE single-point energies
than their own zero references:

- Armchair nanotube nominal 1%: −1.352 meV/C.
- Zigzag nanotube nominal 1%: −1.005 meV/C.
- Armchair ribbon nominal 1%: −0.254 meV/C.

This is compatible with the audited geometry route: all 84 sheet final inputs
match HSE-light endpoints, while 167 of 168 one-dimensional final inputs match
PBE-light endpoints. The remaining zigzag-ribbon tensile nominal-1% input has no
exact canonical precursor endpoint match. Hence the final HSE energies are not
stationary with respect to all relaxed coordinates at their own numerical
level. Their strain derivatives must not be presented as relaxed HSE stresses,
Young moduli or elastic constants. No final run requested forces or relaxation.

Four zigzag-ribbon tensile precursor geometries (nominal 0, 1, 3, 4%) did not
satisfy the requested force threshold. All 21 tensile points inherit the
provisional zero reference; their curve is open/dashed and the whole branch is
excluded from the descriptive reference-based correlations. The raw values
remain available with explicit flags.

Within-branch Pearson and Spearman associations of energy difference with signed
path separation and available shape/bond descriptors are exported only as
descriptive co-variation along the same strain path. They are not pooled across
compositions and no causality or significance test is asserted.

## Files and regeneration

- `overleaf/scripts/analyze_deformation_energy.py`
- `overleaf/data/deformation_energy_source_cache.json.gz`: self-contained source
  excerpts, exact values, executed inputs, hashes, original metadata and geometry
  descriptors sufficient for all derived outputs without the repository.
- `overleaf/data/deformation_energy_summary.csv`: 252 states, energies, relative
  quantities, smearing diagnostics, exact geometry lineage and provisional flags.
- `overleaf/data/deformation_energy_selected_points.csv`: the seven states above.
- `overleaf/data/deformation_energy_branch_audit.csv`: settings and width checks.
- `overleaf/data/deformation_energy_endpoint_jumps.csv`: the 19→20 comparisons.
- `overleaf/data/deformation_energy_descriptive_correlations.csv`.
- `overleaf/data/deformation_energy_validation.json`.
- `overleaf/figures/deformation_energy_sweeps.pdf` and `.png`: 7.2 × 4.7 inches;
  PDF vector output and 300 dpi PNG; six panels, actual signed strain, principal
  sampled-gap markers and reshaped endpoint markers.

From the manuscript package directory, run
`python scripts/analyze_deformation_energy.py` to regenerate from the cache.
To repeat extraction, use `python scripts/analyze_deformation_energy.py --repo
/absolute/path/to/repo`.

Independent verification by the band-competition analyst parsed eight raw logs:
zigzag ribbon compression 0/19/20, zigzag nanotube compression 0/19/20, and sheet
x tension 0/9. The independently normalized energies agreed within
2.89 × 10⁻¹⁵ eV/C; both endpoint decreases were reproduced.

Suggested caption: “HSE06 total-energy differences along the archived deformation
paths. Each tensile and compressive branch is referenced to its own zero-strain
calculation and normalized by carbon count. Stars identify the three principal
sampled-gap maxima; squares mark reshaped compressive endpoints. The open,
dashed zigzag-ribbon tensile curve inherits a provisional zero geometry. The
energies are evaluated on the archived geometry route and do not establish
elastic moduli, stability or activation barriers. Occupation-width and
smoothing-convention diagnostics are reported separately.”
