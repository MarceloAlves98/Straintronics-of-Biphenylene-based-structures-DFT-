# Discrete energy–gap comparison

The analysis uses the audited final HSE06 energies and canonical fixed-band-index
separations. It performs no new DFT and does not interpolate between strain samples.
The principal comparison is restricted to nominal magnitudes 0–14% for sheet x
tension, armchair-ribbon tension and zigzag-ribbon compression: 45 stored states.

## Quantity and eligibility

The cost coordinate is the **whole-cell** uncorrected HSE06 energy difference
from the same loading branch's own zero state divided by its carbon count.
Hydrogen remains in the ribbon numerator. The band coordinate is the positive
sampled path separation, with overlaps shown at zero only in the plot; threshold
and frontier calculations retain the canonical signed values.

All 45 principal states have converged final SCF calculations, nonprovisional
geometry/reference flags and no triggered shape or reference-graph distance
screen. This is an audit of the archived records, not proof of stability.
Full-sweep descriptive screens are deliberately explicit: carbon periodic-plane
RMS ≥0.10 Å or tube second-moment ovality ≥0.10, and separately any new C–C
contact below 1.85 Å or inherited reference edge above 1.85 Å. These screen
thresholds are not material phase boundaries or bond-breaking criteria.

For each target, the selected sample has the smallest recorded cost among all
eligible samples at or above that target. No crossing strain or minimum between
samples is inferred. Cross-model results compare these specific fixed structures
and their branch references; different composition, dimensionality, geometry
routes and numerical settings remain part of the comparison.

## Minimum sampled costs by branch

| Branch | Target gap (eV) | Nominal strain (%) | Actual strain (%) | Sampled separation (eV) | Cost (meV/C) |
|---|---:|---:|---:|---:|---:|
| Sheet x tension | 0.05 | +8 | +7.9965 | 0.09194 | 103.944 |
| Sheet x tension | 0.10 | +9 | +8.9964 | 0.14315 | 133.372 |
| Sheet x tension | 0.20 | — | — | Not reached | — |
| Armchair ribbon tension | 0.05 | +7 | +6.8805 | 0.05606 | 91.026 |
| Armchair ribbon tension | 0.10 | +8 | +7.8794 | 0.15123 | 119.651 |
| Armchair ribbon tension | 0.20 | +9 | +8.8783 | 0.26788 | 151.454 |
| Zigzag ribbon compression | 0.05 | −6 | −6.7163 | 0.05698 | 68.002 |
| Zigzag ribbon compression | 0.10 | −7 | −7.7087 | 0.11541 | 96.612 |
| Zigzag ribbon compression | 0.20 | — | — | Not reached | — |

Thus the lowest archived cost among these three branches is **68.002 meV/C**
for a target of 0.05 eV and **96.612 meV/C** for 0.10 eV, both on the compressed
zigzag ribbon. For 0.20 eV, only the armchair ribbon reaches the target within
this window, first at the cost-minimizing nominal +9% sample,
**151.454 meV/C**. These are not the strain values where the continuous system
would first cross each target.

The corresponding bond-length coefficients of variation are 3.51079%, 3.69131%
and 5.12019%; carbon-plane RMS deviations are 0.007097, 0.007112 and
0.000003091 Å. These shape descriptors distinguish the selected samples from
the strongly reshaped final-compression endpoints. The first two selected
states use numerical Gaussian width 0.05 eV; the armchair +9% state uses 0.01 eV.
The existing broadening audit must therefore accompany the reported precision.

## Discrete nondominance

A positive-gap sample is nondominated if no other eligible sample has both
equal or lower cost and equal or larger gap, with at least one strict advantage.
Exact ties are retained. Comparisons use a 10⁻¹⁰ eV/C and eV roundoff tolerance,
not an uncertainty estimate. No fitted continuous frontier is constructed.

The pooled positive-gap frontier contains seven records: armchair-ribbon
tension at nominal 5, 6, 8, 9 and 10%, and zigzag-ribbon compression at 6 and 7%.
The 0.65 and 2.33 meV armchair separations at 5 and 6% remain in the exact
mathematical set, but should be called near-touching samples rather than
established useful semiconductor gaps. The main threshold statements above use
the explicit 0.05, 0.10 and 0.20 eV targets.

No sheet sample lies on this pooled frontier. In particular, zigzag-ribbon −7%
has a larger gap at lower archived cost than sheet +8%; armchair-ribbon +8%
has a larger gap at lower cost than the sheet +9% maximum. This does **not**
establish that ribbons are thermodynamically more stable, universally more
efficient, or better devices. The per-carbon differences are neither activation
barriers nor switching work for a specified loading apparatus. A positive sheet
path separation is also not a full-Brillouin-zone gap certificate.

## Full-sweep diagnostics

`energy_gap_states.csv` retains all 252 canonical states, including nominal
15–20%, all other branches and the full zigzag-ribbon tensile branch. It flags
21 geometry/reference-provisional records, eight records passing the stated
large-shape screen, and 28 passing the reference-graph distance screen. These
sets can overlap. No pooled 0–20% stable-state Pareto frontier is claimed.

## Validation and files

- The energy and band inventories match one-to-one for all 252 paths.
- The energy-table separations match the canonical values within
  1.11×10⁻¹⁶ eV, and actual strains within 3.56×10⁻¹⁵ percentage points.
- Principal maxima reproduce nominal +9% sheet, +10% armchair ribbon and −7%
  zigzag ribbon with separations 0.14315, 0.38626 and 0.11541 eV.
- Source CSV hashes, definitions and validation counts are retained in
  `data/energy_gap_metadata.json`.
- A separate standard-library enumeration of the input rows reproduced all
  12 threshold records and the seven pooled frontier records, independently of
  the analysis script's pandas/NumPy selection functions.

The reproducible script is `scripts/analyze_energy_gap_tradeoff.py`. From the
project directory run:

```bash
python scripts/analyze_energy_gap_tradeoff.py
```

It reads the bundled `deformation_energy_summary.csv` and
`canonical_band_runs.csv`, writes `energy_gap_states.csv`,
`energy_gap_principal_0to14.csv`, `energy_gap_thresholds.csv`,
`energy_gap_pareto.csv`, `energy_gap_branch_maxima.csv`, a threshold-table TeX
fragment, metadata, and `figures/energy_gap_tradeoff.pdf/png`. The figure is
7.2×4.4 inches, vector PDF and 300 dpi PNG. It was visually inspected; lines
join archived samples only, black rings mark the discrete positive-gap frontier,
and stars mark the branch maxima with nominal strain labels.

Suggested caption: “Sampled gap–energy comparison for the three principal
branches over nominal strain magnitudes 0–14%. The ordinate is the positive
sampled path separation; overlapping bands are displayed at zero. The abscissa
is each whole-cell HSE06 energy difference from the same branch's zero state,
divided by carbon count, including hydrogen in ribbon energies. Black rings
identify discrete positive-gap samples not dominated in both lower cost and
larger separation; stars label the principal maxima. Dashed horizontal lines
mark the stated gap targets, and connecting lines are guides between stored
samples. This comparison describes the archived fixed models and does not
establish thermodynamic stability or device switching energy.”
