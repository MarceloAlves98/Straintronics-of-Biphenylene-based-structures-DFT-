# Tension–compression energy asymmetry

## Deliverables and reproducibility

`overleaf/scripts/analyze_energy_asymmetry.py` generates `figures/energy_asymmetry.pdf` (vector, 7.2 × 4.5 inches), the 300 dpi PNG, and all `data/energy_asymmetry_*` derived outputs. The figure was visually inspected at full size: labels, legend, curves and sensitivity shading are legible, without overlap or clipping.

From the Overleaf directory, run `python scripts/analyze_energy_asymmetry.py` to reproduce the analysis using the compact `data/energy_asymmetry_source_cache.json.gz`; no repository download or DFT execution is needed. `--refresh-cache` rebuilds the cache from the audited energy and geometry tables. Source file SHA-256 hashes, final-output hashes, settings hashes, exact energies and the twelve paired zero geometries are retained in the cache. The cache identifies repository commit `9506c3207c1b332fb8adab2bf18742e1a0e05216`.

Generated SI table: `data/energy_asymmetry_table.tex`. It uses labels `tab:energyasymmetry` and `fig:energyasymmetry`; the latter should identify the accompanying SI figure.

## Definition and reference audit

For each eligible pair, the primary reference is the **compression branch's nominal-zero period and energy**: ε = L/L0,c − 1 and u(ε) = [E_uncorrected(L) − E0,c]/NC. Both tensile and compressive energies are thus compared at equal absolute strain magnitude relative to the same axial period, with the same energy origin. Define A(a) = u(+a) − u(−a), u_even(a) = [u(+a) + u(−a)]/2 and u_odd(a) = A(a)/2. Positive A means that tension has the larger cost; negative A means that compression has the larger cost. These are deformation-energy comparisons within a fixed model/composition, not comparisons of thermodynamic stability across models.

The eligible pairs are sheet x, sheet y, armchair tube, zigzag tube and armchair ribbon. Both branches of the zigzag ribbon are excluded because its tensile-zero geometry is provisional. The analysis uses nominal 0–14% states only (150 archived calculations). It excludes the large-strain endpoint shape changes; this selection does not establish mechanical stability of the retained branch.

Sheet x/y and both tubes have exactly equal zero energies and byte-identical zero-geometry source hashes between tension and compression. The armchair ribbon has a tensile-minus-compressive zero offset of +0.001435989513 meV/C and a period difference of 2.9999650 × 10⁻⁸ Å, equivalent to +7.977511984 × 10⁻⁷%. Its atomic RMS difference after removal of a rigid translation is 3.19735 × 10⁻⁷ Å (maximum 8.42228 × 10⁻⁷ Å). Paired zero calculations have identical executed SCF and species-setting hashes. These differences are consistent with restart rounding and do not justify excluding armchair-ribbon comparisons or fits. The common-period/common-energy convention retains the difference explicitly. As a sensitivity check, separate branch-specific zero periods and energies change A by at most **0.00143195 meV/C** across all evaluated points.

The excluded zigzag ribbon has a materially larger zero-period mismatch, 0.0121631%, as well as the provisional tensile relaxation; its paired zero energies differ by −0.1488273 meV/C. This pair is not quietly included with a shifted origin.

## Matching and finite-grid sensitivity

Piecewise-linear interpolation is performed separately on each branch's actual strain and exact archived energy. No extrapolation, smoothing, polynomial evaluation or interpolated phase-boundary assignment is used. The query grid is the union of original strain knots, selected integer-percent anchors and the shared endpoints; it contains 141 magnitudes (705 model/magnitude rows). The common support is 7.977511984 × 10⁻⁷% to **13.872694908%**, limited at its lower end by the tiny armchair-ribbon tensile-zero period offset and at its upper end by the armchair-ribbon tensile nominal-14% state. The tiny nonzero lower endpoint avoids inventing an unobserved tensile value at the common zero. The plots start visually at zero, but no zero-strain interpolation is fabricated.

The shaded envelope measures **interior-point omission sensitivity**. In each branch, recompute the piecewise-linear interpolant after omitting each single interior point in turn, retaining both endpoints. Include the full-grid interpolant among these alternatives. Independently combine each branch's extrema to obtain A_low = min(u_t) − max(u_c) and A_high = max(u_t) − min(u_c). This is a deterministic test of sensitivity to the archived strain grid. It is **not** a confidence interval, statistical uncertainty, rigorous interpolation-error bound or DFT error bar. It does not bound unsampled structure between strain points. No interpolated zero is reported as a precise crossover or instability threshold.

## Main values and what can be inferred

All values below are meV/C, using the common compression reference.

| Model/direction | A(5%) | A(10%) | A(13%) |
|---|---:|---:|---:|
| Sheet x | −24.974 | −104.649 | −200.541 |
| Sheet y | +2.753 | −27.624 | −80.194 |
| Armchair tube | +7.757 | −38.996 | −116.896 |
| Zigzag tube | +20.136 | +14.785 | −18.347 |
| Armchair ribbon | +2.830 | −44.478 | −121.014 |

The sign and ordering depend on strain. At 10%, compression costs more for four eligible pairs, while the zigzag tube retains the opposite ordering. By 13%, all five pairs have a larger compression cost. Sheet x has the strongest compression bias at 13%; the armchair ribbon and armchair tube follow closely, and their omission-sensitivity envelopes overlap, so their precise ranking should not be emphasized. Sheet y and the zigzag tube have smaller compression biases. Near 1%, the sheet x/y signs lie within omission envelopes that include zero; avoid assigning a resolved low-strain sign from those small differences. Full interval values are retained in `energy_asymmetry_selected.csv`.

At 10%, the five asymmetries are −104.649, −27.624, −38.996, +14.785 and −44.478 meV/C, respectively. The relevant result is the change of energy ordering with strain; it is not a universal tension/compression preference.

## Small-strain fit audit

Fits use the original archived nonzero points, not interpolated samples. With dimensionless common strain ε, the quadratic form is u = a1 ε + a2 ε² and the cubic form adds a3 ε³. The intercept is fixed by the common zero reference; **the linear term is free**. The sampled 1D zero geometries were relaxed primarily at PBE and evaluated at HSE06, so stationarity of the final HSE06 energy at zero is not established. Setting a1 = 0 would confound a reference slope with odd-order response.

Strict actual-strain windows |ε| ≤ 2%, 3%, 4% and 5% contain 3, 5, 7 and 9 nonzero points, respectively. The asymmetry of these counts between tension and compression follows the actual lattice periods rather than nominal labels. Duplicated zero rows are not independent observations. The 2% cubic has three coefficients and only three observations; it is deliberately skipped. The 2% quadratic has only one residual degree of freedom and the 3% cubic only two; both are explicitly flagged as very sparse diagnostics. Fits use scaled coordinates for conditioning and report residuals, deterministic leave-one-out diagnostics and leverage, without confidence intervals or p-values.

The fitted cubic coefficient a3 is strongly window dependent (eV/C for dimensionless ε):

| Model/direction | ≤3% | ≤4% | ≤5% |
|---|---:|---:|---:|
| Sheet x | −181.758 | −77.691 | −48.430 |
| Sheet y | +95.511 | +26.592 | −0.776 |
| Armchair tube | −261.569 | −270.204 | −145.803 |
| Zigzag tube | −176.027 | −91.353 | −54.948 |
| Armchair ribbon | −168.672 | −185.517 | −98.071 |

The sheet-y cubic even changes sign with the fitting window. These coefficients therefore do not support a robust extracted third-order elastic coefficient or microscopic anharmonic mechanism. No modulus, residual stress, phonon anharmonicity, stability threshold or hysteresis inference is made. The fits are a descriptive sensitivity audit; the direct matched-energy comparisons are the principal result.

## Electronic-energy convention and limits

The primary energy is the printed HSE06 uncorrected total energy, consistent with the underlying deformation-energy analysis. Of the 150 source states, 143 use actual Gaussian width 0.05 eV and seven use 0.01 eV (two zigzag-tube compression states and five armchair-ribbon tension states). Thus these are not a systematically fixed-width energy scan. Every matched value retains both interpolation-bracket paths and both widths for each branch. Repeating A with the printed corrected and free-energy columns changes A by at most 0.0970 and 0.1940 meV/C, respectively. These small differences are diagnostics of the printed conventions, **not** a smearing-convergence test, a validated zero-temperature extrapolation or an uncertainty bound.

The production energies are HSE06 evaluations on the audited archived geometries: sheet geometries from the staged/HSE06-light route and predominantly PBE-light-relaxed 1D geometries. The comparisons neither establish fully HSE-relaxed elastic response nor distinguish a metastable path from a stable path. They use the same model, atom count and hydrogen content within each tension/compression pair. No cross-composition stability ranking is made.

## Suggested SI figure caption

**Tension–compression energy asymmetry at matched actual strain.** For each model, both branches use the compression-zero period and energy: ε = L/L0,c − 1 and u = (E − E0,c)/NC. The asymmetry A(a) = u(+a) − u(−a) is positive when tension has the larger energy cost. Panel (a) covers the shared sampled range; panel (b) enlarges the first 5%. Curves are piecewise-linear matches of archived nominal 0–14% calculations, with no extrapolation. Shading shows the change induced by independently omitting one interior strain point per branch while retaining endpoints; it is a deterministic sampling-sensitivity diagnostic, not a confidence interval or physical error bound. The zigzag ribbon is excluded because its tensile-zero geometry is provisional. These HSE06 energy comparisons on the archived relaxation routes do not establish mechanical stability or elastic constants.

## Data schema

- `energy_asymmetry_source_cache.json.gz`: standalone source energies, periods, paths, executed-setting hashes, source-table hashes and all twelve paired zero geometries.
- `energy_asymmetry_baseline_audit.csv`: six model/direction pairs, eligibility, zero energy/period differences, geometry-source hashes, atom/cell comparison and paired-setting equality.
- `energy_asymmetry_source_points.csv`: 150 eligible source states, original and common-reference strains/energies, final-output/settings hashes and Gaussian widths.
- `energy_asymmetry_matched.csv`: 705 matched values, u_t/u_c, A, even/odd parts, omission bounds, exact interpolation-bracket strains/paths/widths, alternative-reference sensitivity and alternative-energy-column diagnostics.
- `energy_asymmetry_selected.csv`: 25 selected rows at 1%, 3%, 5%, 10% and 13%.
- `energy_asymmetry_fits.csv`: 40 quadratic/cubic/window configurations, including five explicitly skipped saturated fits; coefficients, sample counts, residual degrees of freedom, residual summaries and conditioning/leverage diagnostics.
- `energy_asymmetry_fit_residuals.csv`: original-point fitted energies and residuals for the 35 computed fit configurations.
- `energy_asymmetry_summary.json`: definitions, support, counts, identity residuals and maximum convention sensitivities.
- `energy_asymmetry_table.tex`: compact five-row SI table at 5%, 10% and 13%.

Validation: all source strains increase monotonically in branch magnitude; no provisional reference is admitted; no interpolation extrapolates; the even/odd identity recovers the tensile energy within 5.6 × 10⁻¹⁷ eV/C. Independent zero-reference, interpolation-bracket, energy-column and fit-window checks agree with all 705 generated matched rows. A cache-only regeneration produced byte-identical contents for all eight CSV/JSON/TeX derived outputs.
