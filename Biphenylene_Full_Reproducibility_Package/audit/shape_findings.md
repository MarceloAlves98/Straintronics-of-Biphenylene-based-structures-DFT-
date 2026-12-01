# Coordinate-only shape audit: 252 canonical electronic-input structures

This analysis adds structural descriptors without running new DFT. It reads the exact `geometry.in` used by every final electronic calculation listed in `overleaf/data/canonical_band_runs.csv`. Source SHA256 hashes, raw geometry provenance and all 252 rows are retained.

Owned deliverables:

- `overleaf/scripts/analyze_shape_geometry.py`
- `overleaf/data/shape_geometry.csv`
- `overleaf/data/shape_geometry.json`
- This findings note.

The script reuses the numerical audit's `data/bond_geometry.npz` and `bond_geometry_manifest.json`; it does not duplicate the complete coordinate archive. `python scripts/analyze_shape_geometry.py --repo /not_available_repository` successfully regenerated an identical CSV entirely from this bundled cache. The methods convergence flags come from `audit/methods_log_audit.json`.

## Definitions and physical meaning

All shape descriptors use carbon coordinates. Hydrogen counts are checked against the canonical table, but H atoms are excluded from carbon widths and plane fits.

**Sheet plane:** the centroidal plane parallel to the two exact periodic lattice vectors. **Ribbon plane:** the least-squares centroidal plane constrained to contain the exact periodic lattice vector. For ribbons the normal is the minor eigenvector of the carbon cross-section covariance; the major transverse direction gives the carbon width. This periodic-compatible plane prevents a finite plotted fragment from tilting artificially to absorb displacement. The RMS, maximum absolute and peak-to-peak residuals are reported in Å. A separate unconstrained SVD fit over 3×3 sheet images or three ribbon axial images is retained as a diagnostic, with the exact lattice shear preserved.

**Tube cross-section:** carbon positions projected perpendicular to the exact axial lattice vector, including its small shear. Radius is measured from the arithmetic centroid of projected carbon positions. Mean radius, population standard deviation, minimum, maximum and range are reported. No cylinder fit or continuum-shell approximation is introduced.

**PCA-equivalent ovality:** if λmax and λmin are population covariance eigenvalues of the transverse carbon coordinates, define a=√(2λmax), b=√(2λmin) and O=2(a−b)/(a+b). The stored O is dimensionless; 100O is a percentage. These are equivalent second-moment ellipse axes, not a least-squares contour fit. A small nonzero baseline can reflect discrete carbon sampling; do not interpret every nonzero O as spontaneous ovalization.

**Wrapping:** fractional coordinates are reduced modulo one; each vacuum direction is then cut at the largest empty fractional interval to recover one compact physical object. In all 252 geometries this vacuum interval is at least 25.556 times the next-largest internal gap, with a minimum empty physical span of 37.801 Å. The armchair ribbon at nominal compression 13–20% occupies 0.500–0.515 of the transverse cell, so a blanket half-cell-width rule would incorrectly flag it. The explicit largest-gap check resolves those states without cutting the ribbon. Individual atom lattice-image shifts and atom-order changes were tested for every source.

## Main new findings

### Strong-compression endpoints coincide with abrupt shape changes

| Model and nominal compression | Actual axial strain (%) | Signed path separation (eV) | Primary shape metric | Additional geometry |
|---|---:|---:|---:|---|
| Zigzag ribbon, 19% | −19.617255 | −0.81021 | Plane RMS 0.007887 Å | Peak-to-peak 0.023825 Å; C width 31.055755 Å |
| Zigzag ribbon, 20% | −20.609634 | +1.25560 | Plane RMS 1.456529 Å | Peak-to-peak 4.926527 Å; C width 24.839069 Å |
| Zigzag tube, 19% | −19.050883 | −0.78775 | PCA O=0.000017811 | Radial std 0.090909 Å; mean radius 5.157770 Å |
| Zigzag tube, 20% | −20.050255 | +0.58289 | PCA O=0.364730454 | Radial std 0.887779 Å; mean radius 4.965785 Å |

The ribbon contracts strongly across its width and leaves its nearly planar branch at the final compressed sample. The tube develops a strongly anisotropic cross-section: the equivalent ellipse semiaxes change from approximately (5.158617,5.158525) Å at nominal −19% to (5.867691,4.057653) Å at −20%. Its ovality rises from 0.001781% to 36.473045%.

Thus the large final-compression positive band separations occur alongside qualitative geometry changes. They should be described separately from small-strain tuning of the original planar/nearly circular branches. This does **not** establish exact buckling thresholds: only adjacent sampled configurations bracket the change. It also does not establish thermodynamic preference, dynamical stability, reversibility or a transition pathway. Bond/topology evidence belongs to the independent periodic-neighbour audit.

### The moderate-strain positive-gap peaks remain nearly planar

| Model / loading point | Actual strain (%) | Signed path separation (eV) | Carbon plane RMS (Å) | Carbon width (Å) |
|---|---:|---:|---:|---:|
| Sheet x tension, nominal 9% | +8.996418 | +0.14315 | 1.64×10⁻¹⁵ | Not a finite-width model |
| Armchair ribbon tension, nominal 10% | +9.877161 | +0.38626 | 3.23×10⁻⁶ | 33.598958 |
| Zigzag ribbon compression, nominal 7% | −7.708700 | +0.11541 | 0.007112 | 29.788452 |

These are force-converged precursor geometries, not mechanically proven stable phases. The sheet quantity remains a path-resolved band-gap candidate unless a complete 2D k-space search establishes the global gap.

The armchair ribbon remains effectively planar throughout both ±20% branches: its largest carbon plane RMS is 4.07×10⁻⁵ Å. All sampled sheets are likewise planar to coordinate precision, with maximum RMS 1.60×10⁻⁵ Å. That planarity is a property of the archived short periodic cells, not evidence excluding longer-wavelength buckling.

### Zigzag-tube tensile gap opening is not accompanied by ovalization

At nominal +18%, +19% and +20% tension, the zigzag tube has positive path separations 0.24724, 0.52848 and 0.67634 eV, respectively. Its PCA ovality remains only about 1.1×10⁻⁵, 1.9×10⁻⁵ and 3.3×10⁻⁵, with radial standard deviations 0.03138–0.03245 Å. The mean carbon radius increases slightly from 4.66335 to 4.68644 Å across these three points. Hence cross-sectional collapse/ovalization does not explain this tensile feature. Electronic/bond rearrangement claims must come from the separate band and neighbour analyses.

The armchair tube also remains nearly circular over both sampled branches: maximum PCA ovality is 0.0007772 (0.07772%). This geometric observation does not resurrect the thesis's erroneous +8% semiconductor claim; the dense axial band audit already established residual overlap there.

## Provisional geometry flags

Every final electronic SCF calculation converged. This is separate from precursor geometry optimization. Zigzag-ribbon tensile states at nominal 0%, 1%, 3% and 4% have `precursor_geometry_provisional=True` because their precursor force threshold was not met; nominal +1% also has unmatched predecessor provenance in the methods audit. The final maximum force components were 0.0132822, 0.0132822, 0.0169997 and 0.03415 eV/Å, respectively.

The apparent zigzag-ribbon tensile RMS peak at +3% (0.194183 Å) therefore must **not** be presented as a converged buckling transition. The CSV preserves these coordinates and flags so that plotting code can explicitly mark or omit provisional points. Converged tensile ribbon coordinates also exhibit small out-of-plane deviations, but sampled geometry variation alone does not establish an instability or mechanical critical strain.

All 21 zigzag-ribbon tensile states additionally have `reference_geometry_provisional=True`: their actual axial strain is normalized to the force-unconverged zero geometry. This affects the interpretation of strain normalization; the absolute radius, width and plane-residual descriptors do not use that reference.

## Validation

- All 252 geometry sources resolved and species counts matched the canonical band audit.
- Analytic planar sheets/ribbons give zero residual; a 3 Å circle gives the correct mean radius and zero ovality; a 4 Å ×2 Å equivalent ellipse gives O=2/3.
- An oblique-axis circular tube validates projection perpendicular to the full axial lattice vector.
- Independent atom-wise lattice-image shifts and atom-order permutations were applied to all 252 structures. Maximum length-metric discrepancy was 1.66×10⁻¹¹ Å. The largest plane-angle difference was 1.48×10⁻⁶ degrees, arising from arccos round-off near zero angle.
- Repo-input and bundled-cache runs produced byte-identical CSV data.
- The methods-audit agent independently reproduced representative zero, positive-gap-peak and extreme-compression metrics using direct 3D projectors, including the final ribbon RMS 1.456528966 Å and tube ovality 0.364730454.

No local pyramidalization metric is duplicated here; that is supplied by the periodic-neighbour/bond audit with explicit carbon/hydrogen coordination.
