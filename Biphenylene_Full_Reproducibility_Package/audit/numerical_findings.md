# Quantitative electronic-structure audit

Repository commit: 9506c3207c1b332fb8adab2bf18742e1a0e05216

## Extraction and validity

- 277 directories contain band1001.out. Exactly 252 are canonical HSE06 sweep calculations: 12 system/orientation/loading families × 21 nominal magnitudes, 0–20%. The other 25 are auxiliary, old or nested runs.
- All 252 canonical final electronic stages contain both SCF convergence and normal termination. This does not establish geometry or dynamical stability.
- Only band segments explicitly declared by the executed control input echoed in aims.out are parsed (control.in fallback if no echo). Forty positive-strain nanotube directories contain undeclared stale higher-numbered band files; concatenating them gives false results.
- All252 canonical band runs match the executed input path endpoints and point counts. Three zero-strain nanotube control.in files were subsequently edited to request200 points, while the executed input and actual bands consistently use150; these are marked edited_control_metadata, not excluded.
- Neutral spin-unpolarized all-electron electron count is 6*N_C+N_H; filled-band index is N_e/2. Signed separation = min(E_(n+1)) − max(E_n). Positive values are sampled-path gaps; negative values are overlap. Do not use smallest occupied–unoccupied spacing around E_F as a metallicity diagnostic.
- Actual strain is recomputed as 100*(L/L0−1), using each run's periodic axis from k_grid (or strained sheet axis), and the same family's zero folder L0. Nanotube cells can rotate between zero and strained runs.
- The saved band energies are relative to the run Fermi energy. Absolute values could be recovered with the final Fermi level, but cross-structure energy alignment is not justified by this alone.

## Strong, low-strain results

| System/loading | Nominal strain (%) | Actual strain (%) | Signed separation (eV) | Sampled extrema |
|---|---:|---:|---:|---|
| sheet x strain | 9 | 8.9964 | 0.14315 | 0.5000000 0.0000000 0.0000000 → 0.0000000 0.0000000 0.0000000 |
| ribbons armchair strain | 10 | 9.8772 | 0.38626 | 0.0000000 0.5000000 0.0000000 → 0.0000000 0.0000000 0.0000000 |
| ribbons zigzag compression | -7 | -7.7087 | 0.11541 | 0.0000000 0.5000000 0.0000000 → 0.0000000 0.0000000 0.0000000 |
| nanotubes armchair strain | 8 | 7.8829 | -0.01252 | 0.0000000 0.0000000 0.5000000 → 0.0000000 0.0000000 0.0067114 |
| nanotubes zigzag compression | -13 | -13.0547 | 0.01607 | 0.0000000 0.0000000 0.0728643 → 0.0000000 0.0000000 0.0728643 |
| nanotubes zigzag strain | 20 | 19.9246 | 0.67634 | 0.0000000 0.0000000 0.3190955 → 0.0000000 0.0000000 0.1984925 |

The first three rows are the clean principal trends. Tube rows illustrate a small overlap, a near-zero case, and a highly distorted high-strain branch, respectively.

## Transition ranges, not interpolated critical strains

- Sheet zigzag (x) tension: negative separation at nominal7%; positive at8–11%; negative again at12%. Peak0.14315eV at9% (actual8.9964%). The gap is indirect on the sampled path, X→Γ.
- Sheet armchair (y) tension and both compression directions: negative separation throughout the archived0–20% series.
- Armchair ribbon tension: tiny positive path separations0.00065 and0.00233eV at5 and6% should not be called resolved gaps;0.05606eV at7%, rising to0.38626eV at10% (actual9.8772%), then declining to0.16430eV at20%. Peak is indirect, zone edge→Γ. Armchair ribbon compression stays overlapping.
- Zigzag ribbon compression: positive0.05698eV at6%, peak0.11541eV at7% (actual−7.7087%),0.02538eV at8%;9–11% values are0.00025–0.01347eV and unresolved without denser bands. Negative separation12–19%. The nominal20% result is a distinctly buckled/reconstructed geometry and not a continuation of a planar strain response.
- Zigzag ribbon tension: overlapping through14%;15–20% show only0.00014–0.00555eV, insufficient for robust gap claims.
- Armchair tube tension:4–7% only0.00188–0.00865eV;8% has actual overlap−0.01252eV. There is no support for a0.308eV tensile8% gap under fixed-band indexing. Compression remains overlapping.
- Zigzag tube compression:12–14% only0.00315–0.01607eV, so a gap/Dirac/semimetal claim requires denser k sampling and crossing analysis. Nominal20% has a distorted cross section. Zigzag tube tension18–20% gives0.24724–0.67634eV but coincides with exceptionally elongated C–C links.

## Critical corrections to manuscript/thesis values

- The reported armchair-tube8% gap≈0.308eV is the final SCF-grid occupied–unoccupied estimate (0.30877419eV). aims.out itself notes fractional occupations and metallic behavior. The150-point band path finds a conduction minimum near k_z=0.0067114, refined relative to the SCF extrema, and signed overlap−0.01252eV. The valence maximum is at k_z=0.5. The SCF mesh already overlaps: band145 at Γ is −5.45748eV with occupation1.37647, below the zone-edge band144 maximum −5.44693241eV. Thus the reported positive estimate is an occupation-classification artifact, not solely a missing-k-point artifact. The denser path refines the overlap.
- Zigzag ribbon compression maximum0.11541eV is nominal7%, not8% (which gives0.02538eV). Its actual strain is−7.7087% because the imposed reference length differs from the zero-state relaxed length.
- Armchair ribbon maximum over the available sweep is0.38626eV at nominal10%, not merely the0.15123eV at8% highlighted in older figures.

## High-strain structural flags

- Zigzag tube tension: largest third-carbon-neighbor distance grows from1.7829Å at17% to1.8557,1.9337,2.0188Å at18,19,20%. The numerical positive separations are real in those archived bands; assigning them to an intact elastic biphenylene nanotube would require structural/stability evidence.
- Zigzag tube compression19→20%: carbon cross-section spans change10.33×10.33Å→8.64×12.97Å; coordination within a diagnostic1.85Å cutoff changes.
- Zigzag ribbon compression19→20%: out-of-plane carbon span jumps≈0.02Å→4.98Å and width31.06Å→24.84Å. The20% gap1.25560eV belongs to this buckled state.
- The1.85Å neighbor cutoff is only a reproducible geometry diagnostic, not a rigorous bond-order definition.

## Edited current-control metadata (executed input and bands agree)

- AIMS-run/nanotubes/armchair/compression/0.0%/input_files_HSE06_inter/input_files
- AIMS-run/nanotubes/zigzag/compression/0.0%/input_files_HSE06_inter/input_files
- AIMS-run/nanotubes/zigzag/strain/0.0%/input_files_HSE06_inter/input_files

## Provenance and limitations

- Canonical notebook selection is AIMS-run/figures/figuras_quali/bands_turbo.ipynb (also bands.ipynb); it plots nominal0–14%. Exact notebook source paths are saved in notebook_paths.json.
- Sheet bands: four150-point segments Γ–X–S–Y–Γ. One-dimensional bands: one150-point (armchair) or200-point (zigzag) axial segment.
- A positive sheet high-symmetry-path gap does not prove the full2D Brillouin-zone gap. One-dimensional path sampling spans half the Brillouin zone but finite point spacing can still miss a crossing. No claim of exact transition strain, mobility, carrier effective masses, topological state, finite-temperature response, or mechanical stability is established by these data alone.
- Source files are untouched. Re-run extract_bands.py REPO and structure_diagnostics.py REPO to regenerate CSV evidence.

## Upstream relaxation caveat from Methods audit

Four zigzag-ribbon tensile precursor PBE-light geometries (nominal0,1,3,4%) did not satisfy the requested0.005eV/Å force threshold. Final recorded maximum forces were0.0132822,0.0132822,0.0169997,0.03415eV/Å. Their final HSE06 electronic calculations converge, but their geometries should be flagged provisional. This does not affect the principal tensile armchair-ribbon or compressed zigzag-ribbon gap maxima.
