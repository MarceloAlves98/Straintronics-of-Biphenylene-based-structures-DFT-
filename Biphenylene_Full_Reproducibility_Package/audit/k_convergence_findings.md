# Archived PBE k-mesh analysis

## Scope and files

Analyzed all 72 archived `AIMS-run/optimized/**/basis_opt/**/k_point_*/aims.out` logs: 24 actual executed mesh values n=2,4,...,48 for the sheet and each ribbon. The `basis_opt` directory name does not identify a basis-convergence study. Active species settings are unchanged within each series; all use PBE, scalar atomic ZORA, unpolarized electrons and light species defaults with the active first-tier functions.

- `overleaf/scripts/analyze_k_convergence.py`: extract with `--repo repo`; otherwise regenerate all products from the compact cache with no repository or DFT executable.
- `data/k_convergence_cache.json`: 72 extracted metadata records; source log SHA256, active executed control, initial/final geometry arrays and numerical hashes, smearing changes and final Gamma frontier-state rows. Approximately 1.1 MB; full logs are not duplicated.
- `data/k_convergence_runs.csv`: all 72 scalar records.
- `data/k_convergence_selected.csv`: n=12,24,48 subset (9 records).
- `data/k_convergence_summary.json`: validation and series summaries.
- `data/k_convergence_table.tex`: upload-ready table of signed differences at n=12,24,48.
- `figures/k_convergence.pdf` and `.png`: 7.2×4.0 inch vector PDF and 300-dpi raster; three energy conventions; no smoothing.

## Executed protocols and completion

Sheet uses n×n×1 and zigzag ribbon 1×n×1 at identical fixed geometry within each series. Relaxation directives in those logs are commented out; no force-convergence certification is inferred. Armchair ribbon uses 1×n×1, `relax_geometry trm 0.005`, and `relax_unit_cell full`: its 24 identical initial geometries relax to 24 distinct final geometries. Its final energies combine mesh and geometry effects and must not be described as pure fixed-geometry convergence.

All 72 logs terminate normally and all electronic SCF blocks converge. All 24 requested armchair relaxations report converged geometry. Counts are 6 C for the sheet, 48 C+4 H for zigzag ribbon and 48 C+2 H for armchair ribbon. Every displayed energy difference is divided by carbon count, not total atom count.

Gaussian broadening initializes at 0.01 eV in all logs. It automatically increases to 0.05 eV except for sheet n=2 and n=4, which retain 0.01 eV; open squares identify these two coarse points. Every selected n=12/24/48 comparison uses final width 0.05 eV. Default SCF density thresholds differ across models: sheet 1.33333×10^-6, zigzag ribbon 2.35514×10^-5 and armchair ribbon 2.88675×10^-6. No threshold variation occurs within a model.

## Signed energy differences

Differences are the selected energy at n minus its own n=48 value, in meV per carbon. E is uncorrected total energy; corrected E is the program's zero-broadening estimate (metal-only caution); F is electronic free energy. Corrected E=(E+F)/2 to maximum residual 5.83×10^-11 eV. The script extracts the last high-precision compact energy block, avoiding earlier armchair relaxation steps.

| Model | n | ΔE (meV/C) | ΔEcorrected (meV/C) | ΔF (meV/C) |
|---|---:|---:|---:|---:|
| sheet | 12 | -0.14658346 | -0.15207748 | -0.15757150 |
| sheet | 24 | -0.08171956 | -0.07647638 | -0.07123319 |
| sheet | 48 | +0.00000000 | +0.00000000 | +0.00000000 |
| zigzag ribbon | 12 | +0.18326519 | +0.15353211 | +0.12379903 |
| zigzag ribbon | 24 | -0.00262084 | -0.00444765 | -0.00627445 |
| zigzag ribbon | 48 | +0.00000000 | +0.00000000 | +0.00000000 |
| armchair ribbon | 12 | -0.21913755 | -0.20861776 | -0.19809797 |
| armchair ribbon | 24 | -0.09264233 | -0.08594807 | -0.07925381 |
| armchair ribbon | 48 | +0.00000000 | +0.00000000 | +0.00000000 |

The n24→n48 differences are small for these reference-state total energies. They are not error bounds: oscillations persist, and the maximum absolute uncorrected deviation from n48 over all n≥24 is 0.08513 meV/C for sheet, 0.03737 meV/C for zigzag ribbon and 0.11657 meV/C for armchair ribbon. Finite smearing and light species settings are held fixed over the selected fine-mesh comparisons, not independently converged here.

## Armchair geometry changes

Final axial lengths at n=12,24,48 are respectively 3.7613787357, 3.7633464315 and 3.7631758118 Å (vector norm, including small shear). The n24–n48 relative difference is +0.00453393%. Across n=2–48 the length ranges from 3.7115131482 to 3.7695854202 Å. Final maximum force components at n=12,24,48 are 0.00442586, 0.00393403 and 0.00393888 eV/Å. The CSV also retains affine-removed carbon RMS displacement from the common initial geometry, with rigid translation removed; it is a coordinate diagnostic, not a force or phonon result.

## Eigenvalue availability and scientific limits

Every full state-indexed eigenvalue table in these logs is for Γ only: 36 states for sheet, 292 for armchair ribbon and 296 for zigzag ribbon. The fixed occupied index is 18,145,146, respectively. The CSV preserves the final Γ levels at n and n+1 and their direct separation as a local diagnostic. None of the 72 logs provides the complete state-indexed SCF grid, so `full_grid_signed_separation_eV` is blank for every record. Other printed non-Γ k-point identifiers belong to occupation-defined HOMO/LUMO summaries; those estimates are deliberately not used as band gaps.

These are unstrained reference-geometry PBE checks, not strained HSE06 convergence. They cannot validate the manuscript's smallest positive HSE06 path separations, a global sheet gap, phonons, orbital-basis convergence, or vacuum convergence. No nanotube `basis_opt` completed output logs are present in this inventory. The figure compares archived energies only, with signed symmetric-log axes (linear for |ΔE|≤0.02 meV/C); lines connect stored points, not an interpolated convergence estimate.

## Validation

- Executed k-grid and PBE functional are parsed from echoed control, not folder names alone; all 72 agree with actual even n=2–48.
- Executed active control excluding k_grid has one distinct hash per model; all initial geometries within each series have one hash. Fixed-series final geometries are unchanged; armchair has 24 final hashes.
- Initial/final species and formal all-electron counts agree; all final SCF/normal-termination and requested geometry-convergence statuses were checked.
- An independent agent re-read all nine n12/24/48 logs and reproduced high-precision E, corrected E, F, force statuses, eigenvalue availability and smearing adjustments. Its per-total-atom energies were converted to the explicitly requested per-carbon normalization.
- Cache-only regeneration produces byte-identical CSV, table and JSON metadata. No large source output is duplicated.

## Main CSV schema

Identifiers/provenance: model, folder_n, mesh_n, k_grid, irreducible_k_points, source_log, source_log_sha256, executed_settings_without_kgrid_sha256. Executed settings: xc, species_defaults, relativistic, spin_channels, initial/final_smearing_width_eV, smearing_auto_adjusted, geometry_relaxed, relax_unit_cell, effective_scf_rho_threshold. Status: normal_termination, scf_initializations, scf_converged_blocks, all_scf_blocks_converged, final_scf_converged, total_scf_iterations, geometry_converged, force_target_eV_A, final_maximum_force_component_eV_A. Counts: nC,nH,n_atoms,n_electrons,occupied_band_index. Energies: energy_uncorrected_eV, energy_corrected_eV,electronic_free_energy_eV,reported_entropy_correction_eV,derived_correction_eV,energy_midpoint_residual_eV; each has signed delta_*_eV_cell_vs_n48 and delta_*_meV_per_C_vs_n48. Geometry: initial/final_geometry_sha256, initial/final_period_A, initial_to_final_period_change_pct, final_period_delta_vs_n48_pct, carbon_nonaffine_displacement_rms_A, initial/final_geometry_same_as_n48. Eigenvalues: table counts/coverage, final Γ occupied/unoccupied energies and direct separation, blank full-grid signed separation with explicit unavailable status.
