# Biphenylene strain manuscript — Overleaf project

Open `main.tex` and compile with **pdfLaTeX**. Upload this ZIP using **New Project → Upload Project** in Overleaf. All required TeX files, bibliography style and figures are included; compilation does not need Python or access to GitHub.

This is an author-review draft. Read `author_notes.pdf` before submitting. The author order is Marcelo Alves Ferreira, Christiano Woellner and Celso Ricardo Caldeira Rêgo. The first two authors are affiliated with the Department of Physics, Federal University of Paraná (UFPR), Curitiba, Brazil. Celso Ricardo Caldeira Rêgo is affiliated with Karlsruhe Institute of Technology (KIT), Karlsruhe, Germany, and is the corresponding author (celso.rego@kit.edu). The supplied Helmholtz GENIUS funding acknowledgement and declaration of no competing interests are included. Individual contributions still require confirmation. The authors' attribution of part of the underlying analyses/calculations to an extended Graph-Agentic GENIUS workflow is included in Methods. This manuscript revision reanalyses archived calculations; it did not run new DFT calculations. Body text and captions are fully justified.

## Documents

- `main.tex` / `main.pdf`: manuscript, six main figures and two tables (eight main display items).
- `supplementary.tex` / `supplementary.pdf`: full 252-run numerical sweep, methods provenance, bond and shape diagnostics, selected bands, archived convergence tests and deformation-energy comparisons. Select this TeX file as Overleaf's main document when compiling it.
- `author_notes.tex` / `author_notes.pdf`: internal scientific corrections and prioritized next steps. **Do not submit as journal supplementary information.**
- `cover_letter.tex`: editable cover letter with declarations requiring author confirmation.
- `references.bib`: verified references covering biphenylene, electronic-structure methods, related work by the authors, effective coordination, Mulliken analysis, frozen-spectrum electronic thermodynamics and the requested GENIUS/workflow literature. The first set of seven requested materials papers and their placement are documented in `audit/requested_reference_placement.md`. `naturemag.bst` is bundled from the CTAN nature package, retaining its license header.
- `sections/`: separately editable manuscript sections. The drafting sequence was Methods → Results → Introduction → Discussion/Conclusions → Abstract. The reading order now follows a connected physical argument: observed gap windows → bond redistribution → competing band extrema and site character → energetic cost and electronic thermal response. Repeated limitations are consolidated, and the title and conclusion emphasize this central idea.

## Data and figure provenance

Source: https://github.com/MarceloAlves98/Straintronics-of-Biphenylene-based-structures-DFT-

Commit: `9506c3207c1b332fb8adab2bf18742e1a0e05216` (14 October 2026).

The repository has 10,450 tracked files. Its full 14 GB working tree is **not** duplicated here. This project retains derived data, exact frontier eigenvalues for all 252 production paths, all 252 exact production geometry inputs in a compressed 12.2 MiB cache, compact Mulliken and energy records, 72 archived PBE convergence tests, and the complete tracked-file inventory. Source paths and hashes connect the caches to the original large outputs in the cited repository.

- `data/canonical_band_runs.csv`: 252 production HSE06 runs across 12 series, including repeated zero references.
- `data/all_band_runs.csv`: 277 available band-run directories; auxiliary/old/nested runs are not pooled with production data.
- `data/structure_diagnostics.csv`: geometric descriptors for all production structures.
- `data/frontier_bands.npz` + JSON manifest: exact stored eigenvalues near bands n and n+1 for the plotted states; no smoothing.
- `data/band_competition_frontier.npz` + `band_competition_manifest.json`: six frontier bands for every production path, restricted to the executed band directives. The associated summary, endpoint, segment, local-extremum and switching tables resolve within-geometry band-edge competition. Energy differences are invariant to a common energy shift within each geometry; they are not absolute band alignments between strains.
- `data/mulliken_frontier.npz` + `mulliken_manifest.json`: available eigenstate Mulliken populations for 171 runs: all 168 one-dimensional runs on 24-point SCF meshes and three sheet runs on 24×24 meshes. These are not the dense band-path meshes. The availability table records the remaining 81 runs without this output. State, extremum, atom and geometric-group tables retain signed populations and complete near-degenerate cluster averages; validation records preserve the checks against source files.
- `data/structures_inputs/` + manifest: exact coordinate inputs for the structure drawing.
- `data/bond_geometry.npz` + `bond_geometry_manifest.json`: exact original text, lattice vectors, fractional coordinates, species, source paths and SHA256 hashes for all 252 production geometries. This cache supports geometry reanalysis without downloading the repository.
- `data/bond_summary.csv`, `bond_edges.csv`, `bond_atoms.csv` and `bond_rings.csv`: image-aware reference bonds, bond-length diversity, iterative Hoppe effective coordination numbers (ECN), edge/interior comparisons, local geometric pyramidalization and ring-resolved changes. Reference graphs and numerical validation records are also included.
- `data/shape_geometry.csv` + JSON definitions: periodic-plane deviations for sheets/ribbons and radius, radial dispersion and PCA-equivalent ovality for tubes. These are geometric descriptors, not stability calculations.
- `data/bond_gap_rank_correlations.csv` and selected-state tables: descriptive within-branch comparisons. Strain points and atoms are not treated as independent experimental replicates.
- `data/deformation_energy_source_cache.json.gz`: exact printed HSE06 energy triplets, source lines, input metadata and broadening history for all 252 runs. Derived tables report whole-cell energy differences from each loading branch's own zero state, normalized per carbon atom. Ribbon energies include hydrogen; cross-model cohesive-energy rankings are not inferred.
- `data/k_convergence_cache.json`: compact source records for 72 archived PBE-light calculations. Derived tables distinguish fixed-geometry sheet/zigzag-ribbon tests from armchair-ribbon calculations relaxed separately at every mesh. These are sampling checks, not a basis-set convergence study.
- `data/energy_gap_*.csv`: discrete gap-target minima and cost–gap frontier for the three principal nominal0–14% branches, plus flagged full-sweep diagnostics.
- `data/tube_excess_source_cache.json.gz` + `tube_excess_*.csv`: six matched PBE-light/HSE06-light relaxation endpoints, their exact final geometries and four tube–sheet excess-energy comparisons.
- `data/energy_asymmetry_source_cache.json.gz` + `energy_asymmetry_*.csv`: common-reference tension–compression comparisons for five eligible model/direction pairs, original interpolation brackets, zero-reference/point-omission sensitivity and free-linear polynomial diagnostics.
- `data/electronic_thermo_cache.npz` + manifest and derived tables: compact exact near-chemical-potential band dispersions for all168 1D calculations, deeper-band counts, fixed-N Fermi–Dirac electronic thermal estimates over50–800K, numerical integration checks, every-second/every-fourth-point and original-SCF comparisons. `electronic_thermo_display.csv` carries explicit sensitivity masks. These are fixed-spectrum electronic contributions, with no phonon information or new DFT.
- `audit/`: source inventory, computational audit and literature evidence; for internal author review.

All figures were newly drawn from exact source data or coordinates. The workflow is a vector schematic of the verified calculation routes. No generative-image model was used for scientific figures. Main and supplementary figures are supplied as vector PDFs and 300 dpi PNGs.

## Critical interpretation notes

1. A sampled positive gap is not automatically a full-zone gap or a mechanically accessible semiconductor phase.
2. The armchair-tube nominal +8% result is **0.01252 eV band overlap**, despite an occupation-defined 0.308774 eV HOMO–LUMO estimate. Fixed band indexing already finds overlap on the SCF grid; the dense path refines it.
3. The final sheet and 1D geometries follow different routes. 167/168 1D band inputs match PBE-light relaxation endpoints. Four zigzag-ribbon tensile precursors (nominal 0, 1, 3 and 4%) lack verified force convergence. All 21 states on this tensile branch carry a provisional-reference flag because their relative strain and bond descriptors use its unverified zero geometry. All final electronic SCF calculations converge.
4. Actual strains are computed from cell vectors and can differ from directory labels, notably for the zigzag ribbon.
5. The completed geometry analysis shows that bond-length diversity can continue increasing while a gap decreases or closes. There is no established universal or monotonic relationship between these descriptors and the gap.
6. A lower fixed-reference ECN can reflect unequal bond lengths on unchanged connectivity; it does not establish lost carbon neighbours. Carbon-only edge and interior ECN are reported separately because hydrogen-terminated ribbon edges have fewer carbon neighbours by construction.
7. The large final-compression gaps coincide with strong zigzag-ribbon buckling and zigzag-tube ovalization. They are distinct from the nearly planar moderate-strain gap peaks. No stability, reversibility, transport or device-performance claims are established.
8. Band-edge competition resolves three sampled valence-maximum switches: sheet Y→X between nominal +8 and +9%, armchair ribbon Γ→Z between +9 and +10%, and zigzag ribbon Z→Γ between −7 and −8%. A growing direct Γ separation can coexist with a shrinking global path gap. The archived grid brackets these changes; it does not give exact critical strains.
9. The principal ribbon peak extrema are predominantly carbon total-p in the available Mulliken output. The output resolves angular momentum only, not p_x/p_y/p_z or π/σ character. Signed Mulliken weights are not probabilities or occupation-weighted charges, and negative contributions are retained. Near-degenerate state averages test character sensitivity without asserting exact degeneracy.
10. The nominal 19→20% compression energy drops coincide with the large zigzag shape changes, but compare different imposed strains. They do not establish a lower-energy shape at the same strain, a barrier or a stability threshold. Final numerical occupation broadening differs in 12 production states and is recorded explicitly.
11. The 72 archived PBE tests cover three models and 24 even mesh sizes from 2 to 48. Their small energy changes do not establish convergence of strained HSE06 gaps, full-zone extrema, vacuum or basis settings. The armchair ribbon relaxes at every mesh, so its energy changes combine sampling and geometry effects.

12. Electronic thermal quantities use physical Fermi–Dirac occupations of fixed piecewise-linear spectra at conserved electron count. They are distinct from archived Gaussian-smearing free energies. No lattice entropy, total finite-temperature stability, thermal band renormalization or operating temperature is inferred. Sensitivity masks distinguish integration precision from unresolved reciprocal-space curvature.
13. Matched-level tube excesses use separate relaxation-stage geometries with identical carbon species settings; production HSE06-intermediate tube energies are not mixed with HSE06-tight sheet energies. The two orientations have different radii.
14. Tension–compression asymmetry uses a common zero-period/energy reference and actual strain matching. Polynomial fits remain diagnostic because their coefficients depend on the fit window; they are not relaxed elastic constants or hysteresis measurements.

## Reproduce figures without the large repository

Requirements: Python 3, NumPy, SciPy, pandas, Matplotlib, Pillow. The included figures are already compiled.

```bash
python scripts/make_workflow.py
python scripts/make_structures.py
python scripts/make_electronic_figures.py
python scripts/make_supplement_tables.py
python scripts/analyze_bond_geometry.py
python scripts/analyze_shape_geometry.py
python scripts/analyze_band_competition.py
python scripts/analyze_frontier_mulliken.py
python scripts/analyze_deformation_energy.py
python scripts/analyze_k_convergence.py
python scripts/analyze_energy_gap_tradeoff.py
python scripts/analyze_tube_excess_energy.py
python scripts/analyze_energy_asymmetry.py
python scripts/analyze_electronic_thermo.py
python scripts/make_thermodynamic_response.py
python scripts/make_bond_electronic_figures.py
python scripts/make_geometry_supplement_figures.py
python scripts/make_frontier_character.py
python scripts/make_mulliken_character_sweeps.py
make
```

Run these commands from the extracted project directory. The scripts use project-relative locations. `make_structures.py` falls back to the bundled drawing inputs; `make_electronic_figures.py` uses the bundled eigenvalue archive. Both geometry-analysis scripts use the complete bundled coordinate cache when the repository is absent. `analyze_shape_geometry.py` also reads the included methods audit to distinguish final SCF convergence from precursor geometry convergence. The band-competition, Mulliken, energy and convergence scripts regenerate their tables from their respective bundled caches; the last two also regenerate their supplementary figures. No DFT executable is needed. These commands perform analysis and drawing of archived results.

## Reextract from the source snapshot

```bash
git clone https://github.com/MarceloAlves98/Straintronics-of-Biphenylene-based-structures-DFT-.git /path/to/repo
git -C /path/to/repo checkout 9506c3207c1b332fb8adab2bf18742e1a0e05216
python scripts/extract_bands.py /path/to/repo --out data
python scripts/structure_diagnostics.py /path/to/repo --analysis data
python scripts/audit_methods_logs.py /path/to/repo --out audit/methods_log_audit.json
python scripts/make_electronic_figures.py --repo /path/to/repo
python scripts/make_supplement_tables.py
python scripts/analyze_bond_geometry.py --repo /path/to/repo --output-dir data
python scripts/analyze_shape_geometry.py --repo /path/to/repo --canonical data/canonical_band_runs.csv --out data --geometry-audit audit/methods_log_audit.json
python scripts/analyze_band_competition.py --repo /path/to/repo
python scripts/analyze_frontier_mulliken.py --repo /path/to/repo
python scripts/analyze_deformation_energy.py --repo /path/to/repo
python scripts/analyze_k_convergence.py --repo /path/to/repo
python scripts/analyze_energy_gap_tradeoff.py
python scripts/analyze_tube_excess_energy.py --repo /path/to/repo
python scripts/analyze_energy_asymmetry.py --refresh-cache
python scripts/analyze_electronic_thermo.py --repo /path/to/repo
python scripts/make_thermodynamic_response.py
python scripts/make_bond_electronic_figures.py
python scripts/make_geometry_supplement_figures.py
python scripts/make_frontier_character.py
python scripts/make_mulliken_character_sweeps.py
make
```

The extraction uses the band directives echoed in the executed outputs, excludes undeclared stale band files, includes core electrons in the band index, and reports actual rather than assumed strain. Five-decimal energy values retain source precision and do not represent an uncertainty estimate. The geometry-lineage JSON and audits document the original source verification.

## Submission preparation

The bond, ring, effective coordination, shape, band-competition, available Mulliken and four non-vibrational thermodynamic analyses are complete, together with the archived energy and PBE sampling audits. Remaining priorities concern production-geometry provenance, the provisional zigzag-ribbon tensile reference, convergence of the strained HSE06 extrema and the physical claims selected for submission. Angularly resolved orbital or real-space band character, dense-k character at interior extrema, and width/diameter controls would strengthen microscopic interpretation and generalization. The available total-p Mulliken analysis does not by itself identify a π/σ or hopping mechanism.

For the extended Graph-Agentic GENIUS attribution, the authors should supply the extension's version/commit, configuration and links from its runs to the archived calculation/analysis outputs. These implementation records were not identified in the examined repository. The supplied analysis scripts document this revision's reanalysis; they should not be presented as the missing GENIUS extension.

Complete individual contributions; resolve the scientific points in `author_notes.pdf`; confirm the AI-assistance statement; and freeze a final versioned data release. Upload the manuscript source, individual main figures, a separate supplementary PDF and the completed cover letter according to the journal's current instructions. Do not upload the internal audit notes as scientific supplementary material.
