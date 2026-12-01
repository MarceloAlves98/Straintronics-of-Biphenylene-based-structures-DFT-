# Methods audit of the canonical deformation dataset

Inspected README, all 252 canonical final `geometry.in`, matching final `aims.out` echoed geometries and termination, geometry restart lineage, representative/all-zero/14% control definitions, deformation scripts, and precursor relaxation logs. All paths below are relative to `repo/`.

## Main finding: actual and intended methods differ

* **Sheet:** all 84 final HSE06-tight input arrays (lattice and fractional positions) exactly match the corresponding HSE06-light `geometry.in.next_step`. PBE-light → PBE-really-tight → HSE06-light relaxation → HSE06-tight bands is supported.
* **1D:** 167 of 168 final HSE06-intermediate input arrays exactly match corresponding **PBE-light** `geometry.in.next_step`, not PBE-tight or HSE06-light relaxation. The final calculations therefore represent HSE06//PBE-light. Additional archived stages contain stale copied output files and are not proof that the final geometry came through that chain.
* Exception: zigzag ribbon nominal +1% final geometry matches its PBE-intermediate **input**, but no canonical relaxation endpoint. Its final input UUID `D95FF314-5C93-4867-A637-9D80BF020E41` occurs only in these two geometries. An original PBE-light precursor may have been replaced; author confirmation required.
* **All 252 final HSE06 outputs terminate normally**, all 252 echoed geometries match current final `geometry.in`, all 252 have one spin channel.
* Geometry precursors: all 84 sheet HSE06-light logs and 164/168 1D PBE-light logs have normal termination and `Present geometry is converged.` Four zigzag-ribbon tensile PBE-light logs (nominal 0,1,3,4%) do not. Last maximum force components are 0.0132822,0.0132822,0.0169997,0.0341500 eV/Å, versus configured 0.005 eV/Å. The nominal zero precursor aborts with `trusted_descent: Too many uphill relaxation steps, overall above aggregated_energy_tolerance.` The +1 log is copied from zero. These four are valid final electronic single points but not verified converged geometry optimizations.

## Exact representative paths and parameters

| Scope | Representative prefix | Geometry source for final band calculation | Relaxation k grid | Final k grid | Final species defaults |
|---|---|---|---|---|---|
| Sheet x tension | `AIMS-run/strain/Strain-x/0.0%/` | `input_files_HSE06_light/input_files/geometry.in.next_step` |12×12×1|24×24×1|HSE06 tight|
| Sheet y tension | `AIMS-run/strain/Strain-y/0.0%/` | same stage |12×12×1|24×24×1|HSE06 tight|
| Sheet x compression | `AIMS-run/compress/Compress-x/0.0%/` | same stage |12×12×1|24×24×1|HSE06 tight|
| Sheet y compression | `AIMS-run/compress/Compress-y/0.0%/` | same stage |12×12×1|24×24×1|HSE06 tight|
| Armchair tube | `AIMS-run/nanotubes/armchair/strain/0.0%/` | `input_files_pbe_light/input_files/geometry.in.next_step` |1×1×12|1×1×24|HSE06 intermediate|
| Zigzag tube | `AIMS-run/nanotubes/zigzag/strain/0.0%/` | same stage |1×1×12|1×1×24|HSE06 intermediate|
| Armchair ribbon | `AIMS-run/ribbons/armchair/strain/0.0%/` | same stage |1×12×1|1×24×1|HSE06 intermediate|
| Zigzag ribbon | `AIMS-run/ribbons/zigzag/strain/0.0%/` | same stage, convergence caveats above |1×12×1|1×24×1|HSE06 intermediate|

The corresponding compression paths for 1D systems use `compression`, not auxiliary `compress` directories. Final control file is `input_files_HSE06_tight/input_files/control.in` (sheet) or `input_files_HSE06_inter/input_files/control.in` (1D); same directory holds `geometry.in`, `aims.out`, and `band100*.out`.

Common executed settings: FHI-aims version220429, commit1a4f1d7ce; `xc hse06 0.11`, `hse_unit bohr`, `hybrid_xc_coeff 0.25`, `relativistic atomic_zora scalar`; geometry optimization `relax_geometry trm 0.005`, `relax_unit_cell full` with geometry constraints; no spin keywords and logs explicitly one spin channel. No SOC, magnetic-order comparisons, dispersion corrections, or explicit convergence-study protocol present in these controls. Do not assume any.

### SCF and DOS

No `sc_accuracy_*` or occupation-type parameters are explicitly supplied. FHI-aims uses defaults and modifies them based on system characteristics. Final electronic logs report initial density threshold 1.66667e−7 (sheet),2.82843e−6 (tubes),2.88675e−6 (armchair ribbons),2.94392e−6 (zigzag ribbons). Do not report a fabricated fixed energy convergence such as 10−6 eV. Initial Gaussian occupation width is0.01eV;240/252 final runs adjust to0.05eV and12 do not. Treat finite occupations as smearing, not evidence of metallicity by themselves.

DOS:−30 to30eV,10000 points;1D Gaussian width0.025eV;sheet generally0.05eV, except sheet x tension0 uses0.02eV. Band paths: sheet Γ–X–S–Y–Γ, generally80 points/segment (zero x tension150);1D axial Γ→BZ boundary,150 or200 points. **Three current-control metadata mismatches** (tubeA compression0 and tubeZ compression0/strain0) request200 points, but echoed executed controls say150 and stored bands match150 exactly. Endpoints are correct axial z; no directional mismatch exists.

### Basis settings

Carbon light: tier1 (`hydro 2p1.7`,3d6,2s4.9),l_hartree4,outer_grid302. Intermediate: tier1 plus first tier2 f (`hydro4f9.8`),l_hartree6,outer_grid434. Tight: full listed tier2 (additional3p5.2,3s4.3,5g14.4,3d6.2),l_hartree6,outer_grid434. Really-tight: same full tier2 orbital basis, l_hartree8,outer_grid590 and basis_dep_cutoff0. Thus it is inaccurate to call really-tight tier3/4. Hydrogen light includes2s2.1,2p3.5;intermediate adds1s0.85;tight/really-tight add2p3.7,2s1.2,3d7.0. Exact species blocks in `methods_controls.json`.

## Structural models

Zero-state final inputs (electronic calculation geometry, not necessarily HSE-relaxed):

| Model | Count | Period / lattice Å | Cartesian extent / vacuum notes |
|---|---|---|---|
| Sheet | C6 |a3.73532172,b4.48555813,c40.26250673|planar to numerical precision;normal vacuum≈40.26Å|
| Armchair tube | C48 |axial z3.75730167|x/y cell≈55.118Å,diameter≈11.55Å;image gap≈43.56Å|
| Zigzag tube | C48 |axial z4.51138547|x/y cell≈52.679Å,diameter≈9.584Å;image gap≈43.09Å|
| Armchair ribbon | C48H2 |axial y3.76052704|x cell77.918Å,full H-inclusive width36.905Å;image gap≈41.01Å;z cell50.017Å|
| Zigzag ribbon compression0 | C48H4 |axial y4.48547888|x cell71.487Å,width30.865Å;image gap≈40.62Å;z49.872Å|
| Zigzag ribbon tension0 | C48H4 |axial y4.48602446|slightly different and unconverged precursor;do not equate exactly to compression0|

Zero cell vectors show small shear, so use Euclidean vector lengths for actual strain. No chiral (n,m) index supplied; do not invent it. Model names describe construction/edge convention, not automatically the axial sheet direction. Raw counts correct the thesis counts.

## Deformation and constraints

Scripts read **fractional** coordinates and preserve them while changing one Cartesian component of a lattice vector. This affinely strains positions initially; positions subsequently relax. Do not describe an ASE `scale_atoms=False` Cartesian-only operation. Source is e.g. `AIMS-run/compress/Compress-x/aims-compress-x.py`, `.../nanotubes/armchair/compression/aims-compress-armchair.py`, `.../ribbons/zigzag/strain/aims-strain-zigzag.py`.

Sheet deformation fixes applied lattice vector and vacuum vector, leaves transverse in-plane vector free. One-dimensional deformed PBE-light inputs generally fix all three lattice vectors and relax atoms. Cross-sectional shape/ribbon width can change via ionic coordinates. Zero cells initially free periodic direction and in some cases unconstrained vacuum vectors; final cells above are actual outputs, not nominal initial cell sizes. Cannot claim stress-free globally optimized geometry or mechanical stability from this constraint setup.

Script references differ from final zero-label cells:

| Model | Script reference Å | Nominal+14% actual strain | Nominal−14% actual strain |
|---|---:|---:|---:|
| Sheet x |3.73519895|+13.99625%|−14.00283%|
| Sheet y |4.48579135|+14.00593%|−13.99553%|
| Tube A |3.7532274515|+13.87636%|−14.09326%|
| Tube Z |4.5085515000|+13.92839%|−14.05402%|
| Ribbon A |3.75632761|+13.87269%|−14.09604%|
| Ribbon Z |4.45129762|+13.11795%|−14.65536%|

Use ε=(|L|/|L0|−1) from final electronic input, separately by branch, or explicitly call directory labels **nominal** deformation. Zigzag-ribbon nominal+1% is only+0.21864% actual. A branch's zero may need renewed relaxation; recalibrating the axis does not fix missing force convergence.

## Claim boundaries / author tasks

1. Describe final 1D method honestly as HSE06//PBE-light. Author should confirm intentional geometry choice and whether tight-basis geometry/band convergence changes the proposed transition thresholds. More elaborate archived stages cannot justify a convergence claim when final bands use light geometry.
2. Confirm/repair four zigzag-ribbon tension precursors and restore provenance of +1% final input. Flag these points and the branch zero-reference until resolved. Final normal electronic termination does not substitute for force convergence.
3. Report actual geometry strain and specific size; avoid general chirality-only conclusions from one width/diameter per model.
4. Do not infer magnetic ground state from spin-unpolarized runs, particularly ribbon edges; no spin comparisons are available.
5. Do not infer mechanical/dynamical stability or critical failure strain from survival of a short periodic-cell relaxation. Long-wavelength buckling/reconstruction, phonons, molecular dynamics and stress/elastic analyses were not established by this dataset.
6. For 2D, high-symmetry-path separation is not a certified full-zone global gap. For 1D, path covers axial half-zone under nonmagnetic time reversal; numerical convergence still matters near zero.
7. Use electron-count band indices:sheet18,tube144,ribbonA145,ribbonZ146 (all-electron,neutral,spin-unpolarized). Occupation thresholds are unreliable with0.05eV Gaussian smearing.
8. Three zero-state input point-count edits are benign provenance discrepancies resolved by output-echoed controls. Preserve original exact executed parameter records for reproducibility.

## Files generated for integration

* `methods.tex`: complete draft Methods with references compatible with `overleaf/references.bib`.
* `methods_controls.json`: representative0 and14% control blocks/species.
* `methods_geometries.json`: exact zero lattice vectors,count,width,geometry paths.
* `methods_strain_map.json`: representative nominal/actual strain values.
* `methods_geometry_lineage.json`: exact geometry-array match for all252 points.
* `methods_log_audit.json`: final geometry echoes,normal termination,spin,SCF default,smearing,precursor convergence/max force for all252 points.
* `audit_methods_logs.py`: reproduction of log audit.
