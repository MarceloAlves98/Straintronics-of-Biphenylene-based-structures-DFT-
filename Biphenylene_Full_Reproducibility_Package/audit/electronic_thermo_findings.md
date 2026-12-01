# Frozen-spectrum electronic thermodynamics

## Scope and mathematical definition

The analysis covers **all 168 canonical one-dimensional calculations**, using the complete declared Gamma–Z band files:144 paths with 200 points and 24 paths with 150 points. These are full-index eigenvalue spectra, not the six-state Mulliken population subset. The original 24-point SCF energy grids provide a separate resolution comparison. Sheet symmetry-line paths do not constitute a two-dimensional Brillouin-zone quadrature and were not used.

The nonmagnetic spin-degenerate band spectrum is held fixed. Nonmagnetic time reversal permits integration over Gamma–Z with the half-zone measure normalized to one. There is **one factor of 2 for spin**, and no additional time-reversal degeneracy factor. All168 original SCF spectra satisfy E(k)=E(−k) exactly at their printed precision.

Let x span the normalized half zone [0,1], and let f=1/[1+exp((E−mu)/(kB T))]. The chemical potential solves2 sum_n integral f_n dx=Ne at each temperature. Entropy is S/kB=−2 sum_n integral[f ln f+(1−f)ln(1−f)]dx. With Mj=2 sum_n integral(E−mu)^j f(1−f)dx, the fixed-electron-number heat capacity is C/kB=[M2−M1²/M0]/(kB T)². The implementation evaluates the equivalent positive weighted variance to avoid cancellation.

Each geometry and each integration scheme has its **own exact fixed-N T=0 reference**, filled globally by energy, including overlapping bands. We report DeltaU_band(T)=U_band(T)−U_band(0) and DeltaF_band=DeltaU_band−T S_el. These are excitation/free-energy corrections to the frozen one-electron spectrum, not absolute DFT total energies or full material free energies.

The temperature grid is 50–800 K in 50 K increments. The normalized band curves are linearly interpolated between the stored points. FD particle integrals on each linear segment are analytic. Numerical entropy, energy and heat-capacity integrals use adaptive energy subdivisions no wider than 4kB T, split at the zero-temperature chemical potential, and 16-point Gauss–Legendre integration. 8-point comparison is performed at 50, 300, 600, 800 K for every geometry. Thermal integration reaches 32kB T beyond the finite-T chemical potential; for semiconductors it also reaches 32kB T beyond both band edges.

Two numerical details matter for the activated low-T regime. Charge neutrality is evaluated as conduction-index electrons minus valence-index holes, an algebraic rearrangement valid also for metals, instead of subtracting two large electron counts. Excitation energies use stable electron/hole populations relative to the globally filled T=0 spectrum, instead of subtracting two large band energies. These avoid a spurious chemical-potential plateau or roundoff-generated thermal energy in gapped systems.

## Compact reproducibility and verification

`electronic_thermo_cache.npz` is **4,056,138 bytes** and retains 17–31 complete sorted band IDs per path, chosen to intersect mu0±3eV, together with exact frozen-below band/electron counts. Entire dispersions are retained for each chosen band, preserving possible crossings and extrema. The manifest records original source paths, SHA256 hashes, band IDs, normalization and reference metadata. The reference source files themselves contain288 states for nanotubes and292/296 for ribbons.

Against the complete raw spectra at 800 K, maximal cache differences across 168 runs are1.98e−15eV/cell inDeltaU,1.04e−14eV/cell inDeltaF,1.27e−13kB/cell inS and1.13e−13kB/cell inC. A conservative bound on the total number of thermally excited omitted electrons is below **1.79e−16 per cell at every reported temperature**. The compact cache therefore introduces negligible numerical error over the chosen temperature interval.

The maximum chemical-potential electron residual is 6.80e−13 electrons/cell; the maximum zero-T count residual is 3.81e−13. The largest GL8–GL16 differences across 672 checks are:

| Quantity | maximum absolute difference |
|---|---:|
| S |1.38e−11 kB/cell|
| C |2.61e−10 kB/cell|
| DeltaU |6.10e−14 eV/cell|
| DeltaF |4.05e−15 eV/cell|

An independent raw-band GL64 implementation checked metallic AR0, gapped AR10 and ZRcompression7 at 300/800 K, and the strongly activated AR10 case at 50 K. It also checked C=dU/dT=T dS/dT and −dF/dT=S with small independent temperature increments. The raw-band results and production implementation agree within their numerical precision. For example, AR10 at 50 K gives mu−mu0=0.00253085509661eV, S=9.36075415469e−20kB/cell, C=4.16545092881e−18kB/cell, DeltaU=3.94642753066e−22eV/cell andDeltaF=−8.68093761345e−24eV/cell. These exceedingly small values are numerically reproducible but should not be interpreted as experimentally precise predictions from an untested electronic gap.

A cache-only run reproduced the main results, quadrature checks and sampling-sensitivity CSV files byte for byte. The source repository is not needed for regeneration; the compact thermal cache and the pre-existing all-state Mulliken energy cache supply all required eigenvalues.

## Sampling sensitivity and display policy

Three comparisons are distinct: (i)GL8 versusGL16 tests numerical integration of the same piecewise-linear spectrum; (ii)retaining every second or fourth stored path point tests interpolation sensitivity; (iii)the original 24-point SCF grid tests a much coarser, discrete BZ estimate. Neither decimation nor the SCF comparison can prove convergence beyond the stored150/200-point paths or rule out unresolved curvature/narrow pockets. No new k points, self-consistent calculation or structural relaxation were calculated.

For reporting, the descriptive screen is a difference below max(5% of the full-path magnitude,1e−5kB/C) for S or C, and max(5%,1e−4meV/C) forDeltaF. The absolute floor avoids meaningless relative errors for negligibly small activated values. **This screen is not a statistical confidence interval or rigorous error bound.** The tables preserve both the raw differences and screen results.

For the two plotted principal ribbon branches, nominal 0–14%:

- Full versus half path: S fails 7/480 cells, C fails 6/480, DeltaF fails 15/480. All S/C failures occur at 50 or 100 K; allDeltaF failures occur at or below 200 K. Thus every principal-branch S/C value from 150 K upward passes this internal screen; allDeltaF values from 250 K upward pass.
- Full versus quarter path is more sensitive: 39 S, 44 C and 77 DeltaF cells fail. All principal S/C values from 400 K upward pass; allDeltaF values from 600 K upward pass. This is evidence that sparse decimation can remove important near-edge structure, not a basis for calling the full path independently converged.
- Original24-point discrete SCF spectra often disagree appreciably, including low-T residual entropy effects in metallic cases. They are not used as the principal thermal estimates.
- The six zero/peak/nominal14 cases all pass half-path S/C/DeltaF screens at 300 and 600 K. All six also pass quarter-path entropy screens at both temperatures. ZRcompression14 at 300 K fails quarter-path C/DeltaF screens; these are explicit in the supplied tables.

The principal entropy display masks exactly seven cells with a gray background: ARtension nominal 7% at100K; ZRcompression9% at 50 K;10% and11% at50/100K;12% at 50 K. C andDeltaF maps apply their own corresponding half-path screen. All numerical values, including masked ones, remain available in the results CSV.

## Principal numerical results

Units are kB per carbon atom for S and C, and meV per carbon atom for DeltaF. These quantities include the whole electronic cell, including hydrogen where present, and are divided by the carbon count; they are not carbon-projected thermal quantities. The temperature refers to FD reoccupation of a **fixed** spectrum and geometry.

| Ribbon loading | T(K) | S_el/NC | C_el/NC | DeltaF_band/NC(meV) |
|---|---:|---:|---:|---:|
| AR tension0% |300|0.01047199|0.010297|−0.135983|
| AR tension10% |300|0.0000213822|0.000156479|−0.0000605173|
| AR tension14% |300|0.000306|0.001228|−0.001372|
| AR tension0% |600|0.02078681|0.020684|−0.539920|
| AR tension10% |600|0.000846258|0.003149895|−0.008082745|
| AR tension14% |600|0.002228|0.004409|−0.032152|
| ZR compression0% |300|0.006461341|0.006629|−0.083030|
| ZR compression7% |300|0.002173420|0.004483058|−0.015207231|
| ZR compression14% |300|0.007127|0.004500|−0.105271|
| ZR compression0% |600|0.013645828|0.015821|−0.340085|
| ZR compression7% |600|0.006254272|0.007188198|−0.126284134|
| ZR compression14% |600|0.010966|0.007632|−0.340348|

Compared with their own zero-loading references, the gap-peak AR state suppresses electronic entropy by a factor **489.75 at 300 K** and 24.56 at 600 K; the ZR gap-peak state suppresses it by factors **2.973 and2.182**, respectively. The stronger AR suppression is consistent with its wider frozen-spectrum gap, while the two different spectra retain different near-edge DOS contributions.

The AR entropy minimum remains at nominal 10% at both300 and600K. The ZR minimum occurs at nominal 7% at 300 K but shifts to nominal 8% at 600 K: S/NC=0.00599901kB at8%, compared with0.00625427kB at7%. That ordering is preserved by half-path, quarter-path and SCF comparisons. At higher temperature the full near-edge spectrum matters, so the minimum entropy need not coincide exactly with the largest zero-T gap. **The band energies never change with temperature in this calculation; this shift is not band-gap renormalization.**

## Scientific boundaries

These results add a temperature-dependent electronic observable to the archived zero-temperature strain trends. They do not establish total heat capacity, thermal expansion, vibrational free energy, thermal mechanical stability, phase boundaries, thermoelectric performance, carrier mobility or transport coefficients. No phonons, electron–phonon interaction, finite-T density relaxation or temperature-dependent atomic structure is included. The archived eigenvalues come from the original Gaussian-smeared SCF potentials; FD postprocessing does not remove the dependence of those fixed potentials on their original numerical occupations. The resulting band thermal correction must remain distinct from the code's Gaussian entropy term and from a self-consistent finite-temperature DFT free energy.

Every zigzag-ribbon tensile row carries the existing provisional-reference flag; nominal 0, 1, 3, 4 also carry their individual precursor-force flags. High-strain reconstructed geometries are retained descriptively and are not promoted to equilibrium phases.

## Output files and standalone use

- `scripts/analyze_electronic_thermo.py`: full extraction, integration, numerical screens and figure generation. Run without arguments for cache-only regeneration; add `--repo /path/to/repo` to reimport raw declared paths; `--figures-only` redraws figures from the derived CSVs.
- `data/electronic_thermo_cache.npz`, `electronic_thermo_manifest.json`: 4.06 MB compact dispersions with source hashes and frozen-band metadata.
- `electronic_thermo_results.csv`: 168 geometries ×16 temperatures ×4 integration methods, 10,752 rows.
- `electronic_thermo_quadrature_validation.csv`: 672 GL8/GL16 checks.
- `electronic_thermo_k_sensitivity.csv`:full-minus-half/quarter/original-SCF differences and reporting screens.
- `electronic_thermo_display.csv`: 2,688 full-path rows with all screen flags and conservative omitted-electron bounds; plotting uses the actual strain column.
- `electronic_thermo_selected.csv`: 12 zero/peak/14 principal-ribbon rows at300/600K.
- `electronic_thermo_validation.json`, `electronic_thermo_standalone_validation.json`: numerical definitions and reproducibility checks.
- `figures/electronic_thermo_maps.pdf/png`: 3×2 principal-ribbon maps of S,C,DeltaF; gray masks apply the stated half-path screen.
- `figures/electronic_thermo_k_sensitivity.pdf/png`:entropy curves for the six zero/peak/14 ribbon cases comparing all four integration schemes.

## Suggested supplementary figure captions

**Frozen-spectrum electronic thermal response of the ribbons.** Electronic entropy(a,b), fixed-electron-number heat capacity(c,d), and thermal band free-energy correction(e,f), normalized by the number of carbon atoms, for armchair-ribbon tension(left) and zigzag-ribbon compression(right), nominal loading0–14%. Physical Fermi–Dirac occupations are applied to the stored band energies at fixed geometry; at each temperature the chemical potential conserves electron number. Piecewise-linear Gamma–Z integration uses a normalized half-Brillouin-zone measure and spin degeneracy2. White dotted lines identify the maximum zero-temperature sampled gap in each branch. Gray cells fail the full-versus-half-path descriptive sensitivity screen, defined by a difference exceeding both5% and1e−5kB/C for entropy/heat capacity, or both5% and1e−4meV/C for the free-energy correction. The values are electronic corrections to frozen spectra, not full material thermodynamic functions; no phonons or temperature-dependent bands are included.

**Sensitivity of electronic entropy to reciprocal-space sampling.** Entropy per carbon atom for the armchair ribbon at nominal tensile labels0,10,14%(a–c) and zigzag ribbon at nominal compression labels0,7,14%(d–f). Curves compare linear interpolation of the full stored Gamma–Z path, its every-second/every-fourth-point subsets with endpoints preserved, and a discrete sum over the original 24-point SCF grid. Every curve uses its own globally filled fixed-electron-number T=0 reference and a chemical potential solved independently at each temperature. The coarsening comparisons measure internal interpolation sensitivity and do not certify convergence beyond the stored band points.
