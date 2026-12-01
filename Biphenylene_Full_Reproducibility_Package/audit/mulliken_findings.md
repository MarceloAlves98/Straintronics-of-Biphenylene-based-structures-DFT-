# Frontier Mulliken analysis: audited findings

## Scope and provenance

The compact archive contains **171 canonical calculations**: all 168 one-dimensional runs (two tubes and two ribbons, tension/compression, nominal magnitudes 0–20%) and the only three canonical sheet Mulliken files, x tension 0, 1 and 2%. There are **no sheet Mulliken data at its gap maximum**. Each one-dimensional file contains the original 24-point full-zone SCF grid; the sheet files contain 576 SCF points. These are not the dense band-path populations.

All 171 runtime UUIDs agree with the corresponding final `aims.out`. The final independently printed first-k-point SCF eigenvalues agree exactly at printed precision; selected matching dense-band endpoint eigenvalues agree to at most **9.82e-6 eV** after subtracting the stored Fermi energy. The source files contain 5,771,010,816 bytes; the compressed array cache is 13,170,798 bytes. SHA256, original path, UUID, source size and origin are in `mulliken_manifest.json`.

One local source, armchair-ribbon tension11%, was empty. Its exact committed bytes were read using `git show HEAD:<path>` without modifying the repository. SHA256: `905aa15bd33340b9ee370d2a640854d38d9f25c5934074077f7d64281607f0f8`, 34,469,752 bytes. This source passes the same run-identity and eigenvalue checks.

## Definitions and limitations

- Fixed frontier indices are n=Ne/2 and n+1 for the non-spin-polarized all-electron runs. Occupation thresholds are never used to choose the valence/conduction candidates.
- The cache retains all SCF energies, occupations, fractional k coordinates and printed k weights. Atom-resolved total/l populations are retained for six base states n−2,…,n+3, expanded wherever necessary to include the **complete contiguous 1-meV near-degenerate cluster** of every base state at every k. This requires 6–10 cached states per calculation; the largest interpreted cluster has four states. All required clusters are complete.
- A cluster joins adjacent sorted eigenvalues separated by at most the stated tolerance, 0.1 or 1 meV. Its displayed population is the arithmetic average over the complete cluster. Near-degenerate averages are character summaries, not assertions of exact degeneracy. Sorted state indices are not adiabatically tracked wavefunctions.
- Mulliken populations are signed eigenstate contributions, not probabilities, occupied charges, or bond orders. No occupation multiplication, clipping, absolute-value conversion, normalization adjustment, inverse participation ratio, or signed-weighted geometric mean was used.
- l=0 and l=1 denote s and total p. The output does not resolve Cartesian p components and cannot establish π/σ character, transport, bonding/antibonding character, or a microscopic gap-opening mechanism by itself.
- Fixed-reference disjoint carbon classes use degree and 4/6/8 ring incidence of the zero-state periodic C–C graph. Edge/interior separation is degree2/degree3 in that carbon graph. Hydrogen is separate. Geometry summaries within each class are **unweighted site distributions** of ECN and C–C lengths. Ngroup/NC gives a class-size reference, not a physical expectation for an eigenstate.
- The entire zigzag-ribbon tensile series inherits its provisional unconverged zero geometry; individual nominal0,1,3,4 precursors are also flagged. These flags are propagated to every output.
- The independent source eigenvalue validation covers the printed first SCF k point and dense-path matching endpoints; the remaining SCF values are checked for replication across atom tables, not against an independent second calculation.
- No projected DOS was needed or calculated. The frontier-only population cache is not sufficient for a complete projected DOS.

## Numerical validation and signed weights

All 171 sources pass validation. The maximum eigenstate atom-total sum error is **1.6e-4**, within the bound from five-decimal printed populations; atomic l-sums also meet their print-rounding bounds. The maximum error when summing the disjoint class contributions back to the atom total is **5.55e-16**. Printed k weights sum to 0.99999936–1.00000008.

Negative atomic totals occur in **29 of 34,560 base-state/k records**, in six sources: sheet x tension0,1,2% and armchair-ribbon compression18,19,20%. The largest case is armchair compression18%, state148,k2: minimum atomic total −0.19809 and total negative atomic mass 0.31343. Negative l components occur in every source and in 15,518 base-state/k records. These values are retained and separately recorded. The principal ribbon 0–14% extrema/fixed-Γ/Z summaries have no negative atomic totals, but do have small negative l components.

An independent raw line parser reproduced every atom/l vector exactly for all four principal peak extrema (AR10% Z n145 and Γ n146; ZR7% Z n146 and Γ n147), and independently reproduced the AR10% Γ144/145 cluster average. A cache-only rerun reproduced all six generated CSV files **byte for byte**. The source repository is not required for regenerating the tables or figures from the package.

## Principal extrema and class character

All values below are complete 1-meV cluster averages. At the two gap peaks, each actual SCF frontier extremum is a singleton at both 0.1 and 1 meV. The extrema occur at the same endpoints as the dense band-path extrema. Populations below are signed contributions, not occupation-weighted charges.

| Ribbon/load | role | carbon p contribution | edge C total | H total | 6–8–8 class total | 4–6–8 class total |
|---|---|---:|---:|---:|---:|---:|
| AR tension0 | n maximum, Γ | 0.94866 | 0.00018 | 0.00000 | 0.02534 | 0.96734 |
| AR tension0 | n+1 minimum, Z | 0.93803 | 0.00074 | 0.00000 | 0.02756 | 0.93988 |
| AR tension10 | n maximum, Z | 0.94502 | 0.02270 | 0.00034 | 0.57785 | 0.39660 |
| AR tension10 | n+1 minimum, Γ | 0.92304 | 0.04076 | 0.00056 | 0.58796 | 0.36700 |
| AR tension14 | n maximum, Z | 0.94752 | 0.02516 | 0.00038 | 0.57326 | 0.39868 |
| AR tension14 | n+1 minimum, Γ | 0.92822 | 0.05016 | 0.00068 | 0.56226 | 0.38264 |
| ZR compression0 | n maximum, k∥=0.25 | 0.94443 | 0.03603 | 0.00064 | 0.06712 | 0.86265 |
| ZR compression0 | n+1 minimum, Γ | 0.92261 | 0.16405 | 0.00240 | 0.36090 | 0.31329 |
| ZR compression7 | n maximum, Z | 0.94496 | 0.01860 | 0.00028 | 0.03084 | 0.93712 |
| ZR compression7 | n+1 minimum, Γ | 0.91084 | 0.10136 | 0.00172 | 0.45112 | 0.33600 |
| ZR compression14 | n maximum, Γ | 0.94032 | 0.10052 | 0.00084 | 0.31588 | 0.37088 |
| ZR compression14 | n+1 minimum, Z | 0.92522 | 0.00858 | 0.00020 | 0.03668 | 0.95042 |

The omitted carbon contribution in the last two columns belongs to the other degree3 class and the separately shown degree2 edge. The displayed values sum to the normalized state total only when **all disjoint classes including H** are included.

### Essential distinction: moving extrema versus fixed-k character

The AR valence-maximum 6–8–8 contribution increases from 0.02534 at zero strain to 0.57785 at nominal10%. Most of this comparison reflects the relocation of the maximum from Γ (nominal0–9%) to Z (nominal10–14%). At **fixed Z, band145**, the 6–8–8 contribution is nearly unchanged: **0.57708, 0.57785, 0.57326** at nominal0,10,14%. At **fixed Γ, band146**, it changes substantially: **0.02381, 0.58796, 0.56226**. The fixed-Γ sorted n+1 state changes class character around nominal7%, which is consistent with state reordering/crossing but does not on its own establish an adiabatically followed orbital transfer.

The ZR fixed-Z n146 state remains predominantly on the 4–6–8 class across nominal0–14% (6–8–8 contribution0.04480→0.03084→0.03652 at0,7,14%). Its SCF maximum relocates from an interior k point initially to Z at nominal3–7%, then to Γ or nearby interior k points. The peak Γ n147 state has a substantial 6–8–8 contribution0.45112 and edge contribution0.10136; these are descriptive class signatures of a sampled eigenstate, not proof of geometric causality.

The 1-meV cluster of AR Γ n145 includes n144 at nominal8–14%; at nominal10% the splitting is0.32meV, so the 0.1-meV rule gives a singleton while the1-meV rule gives the doublet. The actual peak valence maximum at Z is a singleton, so the headline peak comparison is not changed by this sensitivity.

## Geometry classes at the peaks

The fixed classes contain AR edge2, other-degree3 4, 6–8–8 14, and4–6–8 28 carbon atoms; ZR counts are4,4,12,28, respectively. Both have48 carbon atoms. The other-degree3 classes are4–6 incidence for AR and6–8 incidence for ZR because their reference ring environment is truncated near the edge.

| Peak | class | N/48 | unweighted mean ECN | unweighted mean arithmetic C–C length (Å) |
|---|---|---:|---:|---:|
| AR tension10 | edge | 2/48 | 2.000000 | 1.443377 |
| AR tension10 | 6–8–8 | 14/48 | 2.999424 | 1.461663 |
| AR tension10 | other degree3 | 4/48 | 2.581172 | 1.499756 |
| AR tension10 | 4–6–8 | 28/48 | 2.604350 | 1.501607 |
| ZR compression7 | edge | 4/48 | 1.966485 | 1.381019 |
| ZR compression7 | 6–8–8 | 12/48 | 2.999723 | 1.382768 |
| ZR compression7 | other degree3 | 4/48 | 2.986337 | 1.394428 |
| ZR compression7 | 4–6–8 | 28/48 | 2.822253 | 1.422523 |

Thus the two peak frontier states in AR have strong6–8–8 class contributions despite that class containing14/48 carbon atoms; in ZR, the peak valence state is strongly4–6–8 while the Γ conduction candidate is mixed. These classes also have different distributions of fixed-neighbor bond-length equality. This supports a resolved structural/electronic comparison, but does not isolate a causal effect of ECN, ring type, or bond length.

## Reproduction and outputs

Run `python scripts/analyze_frontier_mulliken.py` from the Overleaf package for cache-only regeneration. To import originals anew, append `--repo /path/to/repo`. `python scripts/make_mulliken_character_sweeps.py` makes the supplementary character figure.

- `mulliken_frontier.npz`, `mulliken_manifest.json`: compact arrays and exact source provenance.
- `mulliken_availability.csv`: all252 canonical runs and source availability.
- `mulliken_states.csv`: six indexed base states at every SCF k, single-state contributions, complete-cluster metadata (34,560 rows).
- `mulliken_extrema.csv`: Γ/Z and SCF extrema, single/0.1meV/1meV variants (3,060 rows).
- `mulliken_extrema_atoms.csv`: complete1meV averaged per-atom/l contributions for selected roles and their local descriptors.
- `mulliken_group_geometry.csv`: unweighted geometry distributions and group counts for the disjoint reference classes.
- `mulliken_runs.csv`, `mulliken_validation.json`: validation, signed SCF index separation, and source-level summaries.
- `figures/mulliken_character_sweeps.pdf/png`: three rows (moving SCF n maximum, fixed Z n, fixed Γ n+1), two ribbon branches, nominal0–14%. Lines join stored results only. Increasing loading magnitude runs left to right; compression-axis values decrease accordingly. The figure groups the two morphology-specific other-degree3 classes under a shared descriptive label, and includes H so that all plotted group contributions sum to the state total.

NPZ keys use the manifest key prefix: `_energies_eV`, `_occupations`, `_kpoints`, `_kweights`, `_states_1based`, `_populations`, `_atom_ids_1based`. Population dimensions are `[k, cached_state, atom, component]`; components are total followed by l0,l1,… and missing higher-l channels are padded with zero. Atom indices preserve the original geometry ordering. The geometry archive `bond_geometry.npz` supplies exact source geometries/species independently of the repository.
