# Band-edge competition on the archived strain paths

## Completed scope and files

The exact declared band paths of all **252 canonical final electronic calculations** were re-read. The number and ordering of segments follow the executed-route audit in `canonical_band_runs.csv`; the aggregate SHA256 of the included files agrees with that audit for every run. The analysis excludes 280 undeclared stale files, rather than globbing all band outputs in a directory.

Created files:

- `overleaf/scripts/analyze_band_competition.py`
- `overleaf/data/band_competition_summary.csv`: 252 rows with global sampled extrema, minimum same-k separation, location labels, fractional k coordinates, classification and a Γ-referenced decomposition.
- `overleaf/data/band_competition_endpoints.csv`: Γ/X/S/Y endpoint comparisons for sheets and Γ/Z for 1D structures, all expressed as within-geometry energy differences.
- `overleaf/data/band_competition_segments.csv`: extrema and minimum direct separation of each declared path segment.
- `overleaf/data/band_competition_local_extrema.csv`: sampled interior maxima of band n and minima of band n+1; no fitting or orbital-character tracking.
- `overleaf/data/band_competition_switches.csv`: endpoint/segment or classification changes bracketed by successive archived strains; no interpolated critical strains.
- `overleaf/data/band_competition_frontier.npz` and `band_competition_manifest.json`: exact n−2 through n+3 energies, occupations, fractional k, segment identity and original row numbers for every run, with source hashes and definitions. The cache is 3,157,437 bytes (3.01 MiB). Existing `frontier_bands.npz` was not modified.

Reproduce without the large repository:

```bash
python scripts/analyze_band_competition.py
```

Reimport from the verified source snapshot:

```bash
python scripts/analyze_band_competition.py --repo /path/to/repo
```

The optional switches `--canonical PATH` and `--output-dir PATH` are supported. NumPy and the Python standard library suffice. The geometry-convergence flags are inherited from the included `shape_geometry.csv`.

## What the analysis establishes

The nonmonotonic gaps can be resolved into **competition between sampled band extrema**, beyond a descriptive correlation with bond diversity. A local direct gap can increase while the global sampled separation decreases because another maximum of the lower frontier band overtakes the original one. The data establish this energy competition; they do not identify the orbital/bonding character of the competing states.

For each geometry, with n=Ne/2 and Γ as a common reference, define

\[
\Delta_{\mathrm{path}}=\Delta_\Gamma-P_v+P_c,
\qquad
P_v=\max_k E_n(k)-E_n(\Gamma),
\quad
P_c=\min_k E_{n+1}(k)-E_{n+1}(\Gamma).
\]

Here ΔΓ=E(n+1,Γ)−E(n,Γ), Pv≥0 and Pc≤0. All quantities are energy differences **within the same geometry**. They are invariant to an arbitrary common energy shift and do not require vacuum alignment between strain states. This identity holds numerically for all 252 runs.

The term Z denotes the generic 1D zone edge, with reduced axial k=0.5. In the archived ribbon cells the axis is y; in tube cells it is z. This notation does not inherit ambiguous historical Γ–X/Γ–Y plotting labels.

## 1. Sheet x tension: Y-to-X valence competition overturns a growing Γ gap

| Nominal tension (%) | Actual strain (%) | Lower-frontier maximum | Upper-frontier minimum | ΔΓ (eV) | Pv (eV) | Δpath (eV) |
|---:|---:|---|---|---:|---:|---:|
| 7 | 6.996483 | Y | Γ | 0.15048 | 0.20188 | −0.05140 |
| 8 | 7.996450 | Y | Γ | 0.29777 | 0.20583 | +0.09194 |
| 9 | 8.996418 | X | Γ | 0.41733 | 0.27418 | +0.14315 |
| 10 | 9.996385 | X | Γ | 0.52813 | 0.43306 | +0.09507 |
| 11 | 10.996352 | X | Γ | 0.62963 | 0.59388 | +0.03575 |
| 12 | 11.996319 | X | Γ | 0.71672 | 0.76113 | −0.04441 |
| 13 | 12.996286 | X | Γ | 0.81404 | 0.91466 | −0.10062 |
| 14 | 13.996253 | X | Γ | 0.91125 | 1.06079 | −0.14954 |

Pc=0 throughout this interval: Γ remains the sampled upper-frontier minimum. At nominal 8%, E_n(X)−E_n(Y)=−0.09099 eV; at 9% it is +0.06363 eV. Thus the maximum changes from Y to X between these sampled strains. Beyond the nominal 9% gap peak, the X maximum rises relative to E_n(Γ) faster than the Γ direct gap grows. By nominal 12%, this competing maximum exceeds E(n+1,Γ), restoring sampled overlap despite a 0.71672 eV direct gap at Γ.

The positive candidates at nominal 8–11% are indirect on the stored path. The evidence does not locate the exact Y/X exchange or gap-closure strain, nor does it establish a full 2D Brillouin-zone gap.

## 2. Armchair ribbon tension: Γ-to-Z valence exchange changes direct to indirect response

| Nominal tension (%) | Actual strain (%) | Maximum / minimum location | ΔΓ (eV) | Pv (eV) | Pc (eV) | Δpath (eV) |
|---:|---:|---|---:|---:|---:|---:|
| 5 | 4.882744 | Γ / interior | 0.01335 | 0.00000 | −0.01270 | +0.00065 |
| 6 | 5.881628 | interior / interior | 0.01391 | 0.00857 | −0.00301 | +0.00233 |
| 7 | 6.880511 | Γ / Γ | 0.05606 | 0.00000 | 0.00000 | +0.05606 |
| 8 | 7.879394 | Γ / Γ | 0.15123 | 0.00000 | 0.00000 | +0.15123 |
| 9 | 8.878277 | Γ / Γ | 0.26788 | 0.00000 | 0.00000 | +0.26788 |
| 10 | 9.877161 | Z / Γ | 0.39766 | 0.01140 | 0.00000 | +0.38626 |
| 11 | 10.876044 | Z / Γ | 0.50979 | 0.16902 | 0.00000 | +0.34077 |
| 12 | 11.874927 | Z / Γ | 0.61483 | 0.32030 | 0.00000 | +0.29453 |
| 13 | 12.873811 | Z / Γ | 0.72140 | 0.46745 | 0.00000 | +0.25395 |
| 14 | 13.872694 | Z / Γ | 0.82919 | 0.60857 | 0.00000 | +0.22062 |

The Γ gap is direct on the sampled path at nominal 7–9%. The zone-edge lower-frontier energy changes from 0.14017 eV below E_n(Γ) at nominal 9% to 0.01140 eV above it at 10%. That exchange makes the sampled maximum indirect at the gap peak. At larger strain the Γ direct gap still grows, but the zone-edge maximum rises faster relative to E_n(Γ), reducing the global separation to 0.22062 eV at 14%.

The tiny positive values at 5–6% arise from sampled near-Γ extrema and require k-sampling/convergence checks before being called robust semiconductor gaps. The 14% state remains positive; this particular interval demonstrates a declining gap, not complete closure.

## 3. Zigzag ribbon compression: endpoint exchange is followed by interior pockets

| Nominal compression (%) | Actual strain (%) | Maximum / minimum location | ΔΓ (eV) | Pv (eV) | Pc (eV) | Δpath (eV) |
|---:|---:|---|---:|---:|---:|---:|
| 4 | −4.731561 | Z / Γ | 0.33591 | 0.50785 | 0.00000 | −0.17194 |
| 5 | −5.723941 | Z / Γ | 0.29520 | 0.30877 | 0.00000 | −0.01357 |
| 6 | −6.716320 | Z / Γ | 0.22478 | 0.16780 | 0.00000 | +0.05698 |
| 7 | −7.708700 | Z / Γ | 0.13720 | 0.02179 | 0.00000 | +0.11541 |
| 8 | −8.701079 | Γ / Γ | 0.02538 | 0.00000 | 0.00000 | +0.02538 |
| 9 | −9.693459 | interior / interior | 0.08588 | 0.05543 | −0.03020 | +0.00025 |
| 10 | −10.685839 | interior / interior | 0.15269 | 0.07645 | −0.06601 | +0.01023 |
| 11 | −11.678218 | interior / interior | 0.16002 | 0.02944 | −0.11711 | +0.01347 |
| 12 | −12.670598 | Γ / interior | 0.16513 | 0.00000 | −0.16761 | −0.00248 |
| 13 | −13.662977 | Γ / interior | 0.17398 | 0.00000 | −0.22404 | −0.05006 |
| 14 | −14.655357 | Γ / Z | 0.20263 | 0.00000 | −0.29472 | −0.09209 |

E_n(Z)−E_n(Γ) changes from +0.02179 eV at nominal compression 7% to −0.13434 eV at 8%. The maximum therefore transfers from Z to Γ, and the stored 8% gap is direct. At 9% both extrema lie at the same sampled interior point, k_axial=0.0226131, producing only a 0.00025 eV direct separation. This is a near-touching numerical candidate, not evidence of an accurately resolved physical gap.

At 10–11% the two extrema occupy nearby but different interior samples. At 12% the maximum is back at Γ, whereas the minimum is at k_axial=0.0502513; it lies 0.16761 eV below E(n+1,Γ), enough to exceed the 0.16513 eV Γ direct gap and restore overlap. The interior minimum shifts to k_axial=0.0577889 at 13%; by 14%, the global sampled minimum is at Z. Endpoint energies alone would miss this intervening pocket competition.

## Suggested interpretation for the manuscript

The strongest supported electronic explanation is: **strain changes the relative energies of competing frontier-band extrema, so the largest same-k separation and the smallest global sampled separation need not evolve together.** In the sheet and armchair ribbon, a rising remote lower-frontier maximum limits a growing Γ gap. In the compressed zigzag ribbon, endpoint exchange is followed by competing near-Γ and zone-edge minima. These results explain the observed nonmonotonic sampled separations in k-space and show why one structural diversity scalar cannot determine the gap universally.

This is not a demonstration that any specific ring family or bond controls a particular orbital. The analysis uses band eigenvalues and fixed index ordering; orbital projections, wavefunction-overlap tracking or an explicit electronic model would be needed for that stronger attribution. No deformation potential, absolute band alignment, transport coefficient, effective mass or optical transition is inferred.

## Validation and interpretation limits

- Signed path separations and minimum direct separations match all 252 canonical results with **zero numerical difference**; primary VBM and CBM fractional k coordinates also match exactly.
- The aggregate included-band hash matches the executed-route canonical audit for every run. Stale higher-numbered segments are excluded.
- Repeated path vertices have zero energy spread at the stored precision.
- Adding 17.123456789 eV uniformly to all cached energies leaves every reported energy difference invariant, with maximum discrepancy 6.55×10⁻¹⁵ eV.
- The Γ decomposition identity is verified for every run.
- A cache-only rerun produced byte-identical summary, endpoint, segment and local-extrema CSVs.
- An independent audit re-read six raw endpoint comparisons across the three focused branches. Sheet X−Y differences at nominal 8/9%, armchair-ribbon Z−Γ differences at 9/10%, and zigzag-ribbon Z−Γ differences at compression 7/8% agreed with the tables to better than 10⁻¹⁶ eV.
- Direct/indirect labels describe the archived sample grid. Tiny positive values are flagged with an explicit |Δpath|≤0.01 eV descriptor; this threshold is not an uncertainty estimate.
- The full zigzag-ribbon tensile branch retains its provisional-reference flag. The three focused branches above use verified precursor references, but their electronic classification is still conditional on numerical convergence and the sampled non-spin-polarized solutions.

No new supplementary figure was added: the endpoint offsets and Γ decomposition are ready for the root agent's integrated main-figure design.
