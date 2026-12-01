# Bond geometry analysis: completed and independently checked

## Scope and reproducibility

- All252 final geometry.in inputs are analyzed without new electronic-structure calculations. Exact original text, cell, fractional coordinates and species are cached in bond_geometry.npz; bond_geometry_manifest.json preserves original source path and SHA256. Atom IDs retain original file order.
- Run python scripts/analyze_bond_geometry.py from the extracted Overleaf package to regenerate the descriptors entirely from the bundled geometry cache; --repo PATH reimports original inputs. Only NumPy and the Python standard library are required.
- The compact input cache is approximately12.2MiB, compared with the full multigigabyte calculation repository. Some input geometry files contain extensive non-coordinate content, retained verbatim to preserve exact provenance.

## Definitions

- Reference C-C edges are explicitly image-indexed contacts shorter than1.80Å in each loading branch zero-state geometry; they are never deduplicated merely by atom pair. Subsequent values track the same edges after periodic fractional unwrapping. Physical periodic axes are sheet x/y or the one-dimensional axis; vacuum directions are not treated as periodic images.
- CV=100*population standard deviation(d)/mean(d). Bond-strain diversity=population standard deviation[100*(d/d0−1)]. Orientation groups use squared cosine to the zero-state loading direction: axial≥0.75, transverse≤0.25, oblique between.
- The fixed-reference carbon-only iterative Hoppe mean begins at d_min and iterates dbar=sum(d*w)/sum(w), w=exp[1−(d/dbar)^6], to absolute tolerance1e−12Å. ECN=sum(w) using the converged mean. All252 calculations converge; maximum17 iterations.
- Carbon edge/interior classes are zero-state carbon degree2/3. Hydrogen neighbors are excluded from carbon ECN, but included as the third reference σ-neighbor for edge-carbon POAV pyramidalization.
- POAV angle is the absolute angle away from90° between a reference σ-neighbor direction and the equal-angle π-axis normal to differences of the three unit bond vectors. It is a geometric pyramidalization measure, not an electronic orbital or hybridization calculation.
- New contacts and long inherited edges are reported separately at the explicit geometric threshold1.85Å. They are not claims of new chemical bonds or bond rupture.
- Rings are chordless, simple, zero-winding4/6/8-member cycles on the explicit lifted reference graph, reduced by translations/rotation/reversal. Ring identities remain the baseline ones even after strong distortions.
- bond_summary.cc_angle_change_rms_deg averages all unordered local C-C vector-pair angles: three per interior carbon and one per carbon edge. reference_ring_angle_change_rms_deg instead averages all vertices of all retained4/6/8 rings. The latter is the exact ring-size/count-weighted combination of ring-family RMS values.

## Validations

- Reference graph and ring counts: sheet6C/9edges/(1,1,1 rings); each tube48C/72edges/(8,8,8); armchair ribbon48C/71edges/(8,8,7); zigzag ribbon48C/70edges/(7,8,7). All Euler face counts and three σ-neighbor carbon counts pass.
- Longest baseline reference edge is1.500Å; nearest excluded carbon contact is at least2.044Å. The same graphs are recovered for cutoffs1.60 and2.00Å in every branch.
- Zero-reference bond-strain, angular and ECN changes are exactly zero. Artificially translating individual atoms by random integer lattice vectors leaves bond metrics unchanged to floating-point precision. Uniform scaling leaves ECN unchanged and scales weighted bond length proportionally.
- Independent image-node graph/ring enumeration and bisection solution of the ECN fixed-point equation reproduce7 representative baseline/peak/endpoint cases: worst scalar difference6.55e−13, worst ring-metric difference2.84e−14. See bond_independent_validation.json.
- Four zigzag-ribbon tensile states0,1,3,4 are individually marked precursor_force_provisional. All21 states in this branch carry reference_geometry_provisional because their relative descriptors inherit the unconverged zero geometry.

## Principal branches: baseline, gap peak, nominal14%

| Model/loading | Nominal % | Actual % | Δpath eV | Mean C-C Å | CV % | Ring-angle RMS ° | Mean fixed ECN |
|---|---:|---:|---:|---:|---:|---:|---:|
| sheet x strain | 0 | 0.00000 | -1.30998 | 1.423003 | 1.723896 | 0.000000 | 2.973612 |
| sheet x strain | 9 | 8.99642 | 0.14315 | 1.471231 | 5.372856 | 3.721488 | 2.748084 |
| sheet x strain | 14 | 13.99625 | -0.14954 | 1.504065 | 7.549343 | 5.261731 | 2.539228 |
| ribbons armchair strain | 0 | 0.00000 | -1.24510 | 1.433695 | 1.749570 | 0.000000 | 2.933416 |
| ribbons armchair strain | 10 | 9.87716 | 0.38626 | 1.487996 | 5.589659 | 4.040773 | 2.692467 |
| ribbons armchair strain | 14 | 13.87269 | 0.22062 | 1.514822 | 7.482037 | 5.222469 | 2.511965 |
| ribbons zigzag compression | 0 | 0.00000 | -0.49973 | 1.433566 | 2.175386 | 0.000000 | 2.875895 |
| ribbons zigzag compression | 7 | -7.70870 | 0.11541 | 1.407520 | 3.691305 | 5.009317 | 2.808981 |
| ribbons zigzag compression | 14 | -14.65536 | -0.09209 | 1.387894 | 4.484459 | 10.366089 | 2.759660 |

The three principal gap maxima show no new contacts below1.85Å and no inherited edges above1.85Å. Their changes in ECN therefore quantify unequal bond lengths on unchanged reference connectivity, not a reduction in the number of carbon neighbors.

## Ring-specific changes at the three gap maxima

| Model | Ring size | Mean bond strain % | Bond-strain dispersion % | RMS angular change ° |
|---|---:|---:|---:|---:|
| sheet x strain | 4 | 4.133290 | 7.355156 | 0.000002 |
| sheet x strain | 6 | 1.040079 | 3.013651 | 4.992901 |
| sheet x strain | 8 | 4.757248 | 3.968821 | 3.530514 |
| ribbons armchair strain | 4 | 4.554403 | 7.926518 | 0.045119 |
| ribbons armchair strain | 6 | 1.290745 | 3.299262 | 5.428130 |
| ribbons armchair strain | 8 | 5.206824 | 4.346988 | 3.794313 |
| ribbons zigzag compression | 4 | -1.101772 | 3.316545 | 0.093219 |
| ribbons zigzag compression | 6 | -2.487249 | 1.270380 | 6.594127 |
| ribbons zigzag compression | 8 | -1.438159 | 2.462257 | 4.676891 |

Square-ring angle changes remain almost zero at the principal peaks, despite strong differences between bond stretches. Hexagons and octagons accommodate larger angular changes. This establishes distinct geometric accommodation patterns; it does not by itself identify which orbitals move the band edges.

## Interpretation boundaries

- CV and angular distortion generally keep growing after the sampled gap maximum. The sheet gap closes again while bond-length dispersion increases. Geometry descriptors should therefore not be described as monotonic gap controls or causal electronic mechanisms.
- Hoppe ECN with self-normalized distances is scale-invariant: uniform stretching of a preserved neighbor environment can leave ECN unchanged. Conversely, bond-length inequality can lower ECN without losing any neighbors. Always discuss it alongside actual lengths and tracked connectivity.
- Edge and interior ECN must remain separate when comparing ribbons: carbon-degree2 edges have lower carbon-only values by construction, and the two ribbon models have different edge fractions.
- At highly distorted endpoints, fixed-reference ECN/POAV describe inherited neighbors; new contacts are separately tabulated. For the buckled zigzag ribbon at−20%, a fixed-reference ECN near2.816 coexists with new geometric contacts, so ECN is not the actual coordination count.
- The descriptor sweep is deterministic and strain-confounded. No inference from treating atoms or strain points as independent experimental replicates is appropriate; use descriptive per-branch relationships only.
