# Mulliken population-analysis reference and implementation evidence

**Verified reference:** R. S. Mulliken, *Electronic Population Analysis on LCAO–MO Molecular Wave Functions. I*, **The Journal of Chemical Physics 23**(10), 1833–1840 (1955). DOI: **10.1063/1.1740588**. Published 1 October 1955; the January date on the publisher page is the received date, not publication.

Original publisher record: https://pubs.aip.org/aip/jcp/article/23/10/1833/76789/Electronic-Population-Analysis-on-LCAO-MO (web `turn74search0`, opened `turn75view0`, lines 0–30). DOI content negotiation independently confirmed every field; the raw record is `mulliken_reference_metadata.json`. An institutional copy of the original paper is at https://www.chem.uci.edu/~unicorn/old/H2A/handouts/PDFs/Mulliken.pdf (`turn74view1`).

Use key `Mulliken1955` for the population-analysis concept. The original paper partitions LCAO electronic populations among atoms/orbitals and distinguishes gross atomic populations from overlap populations. It does not establish that a contemporary atom-projected frontier contribution is a positive probability or a bond order. Avoid conflating negative overlap populations with negative atom-total contributions; those are different partitions.

For the FHI-aims implementation, https://www.fhi-aims.org/uploads/manual/Ch3/S56.html (`turn75view1`; also `turn72search0`, `turn72search20`) distinguishes `Mulliken.out` from path-resolved `bandmlk*.out`. Its `mulliken` entry warns that the partition depends on basis overlap. The `band_mulliken` entry describes atom totals and angular-momentum channels and gives unit normalization per non-SOC state. The raw archived files independently establish unit normalization for the present SCF-state output; no new calculation is implied.

## Notes sent to numerical_audit

- Representative canonical armchair-tube zero-tension data: 24 SCF k points/full BZ, versus 150 half-zone dense-path points. For bands 144/145, atomic totals sum 0.99995–1.00005 independently of occupation. At Gamma, raw eigenvalues −3.99029/−3.88770 eV match dense-path energies 0.66155/0.76415 eV after subtracting the final Fermi energy −4.65184268 eV. Check the corresponding UUIDs, common-k energies and normalization for all newly used records.
- Average complete degenerate state subspaces at a fixed k before attributing atomic character. The sum over a complete subspace is invariant under unitary rotations within it; an individual member need not be. A chosen near-degeneracy tolerance is a numerical analysis convention and should be reported and tested for the selected examples. If the degeneracy straddles bands n/n+1, its combined character cannot be split uniquely into valence and conduction character.
- Total-atom and partial-angular-channel negativity are separate checks. The representative frontier atom totals are nonnegative, while partial-l entries reach −9×10^−5. The l=1 channel sums all p magnetic components and does not resolve pi/sigma character.
- Keep occupation numbers and k-point integration weights separate from normalized individual-state contributions. Occupation weighting would answer an electron-population question; it is inappropriate for comparing an empty conduction frontier state with an occupied valence state.
- Use disjoint geometry-defined atom classes when reporting additive group contributions. For a carbon-only analysis, report the carbon fraction before conditional normalization, and retain hydrogen contributions separately.
- Signed Mulliken-weighted ECN is a descriptive signed moment, not a physical expectation or necessarily an average within the ECN range. Do not silently clip or absolute-normalize negative entries. For already unit-normalized atomic weights, define negative mass eta=sum max(−q_i,0). Its signed ECN moment differs from the positive-part-renormalized moment by at most eta times the ECN range (direct algebra).

No manuscript or main bibliography files were edited.
