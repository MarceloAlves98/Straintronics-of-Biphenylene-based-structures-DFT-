# Independent review of the original thesis narrative

Source inspected: `thesis_source/source.zip`; extracted TeX and bibliography only into `thesis_source/text/`. This review concerns narrative provenance, geometry naming and scientific claims. Numerical recomputation is handled separately.

## Provenance and authorship

The source is a preliminary qualification/thesis draft, not a finished journal manuscript. The main results chapter is entitled *Resultados Preliminares e Discussões*, and the conclusion is *Conclusões Preliminares*.

`00/00-dados.tex` records:

- Title: *Da Rede Hexagonal ao Bifenileno: Modulação das Propriedades Eletrônicas por Deformação Mecânica em Estruturas de Carbono 2D*.
- Author: Marcelo Alves Ferreira.
- Supervisor: Prof. Dr. Cristiano Francisco Woellner.
- Institution: Universidade Federal do Paraná.
- Metadata year: 2023, although the bibliography includes a 2024 Chiraltube article and the repository includes 2025 workshop/poster paths. Do not treat the metadata year as a verified completion/publication date.
- Co-supervisor fields are blank. This source does not establish the complete journal author list, order, affiliations, contribution statement, corresponding author or funding acknowledgements.

No user coauthored Caldeira Rêgo reference was identified in the original `.bib`. Relevant references from the supplied Scholar profile must be verified independently rather than inferred from this thesis.

## Geometry and naming: preserve the distinction between width and axial direction

The explicit geometry construction in `Secoes/metodo.tex`, lines 213–277, is more reliable than the occasionally reversed labels in the results prose.

| Model or direction | Explicit source definition | Consequence |
|---|---|---|
| Sheet primitive vector a / x | About 3.75 Å before relaxation; edge called zigzag | Sheet `Strain-x`/`Compress-x` acts along a and is called zigzag strain in README |
| Sheet primitive vector b / y | About 4.52 Å before relaxation; edge called armchair | Sheet `Strain-y`/`Compress-y` acts along b and is called armchair strain in README |
| Zigzag-labelled ribbon | Unit cell replicated eight times along the zigzag/a direction to form the WIDTH; periodic direction is perpendicular | Its axial direction is inherited from sheet b, hence its band branch resembles sheet Γ–Y |
| Armchair-labelled ribbon | Analogous replication along armchair/b to form WIDTH; perpendicular direction periodic | Its axial direction is inherited from sheet a, hence its band branch resembles sheet Γ–X |
| Nanotubes | Hydrogen removed from ribbons; rolled about an axis parallel to the ribbon periodic direction; inherit ribbon labels | Tube labels should not be equated uncritically with sheet strain labels |

Sheet construction table lists a six-carbon Pmmm (No. 47) cell and fractional xy coordinates (0.807,0.839), (0.194,0.161), (0.807,0.161), (0.194,0.839), (0.500,0.658), (0.500,0.342), with z=0.500. These are construction coordinates, not the final relaxed input for every calculation.

The source does **not** explicitly report tube chiral vectors in the form (n,m), final diameters, or numerical ribbon widths in Å. Do not invent such indices. Use the archived geometries to report atom counts, axial period and directly measured widths/diameters; identify repository labels explicitly.

The thesis table gives atom totals Z ribbon 53, A ribbon 49, tubes 47 each. The methods-audit agent has independently counted the actual coordinates: Z ribbon C48H4=52, A ribbon C48H2=50, both tubes C48. Thus the thesis table must not be copied. Likewise nominal vacuum claims (20 Å transverse and 50 Å out of plane) disagree with actual final cells reported by the methods audit; use actual files.

## Original result claims and internal discrepancies

These values are claims of the thesis, **not yet endorsed as recomputed data**:

| Result | Thesis claim | Internal caution |
|---|---|---|
| All five unstrained structures | Metallic | Verify using full bands and occupations; finite broadened DOS is not by itself decisive |
| Sheet x/a/zigzag tension | Gap 0.143 eV at +9% | Captions, abstract and README consistent; body paragraph calls a both armchair and zigzag and reverses conclusion |
| Sheet y/b/armchair tension | Metallic; crossing moves toward Y | A shifted crossing alone does not establish transport properties |
| Both sheet compressions | Metallic | Figure caption for armchair compression ends by calling it zigzag: copy-edit error |
| Armchair ribbon tension | Gap 0.151 eV at +8% | Text mistakenly says metal-to-semimetal despite finite claimed gap |
| Zigzag ribbon compression | Gap 0.115 eV | Caption says 8% and even calls it stretching; body says 7%. Raw data must decide |
| Armchair tube tension | Gap 0.308 eV at +8% | Claimed isolated/brief gap; confirm window and nearby strain points |
| Other ribbon/tube cases | Mainly metallic, with crossing shifts | README additionally highlights a possible semimetal at zigzag-tube −12%, absent from the thesis conclusion |

The results chapter repeats several complete figure blocks, including duplicated labels. Early copies of the dimensionality-comparison captions are actually unrelated tube-compression captions. Use freshly written captions, not wholesale reuse.

The thesis presents only 0–14% although its workflow is described as extending to 20%. README explicitly says the thesis stopped at 14% because these were the most “Interesting” results. A journal paper should state the actual sampled range, include the complete supported series in supplementary data, and avoid presenting selected windows as an exhaustive strain phase diagram.

## Methods narrative: useful description but not authoritative input values

The original methods describe the following chain: PBE relaxation through increasing FHI-aims accuracy presets; HSE06-light geometry relaxation; HSE06 electronic structure at an intermediate preset. README clarifies that sheet electronic structure uses *tight* rather than *intermediate*. All these stages must be confirmed from `control.in` and output files because folder names are not proof of execution or settings.

Source claims a force threshold 0.005 eV/Å; tabulated meshes are 12×12×1 for sheet, 1×12×1 for ribbons and 1×1×12 for tubes. The text wrongly says 1D calculations use half as many points, despite the table retaining 12 points along the periodic direction. Raw input/output is authoritative.

Strain is described as increments of 1% of the original length, with the driven lattice component fixed and transverse/internal relaxation allowed. Its accompanying prose also describes repeatedly modifying the previously relaxed geometry, so reference lengths and realized strain must be checked in the scripts/coordinates. The independent methods audit already reports nonzero offsets between nominal directory strain and strain relative to archived zero geometry.

Avoid reproducing the source's incorrect explanations that FHI-aims presets are simply plane-wave cutoff energies, or that DFT calculation cost increases “almost exponentially.” FHI-aims uses numerical atom-centred orbitals; basis/integration settings and actual convergence tests should be reported directly.

## Notebook and repository cross-check

`README.md` consistently defines sheet x as zigzag and y as armchair. The `bands_turbo.ipynb` variables likewise map `bs_*_zigzag` to `strain/Strain-x`.

The figure notebooks are plotting workflows with no markdown scientific interpretation. Their local absolute paths point to different historical Windows/WSL locations. Reusing existing raster figures is possible, but making fresh plots from the archived bands will ensure the captions, paths and energy reference agree.

In `AIMS-run/figures/figuras_quali/bands.ipynb`, an early assignment gives `dos_tube_12_zigzag_compress` the path of armchair-tube +8% tension. A later cell overwrites it with the correct zigzag-tube −12% compression path before the final plotting cell. A clean full run therefore can be correct, but an out-of-order notebook run can pair the wrong DOS with the bands. Verify the underlying data for this highlighted figure rather than assuming the saved plot is consistent.

README's future work explicitly lists stress–strain curves, Young's modulus, ELF and atomic forces. They must not appear as completed analyses or as established microscopic explanations in the manuscript unless supported by the actual archive.

## Scientific claims to remove, qualify or replace

1. **A converged geometry optimization is not proof of energetic, dynamical or thermal stability.** It finds a stationary geometry within the chosen cell/constraints. A local minimum requires curvature information; global thermodynamic stability requires competing phases; dynamical stability requires a phonon/stability analysis. Write “relaxed geometry” or “stationary strained configuration.”

2. **A linearly crossing pair of bands along one path does not, by itself, establish a type-II Dirac cone.** For the sheet, cite the established literature and describe an “overtilted/Dirac-like crossing consistent with prior reports” unless a two-dimensional dispersion/tilt characterization is supplied. For a genuinely 1D ribbon/tube, call it a crossing in the axial dispersion rather than a two-dimensional cone. Do not claim topological protection or a new topological phase without symmetry/topological analysis.

3. **A positive gap along a plotted high-symmetry path is not automatically a global sheet gap.** Use a dense 2D Brillouin-zone validation to establish a metal-to-semiconductor transition or explicitly identify a path-resolved gap candidate. For a 1D model, the whole sampled axial BZ is more complete, but resolution/convergence still controls the numerical gap.

4. **Linear dispersion does not explain mechanical strength or automatically guarantee high conductivity.** Conductivity depends on carrier density, scattering and contacts; group velocity can be derived from band slopes, but no transport coefficient follows directly from visual inspection.

5. **No “massless electrons therefore easy valence-to-conduction transfer” explanation.** This conflates an effective low-energy dispersion, band occupation and transport. Describe orbital/band shifts and crossings at the level established by the available calculations.

6. **Do not infer a positive Poisson ratio or equivalence between axial compression and perpendicular tension from similar electronic spectra.** These are distinct strain tensors. Extract transverse relaxation to discuss mechanical anisotropy; even a conventional Poisson response does not make the two states physically equivalent.

7. **Compression in primitive/short axial cells suppresses long-wavelength buckling.** Results describe constrained periodic branches. A stable experimentally accessible compressive state or reversible switch cannot be asserted from these calculations alone. The word “reversible” additionally needs a loading/unloading comparison or argument excluding hysteresis.

8. **One ribbon width and one tube diameter per orientation do not establish general 1D-family rules.** Phrase the comparison as the particular archived models, while explaining why confinement, edge termination and curvature can plausibly affect their bands. Quantitative attribution of an effect exclusively to curvature needs width/circumference-matched comparisons and structural/orbital analyses.

9. **HSE06 eigenvalue gaps are generalized Kohn–Sham gaps, not measured transport or optical gaps.** Avoid claiming quantitative device switching performance, optical absorption or excitonic gaps without the corresponding calculations.

10. **Semimetal versus semiconductor:** a finite global band gap means semiconductor (or insulator depending on scale); “metal-to-semimetal” is not the correct label for opening a positive gap. A semimetal requires an identified zero-gap touching or band overlap with appropriate Fermi-surface characterization.

## Original references worth retaining after metadata verification

The following entries occur in `referencias.bib`; this is a relevance map, not independent external verification:

- Fan et al., *Biphenylene network: A nonbenzenoid carbon allotrope*, Science 372, 852–856 (2021): synthesis and structural motivation.
- Bafekry et al., *Biphenylene monolayer as a two-dimensional nonbenzenoid carbon allotrope: A first-principles study*, J. Phys.: Condens. Matter 34 (2022): prior sheet electronic/structural baseline; thesis entry lacks article number/DOI.
- Liu et al., *Type-II Dirac cones and electron-phonon interaction in monolayer biphenylene from first-principles calculations*, Phys. Rev. B 104, 235422 (2021): directly relevant crossing interpretation.
- de Albornoz-Caratozzolo and Cervantes-Sodi, *Chiraltube, rolling 2D materials into chiral nanotubes*, Nanoscale Adv. 6, 79–91 (2024): geometry generation tool.
- Blum et al., *Ab initio molecular simulations with numeric atom-centered orbitals*, Comput. Phys. Commun. 180, 2175–2196 (2009): FHI-aims.
- Kokott et al., *GIMS: Graphical Interface for Materials Simulations*, JOSS 6, 2767 (2021): input-generation interface.
- Pereira, Castro Neto and Peres, *Tight-binding approach to uniaxial strain in graphene*, Phys. Rev. B 80, 045401 (2009): useful conceptual strain background.
- Amorim et al., *Novel effects of strains in graphene and other two dimensional materials*, Phys. Rep. 617, 1–54 (2016): strain review.
- Bukharaev et al., *Straintronics: a new trend in micro- and nanoelectronics and material science*, Phys. Usp. 61, 1175–1212 (2018): broad straintronics motivation.
- Rahaman et al., *Metamorphosis in carbon network: From penta-graphene to biphenylene under uniaxial tension*, FlatChem 1, 65–73 (2017): optional contextual connection, not needed unless discussing phase transformation.

The original bibliography lacks primary PBE/HSE06 references despite relying on those methods; these should be supplied. Its BFGS-TRM citation is an economics encyclopedia chapter, not an adequate specific provenance for the implemented FHI-aims optimizer. Prefer verified FHI-aims documentation or the appropriate numerical-methods primary citation.

## Figure provenance

The original VMD views of the actual models are described as images generated for the thesis, whereas several general background figures are explicitly copied from references (e.g. dehydrogenated biphenylene tiling from Fan et al.). Use the archived model renders or newly generated geometry figures; do not silently reuse third-party literature figures merely because they are present in the thesis ZIP. A fresh vector workflow diagram avoids this issue and can show the actual verified PBE→HSE06 sequence, strain constraint, band analysis and evidence limits.

## Suggested defensible central message

The accessible scientific question is whether orientation-selective strain response survives when a biphenylene sheet is cut into hydrogen-terminated ribbons or rolled into tubes. The potentially strong result is the non-monotonic, geometry-dependent lifting and return of band overlap, with distinct strain windows for the particular models. The strongest draft will distinguish reproducible electronic trends from unresolved global-gap, stability and convergence claims. A device-oriented motivation is appropriate; demonstrated device performance is not.


Final physics correction: the armchair-tube +8% discrepancy originates in occupation-based HOMO–LUMO classification. The SCF Γ and zone-edge fixed-band energies already imply ≥0.01055 eV overlap; the denser path refines this to 0.01252 eV. Any earlier wording suggesting the coarse grid alone missed the overlap is superseded.
