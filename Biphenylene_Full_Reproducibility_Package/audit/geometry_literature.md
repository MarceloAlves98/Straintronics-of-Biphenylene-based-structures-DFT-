# Geometry-analysis evidence and citation recommendations

Verified 16 October 2026. No manuscript edits. New BibTeX entries are in `geometry_literature.bib`; DOI metadata is preserved in `geometry_reference_metadata.json`.

## 1. Hoppe citation and DOI variants

**Recommended entry:** Rudolf Hoppe, *Effective coordination numbers (ECoN) and mean fictive ionic radii (MEFIR)*, **Zeitschrift für Kristallographie – Crystalline Materials 150**, 23–52 (1979), issue 1–4, DOI **10.1524/zkri.1979.150.14.23**.

The current publisher record uses that title and DOI: https://www.degruyterbrill.com/document/doi/10.1524/zkri.1979.150.14.23/html (web [retrieved source], [retrieved source]). DOI content negotiation independently confirmed the author, year, volume, issue and pages.

The alternative **10.1524/zkri.1979.150.1-4.23 is also registered**, not simply a typo. Its DOI metadata describes the same author/volume/pages, but contains the legacy title text “mean Active fictive ionic radii” plus superscript artifacts and a different month. Morais2025 cites that legacy DOI in reference 57. Prefer the clean current publisher record above; do not create two references for the same work.

The original Hoppe full text was not accessible in this check. The explicit iterative formula was verified against the author's institutional reprint of **Nespolo2016**, a primary crystallographic methods paper that attributes ECoN to Hoppe:

https://crm2.univ-lorraine.fr/wp-content/uploads/2022/12/Chardi_IV.pdf

See printed page 53, equations (3)–(5), and printed page 54 for the homogeneous-neighbor equivalence (web [retrieved source], lines 228–284 and 332–375). Original IUCr bibliographic record: https://journals.iucr.org/paper?buy=yes&cnor=dk5039 (web [retrieved source]). Cite `Hoppe1979` for origin; adding `Nespolo2016` makes the specific converged iterative implementation traceable.

## 2. Formula for a homogeneous C–C neighbor set

For carbon atom $i$, let $\mathcal N_i$ be the specified carbon-neighbor set and $d_{ij}>0$ its distances, including periodic images where relevant. The verified iteration is

\[
a_i^{(0)}=\min_{j\in\mathcal N_i}d_{ij},\qquad
w_{ij}^{(n)}=\exp\!\left[1-\left(d_{ij}/a_i^{(n)}\right)^6\right],
\]
\[
a_i^{(n+1)}=\frac{\sum_j d_{ij}w_{ij}^{(n)}}{\sum_jw_{ij}^{(n)}},\qquad
\mathrm{ECN}_i=\sum_j\exp\!\left[1-\left(d_{ij}/a_i^{(*)}\right)^6\right].
\]

Here $a_i^{(*)}$ is the converged weighted distance. The unweighted arithmetic mean and this weighted distance are different quantities and must have distinct labels. A single weighted average using $d_{\min}$ followed by ECN evaluation is not the fully iterated version. State the convergence tolerance and neighbor-selection rule used in the actual code.

For a C–C-only analysis, no ionic/covalent-radius normalization is needed: all neighbors are chemically identical, and a common radius factor cancels in distance ratios. Do not mix C–H and C–C distances into the same raw homogeneous-neighbor formula. An edge carbon then has fewer carbon neighbors than an interior carbon; that is a property of the chosen carbon skeleton, not evidence of an unsatisfied valence in a hydrogen-terminated ribbon.

## 3. Normalization and interpretation: direct algebra, not an empirical claim

For a fixed neighbor set, multiply every $d_{ij}$ around a site by the same positive factor $\lambda$. Then $a_i^{(0)}$ scales by $\lambda$; each iteration gives $a_i^{(n)}\mapsto\lambda a_i^{(n)}$; every ratio $d_{ij}/a_i^{(n)}$, every weight and therefore ECN are unchanged. Thus **uniform bond expansion or contraction alone cannot change ECN**. Numerical cutoff crossings or a changed neighbor list can change that statement's premises.

If all $N_i$ included distances are equal, every weight is one and ECN is $N_i$. For fixed topology, ECN responds to unequal relative distances. It is not a bond order, bond energy, electronic population, or absolute bond-strength measurement; it contains no angular information. Shorter-than-weighted-mean distances can have weights above one, so describing every weight as a probability or as necessarily between zero and one is incorrect.

Recommended interpretation: pair ECN with the arithmetic mean C–C length and a clearly defined bond-length spread. Keep angular/curvature measures separate. Compare changes against each structure's own zero-strain baseline; a pooled sheet/tube/ribbon ECN–gap relation would conflate coordination, edges and bond heterogeneity. A nearly constant ECN can coexist with substantial mean-length change and a changing band gap.

Suggested methods wording (adapt tolerance and neighbor rule to implemented code):

```latex
We quantified the carbon skeleton using C--C distances, bond-angle changes and the effective coordination number (ECN)~\cite{Hoppe1979,Nespolo2016}. For each carbon site, the reference distance was initialized to its shortest included C--C distance and iterated to the exponential-weighted mean using weights $\exp[1-(d_{ij}/a_i)^6]$. The ECN was the sum of the converged weights. Hydrogen atoms were excluded from this carbon-skeleton descriptor. Because the distance ratios are invariant under uniform rescaling, ECN characterizes relative bond-length heterogeneity at fixed neighbor topology; mean bond lengths were analyzed independently.
```

## 4. Existing carbon references are adequate; use precisely

**Morais2025:** the supplied original paper explicitly uses ECN and average bond lengths together and reports their relative changes after adsorption (Methods, printed p. 4, equations 8–9; Fig. 3; references 56–57). This is methodological precedent for complementary structural descriptors, not proof that ECN causes strain-induced band gaps. Verified locally in `reference_paper.txt`, lines 233–245 and 480–506, and on the publisher search record [retrieved source]: https://www.nature.com/articles/s41598-025-00126-y.

**Hou2023:** Tables 1 and 2 explicitly report strained biphenylene bond lengths and angles; the electronic analysis attributes its gap opening to the competition of band-edge states, not to a universal scalar geometry–gap law. Appropriate context: strain changes different structural coordinates alongside the electronic spectrum. https://www.mdpi.com/1420-3049/28/10/4178 ([retrieved source], [retrieved source]; author article also indexed at https://pmc.ncbi.nlm.nih.gov/articles/PMC10224208/, [retrieved source]).

**Pereira2009:** the tight-binding treatment explicitly makes hopping depend on C–C length (equation 13 in the author manuscript), connecting directional strain and hopping anisotropy to the electronic dispersion. It is a graphene mechanism analogy, not a fitted hopping model for the present biphenylene structures. Publisher: https://link.aps.org/doi/10.1103/PhysRevB.80.045401 ([retrieved source]); author manuscript: https://arxiv.org/html/0811.4396v4 ([retrieved source]).

Suggested discussion wording:

```latex
Changes in C--C distances and bond angles resolve how the imposed lattice deformation is accommodated by the network~\cite{Hou2023}. Their electronic relevance is consistent with the sensitivity of carbon hopping amplitudes to bond length~\cite{Pereira2009}. The present geometric descriptors identify structural trends accompanying the gap changes; they do not by themselves establish an orbital-resolved mechanism or a universal ECN--gap relation.
```

Avoid interpreting in-plane bond-angle changes automatically as $\sigma$--$\pi$ rehybridization: a flat sheet can change its in-plane angles while its $p_z$ axes remain parallel. Curvature/out-of-plane deformation is a separate geometric effect, and a quantitative orbital mechanism requires additional electronic evidence.

## 5. Main figure allowance

The current official Scientific Reports instructions limit main figures and tables together to **eight display items**: https://www.nature.com/srep/author-instructions/submission-guidelines ([retrieved source], line 94). **Five figures + one table + one new figure = seven**, so the proposed geometry figure fits within that cap. A multipart geometry figure counts as one figure when it is one numbered complete display item. Keep the panels logically related; the same instructions ask for figure legends no longer than 350 words and figures supplied as complete individual files.
