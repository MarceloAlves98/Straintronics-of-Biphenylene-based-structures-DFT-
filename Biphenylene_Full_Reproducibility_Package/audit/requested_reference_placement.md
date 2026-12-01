# Requested reference and authorship update — 16 October 2026

The manuscript now lists Marcelo Alves Ferreira, Christiano Woellner, and Celso Ricardo Caldeira Rêgo, in that order. The first two share the Department of Physics, Federal University of Paraná (UFPR), Curitiba, Brazil affiliation. The final author is affiliated with Karlsruhe Institute of Technology (KIT), Karlsruhe, Germany, and is designated corresponding author at celso.rego@kit.edu. Names, order and affiliations follow the user's explicit instruction. Individual contribution roles have not been invented.

## Citation placement

| Requested DOI | BibTeX key | Location and supported purpose |
| --- | --- | --- |
| 10.1103/PhysRevB.95.235422 | Rego2017Clusters | Introduction: local coordination and adsorption geometry affect bonding/electronic structure in graphene-supported metal clusters. |
| 10.1088/0953-8984/27/41/415502 | Rego2015 | Discussion: dispersion treatment matters for the interlayer geometry and binding of graphite; relevance is to future stacked or bundled models. |
| 10.1021/acs.jpcc.3c08414 | GuedesSobrinho2024BP | Discussion: explicit electron–hole treatment in layered black phosphorus distinguishes excitonic properties from band separations. |
| 10.1038/s41598-024-62094-z | Guassi2024 | Discussion: explicit electron–hole treatment in two-dimensional beta-pnictogens. |
| 10.1021/acsomega.4c10560 | Nascimento2025HfCl2 | Discussion: electronic, phonon and excitonic characterization of 1T-prime HfCl2. |
| 10.1016/j.jallcom.2024.176434 | Silveira2024Perovskites | Discussion: optical and photovoltaic analyses beyond electronic bands in quasi-2D mixed-halide perovskites. |
| 10.1016/j.mtcomm.2025.112304 | Nascimento2025CrS2 | Discussion: electronic, phonon and excitonic characterization of 1T-prime CrS2. |

None of these references is presented as direct validation of the biphenylene strain results. All seven are cited in the main text, not merely included in the bibliography. The original Rego2015 entry was reused without duplication. Bibliography total: 29 entries, all cited.

## Additional verification

For the Methods clarification that no explicit dispersion correction was included, all 1,512 control.in files across the 12 canonical loading series and archived PBE/HSE stages were checked. No active dispersion, vdW, MBD or DFT-D correction keyword was found. This does not establish that dispersion is negligible within highly deformed structures.

Guassi et al., “Unveiling excitons in two-dimensional beta-pnictogens,” Scientific Reports 14, 11710 (2024), was verified against the original full publisher article: https://www.nature.com/articles/s41598-024-62094-z. Published author order: Marcos R. Guassi; Rafael Besse; Maurício J. Piotrowski; Celso R. C. Rêgo; Diego Guedes-Sobrinho; Andréia Luisa da Rosa; Alexandre Cavalheiro Dias. The paper treats nitrogenene, phosphorene, arsenene and antimonene through DFT and electron–hole calculations. Only that specific scope is used in the manuscript.

## Detailed source checks for the other six papers

# Verification and suggested placement of three requested references

All three DOIs resolve to the expected papers and include Celso Rêgo as an author. Complete author order, title, volume, locator/pages, and year were independently retrieved through DOI content negotiation; raw records are in `requested_refs_a_metadata.json`. No manuscript edits were made.

## 1. DOI 10.1103/PhysRevB.95.235422 — key `Rego2017Clusters`

**Rêgo, C. R. C.; Tereshchuk, P.; Oliveira, L. N.; Da Silva, J. L. F.** Graphene-supported small transition-metal clusters: A density functional theory investigation within van der Waals corrections. *Physical Review B* **95**, 235422 (2017).

**Verified source:** Original APS abstract, authors and metadata at https://link.aps.org/doi/10.1103/PhysRevB.95.235422 (web [retrieved source], particularly lines 71–95). University repository copy: https://repositorio.usp.br/bitstreams/23bb469a-2427-42dc-857f-d9163b6da115 (search [retrieved source]; full fetch timed out).

**Supported context:** Ni/Pd/Pt clusters containing one to six atoms were compared in isolation and on graphene. Adsorption geometry, metal–carbon coupling and charge redistribution were investigated; their local electronic structure depends on binding site. This supports a coordination/bonding context, not a strain mechanism for biphenylene.

**Suggested placement:** Introduction, third paragraph, extend the existing Morais2025 sentence:

```latex
Related studies of graphene-supported single atoms and small metal clusters illustrate how local coordination and adsorption geometry affect electronic structure and bonding~\cite{Morais2025,Rego2017Clusters}.
```

## 2. DOI 10.1088/0953-8984/27/41/415502 — existing key `Rego2015`

**Rêgo, C. R. C.; Oliveira, L. N.; Tereshchuk, P.; Da Silva, J. L. F.** Comparative study of van der Waals corrections to the bulk properties of graphite. *Journal of Physics: Condensed Matter* **27**, 415502 (2015).

**Sources:** Publisher DOI https://doi.org/10.1088/0953-8984/27/41/415502; authored abstract indexed at https://pubmed.ncbi.nlm.nih.gov/26417925/ ([retrieved source]). DOI metadata confirms the bibliographic details. The publisher's 2016 corrigendum is https://doi.org/10.1088/0953-8984/28/12/129501 ([retrieved source]).

**Supported context:** Dispersion corrections improve graphite interlayer geometry and binding energetics, while discrepancies in its electronic band splitting remain. Thus, structural and electronic accuracy must be checked separately. The latter sentence is the manuscript's methodological inference, not a quantitative prediction for biphenylene.

**Suggested placement:** Discussion, after the paragraph describing geometry/basis limitations:

```latex
In graphite, improved interlayer geometry and binding energetics from dispersion corrections did not eliminate discrepancies in the electronic band splitting~\cite{Rego2015}, illustrating the need to assess structural and electronic accuracy separately.
```

Reuse the existing BibTeX entry. Avoid numerical benchmark percentages unless the corrigendum is also checked and cited; the recommended sentence contains no affected numerical values. Do not imply that dispersion corrections were used in the present calculations.

## 3. DOI 10.1021/acs.jpcc.3c08414 — key `GuedesSobrinho2024BP`

**Guedes-Sobrinho, D.; Caldeira Rêgo, C. R.; Da Silva, G. R.; Da Silva, H. R.; Wenzel, W.; Piotrowski, M. J.; Cavalheiro Dias, A.** Theoretical Exploration of Structural and Excitonic Properties in Black Phosphorus: From First-Principles to a Semi-Empirical Approach. *The Journal of Physical Chemistry C* **128**, 7242–7251 (2024).

**Sources:** Original publisher https://pubs.acs.org/doi/10.1021/acs.jpcc.3c08414 ([retrieved source]); institutional metadata https://publikationen.bibliothek.kit.edu/1000177599 ([retrieved source]). Publisher-deposited abstract accompanying SI: https://figshare.com/articles/journal_contribution/25638516 ([retrieved source]).

**Supported context:** The study treats one-to-six-layer and bulk black phosphorus, connecting structural modelling with electronic bands and explicit electron–hole calculations. Its optical/excitonic analysis uses a tight-binding Bethe–Salpeter approach. It supports distinguishing one-electron band separations from optical excitations; it does not predict biphenylene optical gaps.

**Suggested placement:** Final Discussion paragraph, after the existing statement limiting device claims:

```latex
The calculated band separations should also be distinguished from optical excitation energies, whose description requires electron--hole interactions, as explicitly treated in our previous study of black phosphorus~\cite{GuedesSobrinho2024BP}.
```

The three additions can remain separate, short contextual statements. They should not be grouped as evidence that the present strain response or gap magnitudes were previously validated.


# Requested references, set B

Verified 16 October 2026. Bibliographic fields were checked against publisher-deposited Crossref records through `https://api.crossref.org/works/{DOI}`. ACS metadata also agrees with the institutional KITopen record. Scientific statements below use the primary publisher abstract/highlights or the authors' institutional deposit; no inference about biphenylene is attributed to these papers.

## 1. 10.1021/acsomega.4c10560

**Do Nascimento Júnior et al. (2025).** Unveiling the Stable Semiconducting 1T′-HfCl2 Monolayer: A New 2D Material. **ACS Omega 10(13), 13122–13130.** Eight authors, all listed in the accompanying BibTeX. Published online 28 March 2025; issue dated 8 April 2025.

Primary sources:
- Publisher: https://pubs.acs.org/acsodf/article/10/13/13122/3653288/Unveiling-the-Stable-Semiconducting-1T-HfCl2
- Author institutional record: https://publikationen.bibliothek.kit.edu/1000188382
- Metadata: https://api.crossref.org/works/10.1021/acsomega.4c10560
- Search refs: [retrieved source], [retrieved source].

Verified scope: low-symmetry HfCl2 monolayer; phonon analysis; direct electronic gap of 1.52 eV; exciton binding energy 525 meV; direction-dependent optical response. This supports the distinction between band energies, phonon stability, and optical/excitonic characterization. It does not establish a strain mechanism, stability, or optical response for biphenylene.

## 2. 10.1016/j.jallcom.2024.176434

**Silveira et al. (2024).** Excitonic properties and solar harvesting performance of Cs2ZnY2X2 as quasi-2D mixed-halide perovskites. **Journal of Alloys and Compounds 1007, 176434.** Nine authors, all listed in the accompanying BibTeX. Issue date 5 December 2024. Use article number 176434, not a page range; no issue number is deposited.

Primary sources:
- Publisher abstract/highlights: https://www.sciencedirect.com/science/article/abs/pii/S0925838824030214
- Metadata: https://api.crossref.org/works/10.1016/j.jallcom.2024.176434
- Coauthor institutional record: https://sigaa.unb.br/sigaa/public/docente/producao.jsf?siape=3272139
- Search refs: [retrieved source], [retrieved source], [retrieved source].

Verified scope: quasi-2D mixed-halide perovskites; DFT-1/2 electronic corrections, tight-binding/Bethe–Salpeter treatment of excitons, and Shockley–Queisser/SLME photovoltaic estimates. Best used to explain why photovoltaic performance requires additional optical/excitonic analysis beyond an electronic gap. Do not claim this paper studies carbon or strain-controlled switching.

## 3. 10.1016/j.mtcomm.2025.112304

**do Nascimento Júnior et al. (2025).** Comprehensive analysis of 1T’ CrS2 monolayer: Excitonic, optical, electronic, and structural stability. **Materials Today Communications 46, 112304.** Eight authors, all listed in the accompanying BibTeX. Issue June 2025; article number 112304.

Primary sources:
- Publisher: https://www.sciencedirect.com/science/article/pii/S2352492825008165
- Publisher preview: https://www.sciencedirect.com/science/article/abs/pii/S2352492825008165
- Metadata: https://api.crossref.org/works/10.1016/j.mtcomm.2025.112304
- Search refs: [retrieved source], [retrieved source].

Verified scope: phonon-tested 1T′ CrS2; anisotropic electronic dispersion with a camel-back conduction band; direct 85 meV gap and 7 meV exciton binding energy; anisotropic optical response. This is a useful comparison for the importance of resolving nontrivial band extrema and distinguishing electronic from excitonic behavior. It is not direct evidence for any biphenylene band extrema or phase.

## Recommended integration (narrow and accurate)

Prefer one focused contextual passage near the end of Discussion, rather than expanding the introduction away from carbon strain physics:

> Related studies of low-dimensional semiconductors illustrate the additional information needed to connect electronic spectra to optical functionality. Calculations for 1T′-HfCl2 and 1T′-CrS2 combine electronic dispersion with phonon and excitonic analyses, while studies of quasi-two-dimensional mixed-halide perovskites explicitly include electron–hole interactions and photovoltaic models. These quantities are outside the present band-structure comparison.

Suggested citation placement: HfCl2/CrS2 citations after the corresponding material clause; Silveira2024Perovskites after the perovskite clause. Keep the final scope sentence uncited because it describes this manuscript.

If shorter integration is preferred, add to the final discussion paragraph:

> Assessing optical or photovoltaic functions would further require the electron–hole and absorption analyses used in related low-dimensional semiconductor studies [the three citations].

The first version gives each requested reference a specific role. Do not append all three to a claim of strain-induced gaps, stable biphenylene, or switching performance.

## Access and metadata notes

The publisher pages were available through indexed publisher text, while direct ScienceDirect opens returned HTTP 403. The KITopen HfCl2 record was fully readable. Therefore the suggested scientific use is limited to statements explicitly present in those abstracts/highlights, rather than full-text methodological details. Crossref API metadata for all three DOIs was successfully retrieved directly.

The BibTeX retains full author lists, uses protected chemical formulas, and uses article numbers in the pages field for compatibility with the existing bibliography style. Author name grouping is normalized for readable surnames, while retaining the published initials/full given names. No manuscript source was edited.
