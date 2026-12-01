# GENIUS and scientific-workflow references

All seven papers were verified against original publisher pages and DOI-deposited metadata. Complete BibTeX is in `genius_references.bib`; exact full author lists, bibliographic fields, source URLs and classifications are in `genius_workflow.json`. No main manuscript or bibliography files were edited.

## Recommended manuscript paragraph

The opening sentence below uses the author's explicit attestation that part of this study's calculations and analyses employed the extended framework. It is not inferred from the bibliography. The remaining sentences distinguish the framework from related workflow infrastructure and applications.

```latex
Part of the calculations and analyses in this study was performed using the Extended Graph-Agentic GENIUS framework. The underlying GENIUS architecture combines a documentation-derived knowledge graph, hierarchical language-model agents and finite-state validation and error recovery to construct simulation protocols~\cite{Soleymanibrojeni2026GENIUS}. This approach sits within a broader effort to make computational procedures reproducible and reusable, illustrated by workflow engineering in the BATTERY 2030+ project~\cite{Schaarschmidt2022Workflow}, the modular SimStack framework~\cite{Rego2022SimStack}, and the shared workflow infrastructure developed within MaterialDigital~\cite{Bekemeier2025MaterialDigital}. Complementary applications combine physical simulation with active learning for solid-electrolyte interphase formation~\cite{Soleymanibrojeni2024SEI} and with interpretable learning for nanocluster stability and sulfur adsorption~\cite{Palheta2026Transformer,Monteiro2026Sulfur}. Here, the electronic-structure model, numerical settings and validation checks are those specified in the preceding subsections.
```

**Placement recommendation:** put the first two and final sentences in Methods under analysis reproducibility/workflow assistance. The three contextual sentences can instead appear together in the Introduction or Discussion if the Methods paragraph becomes a citation-heavy diversion. Do not attach all seven citations to the framework's name: only the Communications Materials paper describes GENIUS.

## Claim-to-source map and exact citations

### 1. `Palheta2026Transformer`

**Teaching a transformer to think like a chemist: predicting nanocluster stability**

Authors (publisher order): João Marcos T. Palheta; Octavio Rodrigues Filho; Mohammad Soleymanibrojeni; Alexandre Cavalheiro Dias; Diego Guedes-Sobrinho; Wolfgang Wenzel; Roland Aydin; Celso R. C. Rêgo; Maurício Jeomar Piotrowski.

*npj Computational Materials* **12**(1), 264 (2026). DOI: 10.1038/s41524-026-02241-4.

Primary page: https://www.nature.com/articles/s41524-026-02241-4

Combines DFT data for bimetallic 13-atom nanoclusters with a pretrained transformer, transfer learning, uncertainty estimates and descriptor attribution. Supports the integration of physically motivated descriptors and interpretable learning; does not document the present biphenylene workflow. Publisher text: abstract and Introduction; web `turn79view0`, lines 45–49 and 75–97.

### 2. `Soleymanibrojeni2026GENIUS`

**GENIUS: an agentic AI framework for autonomous design and execution of simulation protocols**

Authors (publisher order): Mohammad Soleymanibrojeni; Roland Aydin; Diego Guedes-Sobrinho; Alexandre C. Dias; Maurício J. Piotrowski; Wolfgang Wenzel; Celso Ricardo Caldeira Rêgo.

*Communications Materials* **7**(1), 115 (2026). DOI: 10.1038/s43246-026-01167-0.

Primary page: https://www.nature.com/articles/s43246-026-01167-0

Direct framework citation. The documented knowledge graph and validator target Quantum ESPRESSO pw.x; the benchmark concerns early execution, not final numerical or physical convergence. The paper discusses requirements for extending the architecture to other codes. The specific name Extended Graph-Agentic GENIUS and this study's FHI-aims adaptation are author-supplied, not established by the paper. Publisher text: `turn79view1`/`turn85view0`, especially lines 197–210 and 212–227.

### 3. `Monteiro2026Sulfur`

**Interpretable, physics-informed learning reveals sulfur adsorption and poisoning mechanisms in 13-atom icosahedra nanoclusters**

Authors (publisher order): Raiane Ferreira Monteiro; João Marcos T. Palheta; Tulio Gnoatto Grison; Octávio Rodrigues Filho; Renato Luis Tame Parreira; Diego Guedes-Sobrinho; Celso R. C. Rêgo; Alexandre C. Dias; Krys Elly de Araújo Batista; Maurício J. Piotrowski.

*Scientific Reports* **16**(1), 14174 (2026). DOI: 10.1038/s41598-026-50998-x.

Primary page: https://www.nature.com/articles/s41598-026-50998-x

Combines dispersion-corrected DFT with clustering and supervised regression for sulfur adsorption on 13-atom transition-metal clusters. Its Methods describes FAIR/TRUE workflow records and public inputs/outputs, descriptors and analysis code. Supports workflow transparency and complementary ML use. GENIUS appears as a funding-project name; that is not evidence of framework use. Publisher primary text was read directly and retained in `genius_sulfur_primary.txt`; web source `turn79view2`/`turn86search0`.

### 4. `Schaarschmidt2022Workflow`

**Workflow Engineering in Materials Design within the BATTERY 2030+ Project**

Authors (publisher order): Joerg Schaarschmidt; Jie Yuan; Timo Strunk; Ivan Kondov; Sebastiaan P. Huber; Giovanni Pizzi; Leonid Kahle; Felix T. Bölle; Ivano E. Castelli; Tejs Vegge; Felix Hanke; Tilmann Hickel; Jörg Neugebauer; Celso R. C. Rêgo; Wolfgang Wenzel.

*Advanced Energy Materials* **12**(17), 2102638 (2022). DOI: 10.1002/aenm.202102638.

Primary page: https://advanced.onlinelibrary.wiley.com/doi/abs/10.1002/aenm.202102638

Discusses coordinating codes and data transfer through formal computational workflows. This is workflow-engineering context, not an agentic framework description. Primary evidence `turn80view0` (verified by delegated literature agent). Final volume/issue citation is 2022 despite December 2021 first-online publication.

### 5. `Rego2022SimStack`

**SimStack: An Intuitive Workflow Framework**

Authors (publisher order): Celso R. C. Rêgo; Jörg Schaarschmidt; Tobias Schlöder; Montserrat Penaloza-Amion; Saientan Bag; Tobias Neumann; Timo Strunk; Wolfgang Wenzel.

*Frontiers in Materials* **9**, 877597 (2022). DOI: 10.3389/fmats.2022.877597.

Primary page: https://www.frontiersin.org/journals/materials/articles/10.3389/fmats.2022.877597/full

Describes graphical assembly of reusable Workflow Active Nodes and client/server execution on remote computing resources. It is a workflow framework in its own right, but it does not establish use of GENIUS or LLM agents. Primary evidence `turn84view1`, sections 2–2.2 (verified by delegated literature agent).

### 6. `Soleymanibrojeni2024SEI`

**An active learning approach to model solid-electrolyte interphase formation in Li-ion batteries**

Authors (publisher order): Mohammad Soleymanibrojeni; Celso Ricardo Caldeira Rego; Meysam Esmaeilpour; Wolfgang Wenzel.

*Journal of Materials Chemistry A* **12**(4), 2249-2266 (2024). DOI: 10.1039/d3ta06054c.

Primary page: https://pubs.rsc.org/en/content/articlelanding/2024/ta/d3ta06054c

Couples kinetic Monte Carlo modelling with Gaussian-process classification and iterative active learning over reaction-barrier space. It supports adaptive simulation workflows, not GENIUS architecture or biphenylene physics. Primary evidence `turn76view2` (verified by delegated literature agent). Cite final 2024 volume/pages despite December 2023 first-online date.

### 7. `Bekemeier2025MaterialDigital`

**Advancing Digital Transformation in Material Science: The Role of Workflows Within the MaterialDigital Initiative**

Authors (publisher order): Simon Bekemeier; Celso Ricardo Caldeira Rêgo; Han Lin Mai; Ujjal Saikia; Osamu Waseda; Markus Apel; Felix Arendt; Alexander Aschemann; Bernd Bayerlein; Robert Courant; Gordian Dziwis; Florian Fuchs; Ulrich Giese; Kurt Junghanns; Mohamed Kamal; Lukas Koschmieder; Sebastian Leineweber; Marc Luger; Marco Lukas; Jürgen Maas; Jana Mertens; Björn Mieller; Ludger Overmeyer; Norbert Pirch; Jan Reimann; Sebastian Schröck; Philipp Schulze; Jörg Schuster; Alexander Seidel; Oleg Shchyglo; Marek Sierka; Frank Silze; Simon Stier; Marvin Tegeler; Jörg F. Unger; Matthias Weber; Tilmann Hickel; Jörg Schaarschmidt.

*Advanced Engineering Materials* **27**(8), 2402149 (2025). DOI: 10.1002/adem.202402149.

Primary page: https://advanced.onlinelibrary.wiley.com/doi/full/10.1002/adem.202402149

Describes reusable scientific workflows, a Workflow Store, FAIR data practices and semantic interoperability, including SimStack and pyiron. It supplies infrastructure context, not evidence of graph-agentic control in this study. Primary evidence `turn82view2`, `turn83view3`, `turn82view4` (verified by delegated literature agent).

## Details to add for a reproducible final Methods section

The author attestation supports reporting actual use now; the following details remain unspecified and should be supplied before submission:

1. Extended implementation version/commit and persistent code location.
2. Exact calculation/analysis stages and run IDs handled by it, distinguishing original calculations from later postprocessing.
3. Code adapters, agent/model configuration and knowledge-graph version actually used; the published QE implementation does not establish an FHI-aims adapter.
4. Available execution/provenance records, checks and human review responsibilities.

Do not invent a numerical speedup, a validation success rate, an autonomous completion fraction, or use of SimStack/active learning in the present study from these references. Keep scientific-workflow use separate from the existing disclosure of manuscript-drafting assistance.
