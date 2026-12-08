# Eraser panel evidence and boundaries

The CSV contains 18 gene–mark relationships for 15 human genes. One row describes one gene and one measured mark. This is a curated candidate panel, not a claim that all enzymes are expressed or active in the MCF7 dataset. Ensembl identifiers are unversioned cross-references from reviewed human UniProt entries; the analysis must still check their presence in the supplied Ensembl 96 transcript map. Missing/filtered genes must remain visible in coverage outputs.

## Meaning of direction

`-1` means that an established catalytic reaction consumes the measured methylation state. It does not predict that a change in RNA necessarily causes the inverse change in the mass-spectrometry measurement. Allosteric regulation, cofactors, protein abundance, chromatin localization, substrate pools and experimental timing can break that relationship. `NA` means that the target direction is ambiguous, indirect or context-dependent. Do not replace `NA` with a sign for correlation or concordance scoring.

## Primary evidence

- **KDM3A and KDM3B:** [Brauchle et al. 2013, PMID 23593242](https://pubmed.ncbi.nlm.nih.gov/23593242/) compared full-length KDM3 proteins and supported H3K9me1/2 activity for KDM3A/B, but not JMJD1C. The study included cellular and biochemical assays.
- **KDM4A–E:** [Hillringhaus et al. 2011, PMID 21914792](https://pmc.ncbi.nlm.nih.gov/articles/PMC3308871/) directly compared methyl states with MS and kinetics. All five catalytic domains processed both H3K9me3 and H3K9me2, with preference for me3. The measured me2 state can therefore be created and removed. Every KDM4 H3K9me2 row has direction `NA`. Older/full-length assay results and some UniProt FUNCTION summaries emphasize trimethyl substrates; we retain this distinction instead of assuming uniform family kinetics in cells. Also consult [Whetstine et al. 2006, PMID 16603238](https://pubmed.ncbi.nlm.nih.gov/16603238/).
- **KDM6A and KDM6B:** [Agger et al. 2007, PMID 17713478](https://pubmed.ncbi.nlm.nih.gov/17713478/) established human UTX/JMJD3 H3K27me3 demethylase activity; [Lan et al. 2007, PMID 17851529](https://pubmed.ncbi.nlm.nih.gov/17851529/) provides additional developmental/biochemical evidence. The stepwise reviewed reactions are me3→me2→me1.
- **KDM7A and PHF8:** [Horton et al. 2010, PMID 20023638](https://pmc.ncbi.nlm.nih.gov/articles/PMC2849977/) explains H3K9me2/H3K27me2 specificity and how adjacent H3K4me3 changes access. These lower-state reactions are not evidence of direct H3K27me3 erasure. [Qi et al. 2010, PMID 20622853](https://pmc.ncbi.nlm.nih.gov/articles/PMC3072215/) and [Liu et al. 2010, PMID 20622854](https://pmc.ncbi.nlm.nih.gov/articles/PMC3059551/) support PHF8 H4K20me1 activity. Reviewed KDM7A annotation also supports nucleosomal H4K20me1 removal. The H4K20me3 rows for these enzymes are explicitly indirect and unsigned.
- **KDM1A:** [Metzger et al. 2005, PMID 16079795](https://pubmed.ncbi.nlm.nih.gov/16079795/) reports receptor-associated H3K9 demethylation. [Nair et al. 2010, PMID 20448663](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892318/) supports ERalpha–PELP1-dependent KDM1 substrate choice in an MCF7 context. An active complex is not demonstrated by bulk gene-level RNA; this row remains contextual/unsigned.
- **PHF2, H3K9me2:** [Baba et al. 2011, PMID 21532585](https://pubmed.ncbi.nlm.nih.gov/21532585/) reports PKA-dependent activation and the PHF2–ARID5B complex. [Horton et al. 2011, PMID 21167174](https://pmc.ncbi.nlm.nih.gov/articles/PMC3030633/) provides structural/assay context. The curated me2→me1 reaction is conditional; expression alone gives no unconditional mark direction.
- **PHF2, H4K20me3:** [Stender et al. 2012, PMID 22921934](https://pmc.ncbi.nlm.nih.gov/articles/PMC3472359/) reports promoter-associated H4K20me3 removal in stimulated mouse macrophages and on mononucleosomes. Human UniProt annotates this by similarity. The product methylation state was not resolved by the cited immunoblot assay; the row states that limitation and remains contextual/unsigned.
- **RAD23A and RAD23B:** [Cao et al. 2020, PMID 32209475](https://pubmed.ncbi.nlm.nih.gov/32209475/), [DOI 10.1016/j.celrep.2020.03.001](https://doi.org/10.1016/j.celrep.2020.03.001), reports human H4K20 demethylation in HEK293/HeLa and purified-protein experiments. Reviewed UniProt/Rhea 85911 explicitly curates H4K20me3→me2 and lower methyl-state reactions. We assign the biochemical consumption sign `-1`, with a single-primary-study limitation. Figure-level product-MS evidence was not independently inspected, and there is no MCF7 dormancy validation. No UniProt caution or Europe PMC correction/retraction linkage was found in the checks; this is not an exhaustive post-publication review.

## Reviewed protein and identifier provenance

The human reviewed UniProt REST records were checked for status, function, catalytic annotations and Ensembl gene cross-references. Corresponding entry links are included in every CSV row.

| Gene | UniProt | Ensembl gene |
|---|---|---|
| KDM1A | O60341 | ENSG00000004487 |
| KDM3A | Q9Y4C1 | ENSG00000115548 |
| KDM3B | Q7LBC6 | ENSG00000120733 |
| KDM4A | O75164 | ENSG00000066135 |
| KDM4B | O94953 | ENSG00000127663 |
| KDM4C | Q9H3R0 | ENSG00000107077 |
| KDM4D | Q6B0I6 | ENSG00000186280 |
| KDM4E | B2RXH2 | ENSG00000235268 |
| KDM6A | O15550 | ENSG00000147050 |
| KDM6B | O15054 | ENSG00000132510 |
| KDM7A | Q6ZMT4 | ENSG00000006459 |
| PHF8 | Q9UPP1 | ENSG00000172943 |
| PHF2 | O75151 | ENSG00000197724 |
| RAD23A | P54725 | ENSG00000179262 |
| RAD23B | P54727 | ENSG00000119318 |

## Optional or excluded candidates

- **JMJD1C** (alias KDM3C; reviewed Q15652; ENSG00000171988) is excluded from the default CSV because histone-demethylase activity is disputed. The reviewed record explicitly flags conflicting findings; see [PMID 23593242](https://pubmed.ncbi.nlm.nih.gov/23593242/), [PMID 24240613](https://pubmed.ncbi.nlm.nih.gov/24240613/) and [PMID 32034158](https://pubmed.ncbi.nlm.nih.gov/32034158/). If added for exploration, use H3K9me2, relationship `context`, direction `NA`, evidence class `disputed`, and a clear exclusion from signed inference.
- **UTY** (KDM6C; reviewed O14607; ENSG00000183878) has low human H3K27me3 demethylase activity ([PMID 24798337](https://pubmed.ncbi.nlm.nih.gov/24798337/)), but is Y-linked and is excluded from the default female-derived MCF7 panel. Do not reinterpret absent expression as a meaningful treatment effect.
- **KDM4F** (ENSG00000255855) is excluded: putative/predicted function and possible historical annotation issues do not justify copying KDM4E's experimental evidence to it.
- **KDM4A is not an H4K20me3 eraser.** Its Tudor domains can bind H4K20 methylated states, whereas its reviewed catalytic record explicitly excludes H4K20 demethylation. Binding and catalysis must remain separate.
- **KDM1B, KDM2 and KDM5 proteins** are not added merely to reach a target count; their established main substrates do not justify direct rows for these three measured marks.

No disputed candidates are included in the default CSV. No count target was forced.
