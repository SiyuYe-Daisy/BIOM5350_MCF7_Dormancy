# Writer curation notes

This table concerns the measured endpoints **H3K9me2, H3K27me3, and H4K20me3**. It is a focused, prespecified panel, not an exhaustive catalogue of histone methyltransferases. Eleven human genes are included. No RNA-seq values, dormancy effects, or observed correlations were used to select or sign the genes.

## Meaning of the fields

- `hgnc_symbol`, `ensembl_gene_id`, and `uniprot_accession` were checked against the official HGNC REST record for each symbol and the reviewed human UniProt entry. Ensembl IDs omit version suffixes. Their presence in the dataset's original Ensembl release must still be checked during transcript-to-gene mapping.
- `exact_reaction` states the relevant methylation chemistry and any substantial context restriction. SAM is the methyl donor, and SAH is its product. Where enzyme intermediates matter, the individual methylation states are distinguished.
- `relationship=direct` means the canonical biochemical role directly generates the measured endpoint. `indirect` means precursor supply. `context` means the relationship cannot be represented by one uncomplicated measured-mark association.
- `direction=+1` is a **directional hypothesis**, conditional on increased RNA producing increased functional enzyme activity in an appropriate complex. It is not an established causal RNA-to-mark relationship. `NA` excludes a gene from signed scoring. No negative writer assignments are made here.
- `evidence_class=reviewed_biochemistry` combines reviewed enzyme annotation with experimental support for the canonical product relationship. `contextual` means the relationship to the selected measured endpoint, rather than the enzyme's existence, is context dependent or indirect. No `disputed` entries are included in this panel.
- `source_urls` contains semicolon-separated authoritative identifiers and primary-paper links. Evidence from nonhuman models is labeled explicitly in `evidence_scope`.

## Identifier audit

Official HGNC records were retrieved from `https://rest.genenames.org/fetch/symbol/SYMBOL` with an `Accept: application/json` header. Reviewed UniProt JSON was retrieved from `https://rest.uniprot.org/uniprotkb/ACCESSION.json`.

| HGNC symbol | HGNC ID | Primary Ensembl gene ID | Reviewed UniProt |
|---|---|---|---|
| EHMT1 | HGNC:24650 | ENSG00000181090 | Q9H9B1 |
| EHMT2 | HGNC:14129 | ENSG00000204371 | Q96KQ7 |
| EZH1 | HGNC:3526 | ENSG00000108799 | Q92800 |
| EZH2 | HGNC:3527 | ENSG00000106462 | Q15910 |
| KMT5A | HGNC:29489 | ENSG00000183955 | Q9NQR1 |
| KMT5B | HGNC:24283 | ENSG00000110066 | Q4FZB7 |
| KMT5C | HGNC:28405 | ENSG00000133247 | Q86Y97 |
| SETDB1 | HGNC:10761 | ENSG00000143379 | Q15047 |
| SETDB2 | HGNC:20263 | ENSG00000136169 | Q96T68 |
| SUV39H1 | HGNC:11479 | ENSG00000101945 | O43463 |
| SUV39H2 | HGNC:17287 | ENSG00000152455 | Q9H5I1 |

EHMT2 also has alternative-haplotype gene cross-references in UniProt. These must not be mistaken for additional independent genes. Use the primary HGNC mapping and resolve transcript provenance explicitly.

## H3K9me2 writers and adjacent H3K9me3 enzymes

**EHMT1/EHMT2** are the canonical direct-positive H3K9me2 pair in this panel. Mouse genetic evidence shows that either partner's loss markedly reduces euchromatic mono- and dimethylation. The classification is not a claim of exclusive specificity: reviewed EHMT1 annotation also includes trimethylation. [Tachibana et al., 2005](https://pubmed.ncbi.nlm.nih.gov/15774718/) and [human enzyme kinetic measurements, Haws et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10404681/) support the dominant me1/me2 distinction. See [EHMT1](https://www.uniprot.org/uniprotkb/Q9H9B1/entry) and [EHMT2](https://www.uniprot.org/uniprotkb/Q96KQ7/entry).

**SETDB1** has two relevant roles. Ribosome-associated SETDB1 produces mono- and dimethylated nascent H3, while chromatin-associated SETDB1, stimulated by ATF7IP/mAM, can convert dimethylated H3K9 to trimethylated H3K9. Therefore a single positive or negative net H3K9me2 sign would hide opposing substrate/product roles. Sources: [Rivera et al., 2015](https://pubmed.ncbi.nlm.nih.gov/26405197/), [Wang et al., 2003](https://pubmed.ncbi.nlm.nih.gov/14536086/), and [reviewed SETDB1](https://www.uniprot.org/uniprotkb/Q15047/entry). Its row is `context/NA`.

**SETDB2** is included as H3K9me3 context. Human-cell perturbation supports its contribution to H3K9 trimethylation at repetitive chromatin. UniProt assigns the me2-to-me3 chemical reaction with an inferred curator evidence code, rather than direct purified-enzyme proof in that annotation. The table preserves this distinction. [Falandry et al., 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2888436/); [reviewed SETDB2](https://www.uniprot.org/uniprotkb/Q96T68/entry). Consumption of a dimethylated substrate does not itself prove that greater RNA reduces global H3K9me2.

**SUV39H1/SUV39H2** can both generate H3K9me2 and then use it to form H3K9me3. Their terminal heterochromatin product is therefore insufficient for assigning a net me2 sign. Human enzyme kinetics directly distinguish substrate methylation states: [Chin et al., 2006](https://pubmed.ncbi.nlm.nih.gov/16519522/), [Schuhmacher et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25459750/), and [Haws et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10404681/). Both rows are `context/NA`, despite their established catalytic activity. [SUV39H1](https://www.uniprot.org/uniprotkb/O43463/entry); [SUV39H2](https://www.uniprot.org/uniprotkb/Q9H5I1/entry).

## H3K27me3

**EZH1 and EZH2** are alternative catalytic subunits of PRC2. Both can generate the measured mark, so their rows are `direct/+1`. This does not imply equal activity or equal effects of RNA abundance: EZH1 can preserve methylation in EZH2-deficient cells, and PRC2-EZH1 showed weaker methyltransferase activity and a separable compaction function in another experimental setting. [Shen et al., 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2630502/); [Margueron et al., 2008](https://pubmed.ncbi.nlm.nih.gov/19026781/); [EZH1](https://www.uniprot.org/uniprotkb/Q92800/entry); [EZH2](https://www.uniprot.org/uniprotkb/Q15910/entry). PRC2 partner availability and wild-type versus mutant enzyme kinetics are additional caveats, illustrated by [McCabe et al., 2012](https://pubmed.ncbi.nlm.nih.gov/22323599/).

## H4K20me3: distinguish precursor supply from the final mark

**KMT5A** directly makes H4K20me1, not H4K20me3. It supplies an upstream substrate, so the H4K20me3 row is `indirect/NA`. [Nishioka et al., 2002](https://pubmed.ncbi.nlm.nih.gov/12086618/); [reviewed KMT5A](https://www.uniprot.org/uniprotkb/Q9NQR1/entry).

**KMT5B versus KMT5C** requires more care than labeling both generic H4K20me3 writers. In mouse primary fibroblasts, loss of KMT5B mainly reduces H4K20me2, whereas loss of KMT5C selectively depletes H4K20me3. Compensation differs in embryonic tissue. These results justify `context/NA` for KMT5B and `direct/+1` for KMT5C, while retaining KMT5B's mainly indirect precursor role. [Schotta et al., 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2492754/).

Reviewed human UniProt entries annotate both me1-to-me2 and me2-to-me3 reactions for each SUV4-20 enzyme. This is not uniformly reproduced in all purified-protein assays: one structural/biochemical study detected no trimethylation by either tested construct. A dual inhibitor reduced both higher methylation states in cells, but cannot by itself assign which paralog makes each state. Consequently, neither paralog's RNA should be treated as a calibrated proxy for methylation flux. Sources: [Wu et al., 2013, experimental structure and abstract](https://www.rcsb.org/structure/3RQ4), [Bromberg et al., 2017](https://www.nature.com/articles/nchembio.2282), [KMT5B](https://www.uniprot.org/uniprotkb/Q4FZB7/entry), and [KMT5C](https://www.uniprot.org/uniprotkb/Q86Y97/entry).

## Analysis use

Display all 11 genes, with their mechanistic annotations, if expressed and retained after the analysis's stated filtering. For the strict writer sign subset, use only `relationship == direct`, `evidence_class == reviewed_biochemistry`, and nonmissing `direction`: EHMT1, EHMT2, EZH1, EZH2, and KMT5C. Preserve NA as missing, never convert it to zero or to a guessed direction. The combined project may add independently curated erasers, readers, or complex partners; those roles should remain distinct.

Agreement between a signed RNA change and a descriptive histone-mark trend is hypothesis-generating concordance. It cannot identify the enzyme responsible, establish protein abundance or catalytic activity, demonstrate causality, or replace matched-sample histone measurements.
