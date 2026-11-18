# Design card: RillCall (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.712 | 0.607 |
| clair3 | 0.512 | 0.464 |
| deepvariant | 0.470 | 0.393 |
| gatk | 0.414 | 0.393 |
| freebayes | 0.667 | 0.500 |

bcftools explains the largest share of this tool's components alone (0.607).

## Outside the library

RUS is 0.107: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.107; counting them as unexplained gives 0.417.

The reference tools score 0.083 to 0.333 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.107, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| phasing | `phasing/read_based_phase_inference/local_read_haplotagging/unlisted` | published_in_field | DeepVariant introduces an approximate method that tags long reads with a haplotype locally, without first calling variants (Kolesnikov et al. 2024). | phase.cpp:73-79; phase.cpp:16-20; phase.cpp:101-122 |
| representation_and_merging | `representation_and_merging/allele_composition/primitive_decomposition/unlisted` | published_in_field | vcflib vcfallelicprimitives splits a record with several primitive events into single events (Garrison et al. 2022); bcftools norm -a decomposes complex variants, for example MNVs into SNVs (bcftools manual). | sequence.cpp:195-207; sequence.cpp:211-228 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_and_base_quality | Opposite Illumina mates with the same molecule ID contribute a normalized product of allele-likelihood vectors. For other repeated observations, the caller retains the more informative vector. | No method describes consolidation of allele-likelihood vectors by molecule. The listed overlapping-mate method silences one base and adjusts the retained base quality. |
| candidate_discovery | Short-read clip extension and stitching of opposite clipped ends recover candidate edits. | No discovery method describes reconstructing an edit sequence from clips. The subsequent support-count decision is mapped separately. |
| candidate_discovery | The caller extends gap intervals through equivalent placements to stable flanks and groups nearby seed intervals for local calling. | No method describes grouping previously nominated seeds by interval proximity and repeat equivalence. The activity-region method requires a per-position activity score. |
| local_haplotype_construction | Long reads supply additional consensus paths through run-length inference, phase-grouped edit voting and correction of similar-length backbones. | These procedures synthesize sequences across reads. The extraction does not establish the multiple sequence alignment required by local_msa_consensus or a de Bruijn graph traversal. |
| local_haplotype_construction | The caller bridges one-sided short-read slices into candidate paths using sequence overlap and quality-based disagreement resolution. | The resulting path can span more than either input slice. No local assembly method covers this overlap-based construction. |
| read_likelihood | The caller converts best alignment costs to relative path likelihoods, using affine base alignment, a prefix minimum for one-sided reads and combined run and base alignment costs on long reads. | The alignment-likelihood method requires a pair HMM that sums over alignments. These recurrences select minimum costs. |
| genotype_model | In ambiguous short-read regions, the caller estimates molecule origin from neighboring markers and integrates remote alleles or background composition into genotype scores. | No method describes a fitted local-versus-remote placement mixture. The background is estimated from the sample and supplies no external population genotype prior. |

Slots in which the mapping found no component: variant_filtering.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v2, 127 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
