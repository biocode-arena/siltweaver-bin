# Design card: SiltWeaver (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.054 | 0.033 |
| VAMB | 0.105 | 0.067 |
| SemiBin2 | 0.053 | 0.033 |
| QuickBin | 0.446 | 0.366 |
| CONCOCT | 0.056 | 0.033 |

QuickBin explains the largest share of this tool's components alone (0.366).

## Outside the library

RUS is 0.567: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.431; counting them as unexplained gives 0.680.

The reference tools score 0.429 to 0.714 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.056, related_in_field 0.056, textbook 0.414, none_recorded 0.042. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| auxiliary_evidence | `auxiliary_evidence/sequence_overlap/end_overlap_links/exact_suffix_prefix` | related_in_field | No binner of this file computes suffix-prefix overlaps of contig ends from the sequences. GraphBin (Mallawaarachchi et al. 2020) uses adjacency of contigs in the assembly graph to refine bins; it takes the links from the assembler and does not compute overlaps, so version 2 maps it to assembly_graph/graph_label_propagation and keeps it here only as the closest related use. | contacts.hpp:31-58; contacts.hpp:49-58; contacts.hpp:94-101 |
| auxiliary_evidence | `auxiliary_evidence/read_pair_links/hard_link_grouping/gated_union_find` | published_in_field | Binnacle (Muralidharan et al. 2021) builds scaffolds from paired-end links and bins the scaffolds as units. | contacts.hpp:365-375; metric.hpp:185-202; metric.hpp:196-202; metric.hpp:162-165 |
| composition_features | `composition_features/linear_transform/discriminant_projection/within_contig_whitened` | textbook | Linear discriminant analysis (Fisher 1936); the between-class and within-class eigenproblem for several classes is credited to Rao (1948). | signature.hpp:334-349; signature.hpp:349-373; signature.hpp:374-411; signature.hpp:374-397; signature.hpp:282-296 |
| noise_model | `noise_model/composition_uncertainty/within_contig_covariance/unlisted` | none_recorded | - | signature.hpp:334-349; signature.hpp:350-372; signature.hpp:349-373 |
| noise_model | `noise_model/composition_uncertainty/length_dependent_variance/fixed_constants` | textbook | Multinomial sampling variance of k-mer frequencies falls with sequence length (standard statistics). | metric.hpp:13-16; signature.hpp:414-438; metric.hpp:108-121; signature.hpp:418-436 |
| noise_model | `noise_model/depth_uncertainty/sampling_error_of_mean/unlisted` | textbook | Standard error of a mean and the delta method (standard statistics). | metric.hpp:13-28; metric.hpp:31-39 |
| distance | `distance/noise_normalised_statistic/variance_weighted_sum/shift_shape_decomposition` | textbook | Chi-square type distance, squared differences divided by their variances (standard statistics). | metric.hpp:108-121; metric.hpp:129-141; metric.hpp:121-141; metric.hpp:144-147 |
| clustering_core | `clustering_core/hierarchical_clustering/agglomerative/statistic_ordered` | textbook | Agglomerative hierarchical clustering (standard cluster analysis). | cluster.hpp:65-75; cluster.hpp:81-109; cluster.hpp:277-279; cluster.hpp:65-69 |
| refinement | `refinement/merge/statistical_merge_test/threshold_tests` | textbook | Model selection by the Bayesian information criterion (Schwarz 1978). | modes.hpp:196-224; modes.hpp:134-157; modes.hpp:161-168; modes.hpp:218-224; modes.hpp:259-286 |
| refinement | `refinement/split/mixture_model_split/unlisted` | textbook | Splitting a cluster in two when a two-component Gaussian model has a better Bayesian information criterion, as in X-means (Pelleg and Moore 2000). | split.hpp:13-18; split.hpp:25-43; split.hpp:69-82; split.hpp:280-307; split.hpp:343-352 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| composition_features | The program selects a local strand and reading frame using stop-delimited spans and adds a square-root frequency profile of the 64 codons counted in that frame. | No composition method represents frame-selected codon usage. The multi_k mapping accounts for the selected five- and six-base motif profile. |
| coverage_features | Each sample contributes the square root of its mean depth, and pooled profiles average these transformed values by effective depth weight. | The absolute_depth family offers only raw_mean and log_mean. A square root preserves absolute abundance but fits neither method. |
| coverage_features | The program corrects square-root depth using sample-specific GC trends validated on physical links and can adjust the reference again using a within-bin GC trend during recruitment. | No coverage method covers GC-dependent bias correction. The log ratio is a regression response, not the stored per-sample depth feature. |
| noise_model | The program calibrates common and sample-specific fractional depth scatter from physical contacts, then shrinks bin-local scatter estimates toward the global values and adjusts recruitment scores for the change in covariance volume. | No depth-uncertainty method describes correlated fractional scatter around a profile. This term persists alongside the length-dependent sampling error and measures spread rather than the standard error of a bin mean. |
| auxiliary_evidence | Shared internal DNA and peptide words link sequence tiles, and excess cross-bin matches relative to within-bin duplication can oppose a merge, support a split or penalize recruitment. | No auxiliary method represents internal shared-locus or duplication evidence. These tile matches require neither terminal overlap nor known single-copy markers. |
| refinement | During recruitment the program learns local discriminants for competing bin pairs from their pooled within-bin covariance and uses agreement across folds to adjust candidate scores before repeating neighbor voting. | No refinement method covers a bin-pair-specific discriminant correction. The global composition projection uses same-contig crop variation and acts before clustering. |

Slots in which the mapping found no component: graph_construction.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v1, 261 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
