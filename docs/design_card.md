# Design card: LinkWhiten (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.095 | 0.071 |
| VAMB | 0.273 | 0.214 |
| SemiBin2 | 0.091 | 0.071 |
| QuickBin | 0.207 | 0.214 |
| CONCOCT | 0.300 | 0.214 |

VAMB, QuickBin and CONCOCT explain the largest share of this tool's components alone (0.214).

## Outside the library

RUS is 0.571: the slot-weighted share of this tool's components whose method no reference tool uses.

The reference tools score 0.429 to 0.714 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.143, related_in_field 0.000, textbook 0.381, none_recorded 0.048. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| composition_features | `composition_features/linear_transform/discriminant_projection/within_contig_whitened` | textbook | Linear discriminant analysis (Fisher 1936); the between-class and within-class eigenproblem for several classes is credited to Rao (1948). | binner.py:63-63; binner.py:65-65 |
| noise_model | `noise_model/depth_uncertainty/sampling_error_of_mean/delta_method_log` | textbook | Standard error of a mean and the delta method (standard statistics). | binner.py:77-77; binner.py:78-78; binner.py:160-160 |
| noise_model | `noise_model/composition_uncertainty/length_dependent_variance/fixed_constants` | textbook | Multinomial sampling variance of k-mer frequencies falls with sequence length (standard statistics). | binner.py:94-94; binner.py:95-95 |
| noise_model | `noise_model/composition_uncertainty/within_contig_covariance/fragment_residuals` | none_recorded | - | binner.py:44-44; binner.py:48-48 |
| distance | `distance/noise_normalised_statistic/variance_weighted_sum/shift_shape_decomposition` | textbook | Chi-square type distance, squared differences divided by their variances (standard statistics). | binner.py:101-101; binner.py:107-107 |
| auxiliary_evidence | `auxiliary_evidence/read_pair_links/hard_link_grouping/gated_union_find` | published_in_field | Binnacle (Muralidharan et al. 2021) builds scaffolds from paired-end links and bins the scaffolds as units. | binner.py:131-131; binner.py:151-151; bam_links.py:211-211 |
| refinement | `refinement/merge/statistical_merge_test/information_criterion` | textbook | Model selection by the Bayesian information criterion (Schwarz 1978). | binner.py:304-304; binner.py:305-305 |
| refinement | `refinement/split/mixture_model_split/two_component_em` | textbook | Splitting a cluster in two when a two-component Gaussian model has a better Bayesian information criterion, as in X-means (Pelleg and Moore 2000). | coverage_modes.py:106-106; coverage_modes.py:32-32; coverage_modes.py:181-181 |

## Not measured

No unmapped items.

Slots in which the mapping found no component: graph_construction.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: claude-sonnet-5-5, prompt version not recorded, 112 anchors checked against the source.
- Mapper: claude-opus-5-5, prompt version not recorded.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
