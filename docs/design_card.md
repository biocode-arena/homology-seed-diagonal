# Design card: seed-diagonal (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.533 | 0.571 |
| diamond-ultra | 0.397 | 0.571 |
| mmseqs | 0.543 | 0.714 |
| mmseqs-s75 | 0.543 | 0.714 |
| last | 0.533 | 0.571 |
| diamond-fast | 0.404 | 0.571 |
| blastp | 0.404 | 0.571 |

mmseqs and mmseqs-s75 explain the largest share of this tool's components alone (0.714).

## Outside the library

RUS is 0.286: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.250; counting them as unexplained gives 0.438.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.286, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| seeding | `seeding/exact_words/contiguous_exact_word/unlisted` | published_in_field | RAPSearch2 matches exact 6-mers of a reduced alphabet, BLAT requires matches of its k-mer index (abstract), MMseqs2 can switch off similar k-mers with --exact-kmer-matching, and Edgar counted exact k-mers of compressed alphabets (abstract). | main.cpp:35-35; main.cpp:171-171; main.cpp:82-82; main.cpp:178-178; main.cpp:180-180; main.cpp:198-198; main.cpp:199-199; main.cpp:200-200 |
| statistics | `statistics/uncalibrated_scores/score_threshold_without_significance/unlisted` | published_in_field | DHR ranks by inner-product similarity and reports no E-value in the text read, the Lambda paper notes that SANS lacks E-value statistics, and Kaiju cuts by match length and a score threshold. | main.cpp:153-153; main.cpp:215-215; main.cpp:217-217; main.cpp:220-220; main.cpp:249-249; main.cpp:250-250 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| index | An exact-only query word table stores all valid overlapping query-word occurrences and is probed by streamed target words to restrict candidates to pairs sharing a word. | No method fits the literal description: word_tables is the appropriate family, but query_word_table explicitly includes neighbourhood words, which are absent here; database_word_table and double_indexing place tables on different sides. An unlisted variant cannot remove a method-level requirement. The candidate-restricting word-table mechanism is in scope; its dense-array and linked-list layout are not separate choices. |
| scoring_system | Final ranking combines the full global, full local and first-seed window scores as G + 4L + 2F. | No family or method fits a hand-set combination of distinct alignment and filter scores; matrix_with_affine_gaps covers the constituent scoring rule, not their aggregation, and learned_scoring requires a trained model. The aggregation is one methodological choice; its coefficient values are not separate components. |

Slots in which the mapping found no component: index.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 223 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
