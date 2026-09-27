# Did the two policies receive the same molecules?

`synthetic_neighbour_1x`: 2,763 variants over 489 proteins.
`synthetic_threshold_1x`: 2,763 variants over 489 proteins.
Shared: 2,763 variants.

Checked 2763 shared variants for identical embeddings and zero-shot scores.

## Verified

Same variants, same proteins, identical mutated sequences, and identical embeddings and zero-shot scores where feature files were supplied. Any downstream difference between these two arms is attributable to the label assignment and to nothing else.

## Label disagreement

The two policies assign different labels to **49.9%** of the 2,763 shared variants.

- `synthetic_neighbour_1x` calls 53.9% pathogenic.
- `synthetic_threshold_1x` calls 30.6% pathogenic.

