# Did the two policies receive the same molecules?

`synthetic_neighbour_1x`: 10,992 variants over 1,511 proteins.
`synthetic_threshold_1x`: 10,992 variants over 1,511 proteins.
Shared: 10,992 variants.

Checked 10992 shared variants for identical embeddings and zero-shot scores.

## Verified

Same variants, same proteins, identical mutated sequences, and identical embeddings and zero-shot scores where feature files were supplied. Any downstream difference between these two arms is attributable to the label assignment and to nothing else.

## Label disagreement

The two policies assign different labels to **30.6%** of the 10,992 shared variants.

- `synthetic_neighbour_1x` calls 31.4% pathogenic.
- `synthetic_threshold_1x` calls 12.1% pathogenic.

The disagreement is one-sided: **81.6%** of it is `synthetic_neighbour_1x` calling a variant pathogenic where `synthetic_threshold_1x` calls it benign. Two policies disagreeing at random would split near 50%. One policy is therefore manufacturing a systematically more benign training set than the other, from the same molecules.

