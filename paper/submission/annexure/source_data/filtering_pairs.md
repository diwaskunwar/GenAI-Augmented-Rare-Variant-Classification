# What filtering does to each arm

One pair per arm run both filtered and unfiltered, at each encoder scale, ratio, policy and tier, scored by the paired per-gene change against the shared baseline. Pairs per scale: ESM2-150M 18, ESM2-650M 12, ESM2-8M 6.

| count | value |
|---|---:|
| pairs | 36 |
| augmentation helped | 27 |
| augmentation hurt | 9 |
| helped, filtering reduced the benefit | 24 |
| helped, filtering turned it negative | 4 |
| hurt, filtering made it positive | 0 |
| hurt, filtering made it worse | 5 |
