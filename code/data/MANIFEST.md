# Data manifest

Generated: 2026-09-09T05:28:20Z

| file | size | sha256 |
|---|---|---|
| `raw/clinvar/clinvar.vcf.gz` | 192M | `8cff3c5fb9bad5b2afaee6d3d2df11067349ba31b2c4e3d1bbdeaa5cb2fc098a` |
| `raw/clinvar/clinvar.vcf.gz.tbi` | 616K | `8746c0489687af908ca4250e7d20844cacb7b618b756f5a6900e179886856926` |
| `raw/clinvar/README_variant_summary.txt` | 48K | `9d6808a11d4fff31a73a4aae066dc60b455f0a0923923c2a6aec275ae6b3fbdb` |
| `raw/clinvar/variant_summary.txt.gz` | 432M | `0946d1661f102f39e4a5b37db1e04be2990478eb547cceb21ffb0ba23c7ee78f` |
| `raw/proteingym/clinical_indels.parquet` | 4.0M | `9c9a1a3f7e34b0895574b86e41e13b09309bdd0a2cca83bb3af00f517fabc5ec` |
| `raw/proteingym/clinical_substitutions.parquet` | 10M | `bd5b5ccb2216bb9595a31462a5a76b441e05e27924968ca9c7e2b0083d8eadfe` |
| `raw/proteingym/DMS_indels.parquet` | 17M | `5d0cdd883210217144834e06162c54a98e11dcacc7bcff23863a431345474e34` |
| `raw/proteingym/DMS_substitutions.parquet` | 96M | `22e41fb41ea7da6f857aedf690975b298db06ab472b882aed279161b0369a152` |
| `raw/proteingym/reference_clinical_substitutions.csv` | 2.1M | `cac520507b7fe39884775987e3e0c442a4eacce9b4659d95c4436c7ff354a257` |

Added 2026-12-09, for the comparison with published predictors:

| file | size | sha256 |
|---|---|---|
| `raw/alphamissense/AlphaMissense_aa_substitutions.tsv.gz` | 1.1G | `bc18d954a9aa6b9efab8e40d6d1912e32b774906cd3846a1f51066588e9c176d` |

Source: https://zenodo.org/records/8208688 (CC BY-NC-SA 4.0). Joined to the benchmark by
`scripts/alphamissense_scores.py`; the RefSeq-to-UniProt map it caches comes from the
UniProt ID-mapping service.
