# Third-party data and models

The MIT licence in `LICENSE` covers **the code and manuscript in this repository only**.
None of the data or model weights are redistributed here — the pipeline downloads them
from their original sources — and each carries its own terms:

| Resource | Source | Terms |
|---|---|---|
| ProteinGym benchmark | AWS Open Data / OATML-Markslab | MIT (see the ProteinGym repository) |
| ClinVar | NCBI | Public domain; NCBI asks that it be cited, not that it be licensed |
| ESM2 weights | Meta AI (`facebookresearch/esm`) | MIT |
| Evo | `evo-design/evo` | Apache 2.0 (referenced but unused here) |

Anyone reproducing this work downloads these directly via
`code/scripts/download_data.sh`; SHA-256 checksums of the exact files used are recorded
in `code/data/MANIFEST.md`.

Reference PDFs in `paper/refs/` are deliberately excluded from version control:
they are publisher copies of published articles, freely retrievable from the DOIs in
`paper/references.bib`, but not ours to redistribute.
