# GenAI-Augmented Rare Variant Classification — README

## Problem

Clinical genetics labs routinely encounter **Variants of Unknown Significance (VUS)** — mutations that can't be confidently classified as pathogenic or benign — especially in rare disease genes with very few confirmed labeled examples. Deep learning classifiers struggle here because there simply isn't enough labeled data to learn from for these genes. This is a live bottleneck in clinical genomics today, not a hypothetical one.

## Why

Generative protein/DNA language models (ESM, Evo) can synthesize additional plausible mutant sequences to augment sparse training data. But generative models can also **hallucinate** — producing sequences that look statistically plausible but are biologically nonsensical — which is a serious, actively-discussed risk in 2026 literature. So the interesting, unresolved question is:

> **Does synthetic data augmentation from generative biological models actually improve rare-variant pathogenicity classification, or does it introduce hallucination-driven noise that hurts more than it helps?**

Answering this rigorously (showing when it helps *and* when it doesn't) is a legitimate, citable research contribution — and it's near-term deployable as a lab tool, not a far-future concept.

## How

1. Establish a real-data-only baseline classifier on rare/low-homology genes (using ProteinGym's clinical splits).
2. Use a generative model (ESM or Evo) to synthesize additional labeled-like variants for those sparse genes.
3. Filter synthetic variants for biological plausibility.
4. Retrain the classifier with real+synthetic data (filtered and unfiltered) and compare against the baseline.
5. Report where augmentation helps, where it doesn't, and why.

---

## Datasets

| Dataset | Use | Access |
|---|---|---|
| **ProteinGym** | Labeled pathogenic/benign variants across 200+ proteins, including clinical benchmark with low-homology (rare-gene-like) splits — exactly the data-scarce regime you're targeting | https://registry.opendata.aws/proteingym/ · Code/docs: https://github.com/OATML-Markslab/ProteinGym |
| **ClinVar** | Cross-check labeled dataset of human variant-phenotype relationships, maintained by NCBI | https://www.ncbi.nlm.nih.gov/clinvar/ (bulk download via FTP) |

## Models

| Model | Use | Access |
|---|---|---|
| **ESM2** | Protein language model — embeddings for classifier input, and mask-filling for generating synthetic mutant sequences | https://github.com/facebookresearch/esm (Apache 2.0) |
| **Evo** | Genomic foundation model — DNA/RNA/protein sequence generation and zero-shot fitness scoring, useful for both generation and plausibility filtering | https://github.com/evo-design/evo |

---

## References to Cite

**Dataset/benchmark:**
Notin, P., Kollasch, A., Ritter, D., van Niekerk, L., Paul, S., Spinner, H., Rollins, N., Shaw, A., Orenbuch, R., Weitzman, R., Frazer, J., Dias, M., Franceschi, D., Gal, Y., & Marks, D. (2023). ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design. *Advances in Neural Information Processing Systems 36 (NeurIPS 2023 Datasets and Benchmarks Track)*.

Landrum, M.J., Chitipiralla, S., Brown, G.R., et al. (2020). ClinVar: improvements to accessing data. *Nucleic Acids Research*, 48(D1), D835–D844.

**Generative/foundation models:**
Lin, Z., Akin, H., Rao, R., Hie, B., Zhu, Z., Lu, W., Smetanin, N., Verkuil, R., Kabeli, O., Shmueli, Y., dos Santos Costa, A., Fazel-Zarandi, M., Sercu, T., Candido, S., & Rives, A. (2023). Evolutionary-scale prediction of atomic-level protein structure with a language model. *Science*, 379(6637), 1123–1130.

Nguyen, E., Poli, M., Durrant, M.G., Kang, B., Katrekar, D., Li, D.B., Bartie, L.J., Thomas, A.W., King, S.H., Brixi, G., Sullivan, J., Ng, M.Y., Lewis, A., Lou, A., Ermon, S., Baccus, S.A., Hernandez-Boussard, T., Re, C., Hsu, P.D., & Hie, B.L. (2024). Sequence modeling and design from molecular to genome scale with Evo. *Science*, 386(6723), eado9336.

**Framing the core research question (hallucination risk in generative omics):**
Burger, T. (2026). Keeping generative artificial intelligence reliable in omics biology. *Patterns*, 7(1), 101417.

---

## Repo Structure

Three top-level folders: everything runnable in `code/`, the GPU launcher in `train/`,
everything written in `paper/`.

```
code/
  data/raw/proteingym/    ProteinGym parquet benchmarks + clinical reference file
  data/raw/clinvar/       ClinVar variant_summary + GRCh38 VCF
  data/processed/         train/val/test splits + protein_manifest.csv
  data/MANIFEST.md        size + sha256 of every raw file
  external/               shallow clones: ProteinGym, esm, evo
  generation/             ESM2/Evo synthesis + plausibility filtering  (TODO)
  models/                 classifier training + evaluation             (TODO)
  results/                figures/, tables/, logs/
  scripts/                download_data.sh, build_splits.py
  notebooks/              exploration
  pyproject.toml          uv project definition (all dependencies)
  uv.lock                 resolved lockfile, committed
  .python-version         pinned to 3.11
  .venv/                  created by `uv sync`, not committed
  README.md               environment, data, splits, next steps

train/
  launch.sh               one command: provision a free Colab GPU, run, retrieve
  remote_pipeline.py      the stages, executed on the VM
  pyproject.toml          separate uv project (needs Python >=3.13 for colab-cli)
  README.md               why it is separate, and how to configure the run

paper/
  main.tex                root document (Overleaf-ready)
  sections/               01_introduction ... 06_discussion
  references.bib          the 5 citations above, verified DOIs
  refs/                   PDFs of all 5
  figures/                final figures
  notes/experiment_plan.md   the 5 steps above, turned into a runnable grid
  README.md

README.md                 this file
```

## Status (2026-09-09)

Downloaded and verified:

- ProteinGym `clinical_substitutions.parquet` — **2,525 proteins, 62,727 labelled
  variants** (32,000 pathogenic / 30,727 benign), median **12** labelled variants per
  protein. Also `clinical_indels`, `DMS_substitutions`, `DMS_indels`.
- ClinVar `variant_summary.txt.gz` (443 MB) + GRCh38 VCF (193 MB), release of 2026-09-09.
- Source repos: ProteinGym, ESM, Evo (`code/external/`).
- All 5 reference PDFs (`paper/refs/`).

Built:

- uv project (`code/pyproject.toml` + `code/uv.lock`) with torch / fair-esm / sklearn,
  Python pinned to 3.11. Dependencies are managed with `uv add`, never pip.
- Within-protein train/val/test splits, tagged by sparsity tier
  (`ultra_sparse` ≤10 variants, `sparse` 11–30, `moderate` 31–100, `rich` >100)
  via `code/scripts/build_splits.py`.

Two open decisions before methods can be written — both in
`paper/notes/experiment_plan.md`:

1. **How to define "low homology".** The ProteinGym clinical reference file ships MSA
   filenames but no depth/Neff column, so low-homology cannot be read off directly.
   Current stand-in: labelled-variant count as the scarcity proxy.
2. **~~Where to get GPU time.~~ Resolved** — `train/launch.sh` runs the full pipeline on a
   free Google Colab GPU via `google-colab-cli`. The pipeline itself was first proven
   end-to-end on CPU with ESM2-8M (see `code/README.md`), so the GPU run is a change of
   flags rather than a debugging session.

## Reproduce

```bash
bash code/scripts/download_data.sh          # re-fetch every external resource
cd code
uv sync                                     # exact locked environment
uv run python scripts/build_splits.py       # rebuild splits (seed 0)
```
