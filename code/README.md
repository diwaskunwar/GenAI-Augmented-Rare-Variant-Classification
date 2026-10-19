# code/

Everything runnable. The writeup lives in `../paper/`.

## Layout

```
data/raw/proteingym/   ProteinGym parquet benchmarks + clinical reference file
data/raw/clinvar/      ClinVar variant_summary + GRCh38 VCF (+ .tbi)
data/processed/        train/val/test splits + protein_manifest.csv
data/MANIFEST.md       size + sha256 of every raw file, with download date
external/              shallow clones: ProteinGym, esm, evo
generation/            synthesize.py (ESM2 sampling), filters.py (plausibility)
models/                esm_features.py (embeddings + zero-shot), train_eval.py
results/               figures/, tables/, logs/
scripts/               download_data.sh, build_splits.py, clinvar_crosscheck.py,
                       dataset_stats.py, run_pipeline.sh
notebooks/             exploration
tests/                 pytest suite — see "Tests" below
pyproject.toml         uv project definition — all dependencies live here
uv.lock                fully resolved lockfile (commit it)
.python-version        pinned to 3.11
.venv/                 created by `uv sync`; not committed
```

## Environment

Managed entirely by **uv**. `pyproject.toml` + `uv.lock` are the source of truth —
there is no `requirements.txt` and pip is never used directly.

```bash
uv sync                 # create .venv and install the exact locked versions
uv run <command>        # run anything inside that environment
```

Adding a dependency:

```bash
uv add <package>          # runtime dependency
uv add --dev <package>    # tooling / notebooks
```

Python is pinned to 3.11 in `.python-version` (uv otherwise picks the newest
interpreter on the machine, which has no torch wheels for this platform).

**Hardware caveat — do not run models on this machine.** It is an Intel Mac
(x86_64, no CUDA, no MPS). `torch` is therefore pinned to `2.2.2` here, the last
release with macOS x86_64 wheels; on every other platform the constraint is
`torch>=2.2.2`, expressed as two marker-guarded entries in `pyproject.toml`.
Evo is not a dependency at all — it needs CUDA and flash-attention. Write and
inspect model code locally; run it on a GPU box (Colab, cluster, rented instance),
where `uv sync` reproduces the same environment with a current torch.

## Data

Re-download everything:

```bash
bash scripts/download_data.sh
```

| Source | File | Size |
|---|---|---|
| ProteinGym (AWS Open Data) | `clinical_substitutions.parquet` | 10 MB — **primary dataset** |
| ProteinGym | `clinical_indels.parquet` | 4 MB |
| ProteinGym | `DMS_substitutions.parquet` | 96 MB — pretraining / auxiliary signal |
| ProteinGym | `DMS_indels.parquet` | 17 MB |
| ProteinGym repo | `reference_clinical_substitutions.csv` | 2 MB — per-protein metadata |
| ClinVar (NCBI FTP) | `variant_summary.txt.gz` | 443 MB |
| ClinVar | `clinvar.vcf.gz` + `.tbi` | 193 MB |

`clinical_substitutions.parquet` schema: `mutated_sequence`, `target_seq`, `mutant`
(e.g. `R327Q`), `protein_id` (RefSeq, e.g. `NP_006205.1`), `annotation`
(`Pathogenic` / `Benign`).

Scale: **2,525 proteins, 62,727 labelled variants** (32,000 pathogenic / 30,727 benign),
**median 12 labelled variants per protein**. That median is the whole point — this is
already the data-scarce regime the project is about.

## Splits

```bash
uv run python scripts/build_splits.py    # --val-frac 0.15 --test-frac 0.20 --seed 0
```

Splits are made **within each protein**, not across proteins: the clinical question is
"classify a new variant in a gene that already has a handful of classified variants",
so the test set must come from the same genes. Proteins with fewer than 4 labelled
variants are dropped (225 of 2,525).

Proteins are tagged with a sparsity tier so every result can be reported as a function
of label scarcity:

| tier | labelled variants | train | val | test |
|---|---|---|---|---|
| `ultra_sparse` | ≤ 10 | 3,557 | 1,039 | 1,434 |
| `sparse` | 11–30 | 10,333 | 2,546 | 3,339 |
| `moderate` | 31–100 | 13,800 | 3,208 | 4,297 |
| `rich` | > 100 | 12,079 | 2,792 | 3,716 |

Augmentation is expected to help most in `ultra_sparse` and to do nothing (or harm)
in `rich`. That contrast is the paper's main result.

## Pipeline

```bash
bash scripts/run_pipeline.sh          # stages 1-2, CPU only
bash scripts/run_pipeline.sh --gpu    # all six stages, CUDA machine
```

| stage | script | needs |
|---|---|---|
| 0 tests | `pytest` | CPU, no weights |
| 1 splits | `scripts/build_splits.py` | CPU |
| 2 ClinVar cross-check, VUS pool, stats | `scripts/clinvar_crosscheck.py`, `scripts/dataset_stats.py` | CPU |
| 3 ESM2 features + zero-shot scores | `models/esm_features.py` | **GPU** |
| 4 real-data baselines | `models/train_eval.py` | CPU (needs stage 3 output) |
| 5 synthesis + filtering | `generation/synthesize.py`, `generation/filters.py` | **GPU** (the `blosum` filter alone is CPU) |
| 6 retrain and compare | `models/train_eval.py` per arm | CPU |

`models/esm_features.py` and `generation/synthesize.py` **refuse to start without CUDA**
unless `--allow-cpu` is passed. That guard is deliberate — it stops a stray local run
from burning hours on this laptop.

## What has been run so far

Stages 1-2, on CPU:

- **Splits** — 2,300 proteins, 62,140 variants, within-protein, tiered.
- **ClinVar cross-check** — 54,673 of 60,461 joinable ProteinGym variants (90.4%) matched
  a ClinVar record; 47,545 have a definite ClinVar call, with 12 disagreements.
  **That agreement is not independent validation**: ProteinGym's clinical set is
  Invitae-sourced and Invitae submits to ClinVar, so it mostly measures round-trip
  consistency. What it does prove is that the gene-symbol + HGVS join is correct.
  Full writeup in `data/processed/clinvar_crosscheck.md`.
- **VUS pool** — 626,880 ClinVar variants of uncertain significance in the same 2,360
  proteins, unlabelled (`data/processed/clinvar_vus_pool.parquet`). Ten times the size
  of the labelled set, and the actual deployment target.
- **Stats and figures** — `results/tables/dataset_stats.{csv,md}`,
  `results/figures/variants_per_protein.png`, `results/figures/tier_composition.png`.

| tier | proteins | variants | pathogenic | median variants/protein |
|---|---|---|---|---|
| ultra_sparse | 881 | 6,030 | 37.6% | 7 |
| sparse | 916 | 16,218 | 40.1% | 16 |
| moderate | 404 | 21,305 | 50.6% | 46 |
| rich | 99 | 18,587 | 65.6% | 151 |

Note the class balance is not constant across tiers — sparse proteins skew benign,
rich proteins skew pathogenic. Metrics must therefore be compared within a tier,
never across tiers, and AUPRC has to be read against each tier's own base rate.

## Tests

```bash
uv run pytest -q          # 151 tests, ~35 s, no model weights, no network
uv run ruff check ..      # lint, repository-wide; config in ruff.toml at the root
```

The suite exists because most of the ways this pipeline can be wrong are silent — they
produce plausible numbers rather than errors. Each file pins down one such failure mode:

| file | what it proves |
|---|---|
| `tests/test_esm_indexing.py` | ESM prepends exactly one BOS token, so `tokens[row, pos]` really is 1-based sequence position `pos`. An off-by-one would score the wrong residue for every variant and never crash. Uses the real ESM alphabet; no weights, no download. |
| `tests/test_splits.py` | No variant appears in two splits; every test protein has training data; the `mutated_sequence` actually carries the stated mutation at the stated position; tiers match their own bounds. Runs against the real split files. |
| `tests/test_train_eval.py` | On constructed features where the answer is known, a separating score gives AUROC 1.0, an inverted one 0.0, noise ≈ 0.5, and an untrainable protein falls back to zero-shot instead of emitting NaN. |
| `tests/test_clinvar_parsing.py` | Real ClinVar `Name` strings and real MSA filenames parse correctly; stop-gains are rejected rather than mangled; VUS is never coerced into a class; `STAR_LEVELS` covers all ten review-status values present in the release. |
| `tests/test_filters.py` | BLOSUM keeps K→R and drops W→P, is monotone in its cut-off, and keeps >95% of real clinical variants at the default; the embedding filter judges each protein against its own variants; the conservation stub fails loudly. |

Two real bugs were found this way and fixed:

1. **torch/NumPy ABI mismatch.** torch 2.2.2 (the last Intel-macOS build) is compiled
   against NumPy 1.x, so with NumPy 2.4 both `tensor.numpy()` and `torch.from_numpy()`
   raised `RuntimeError: Numpy is not available`. `esm_features.py` calls `.numpy()` on
   every tensor it produces. Fixed by pinning `numpy<2` and `pandas<3` on
   darwin/x86_64 only, via the same disjoint-marker pattern used for torch.
2. **Unmapped ClinVar review statuses.** `-` and
   `no classifications from unflagged records` fell into a phantom `-1` bucket in the
   agreement-by-evidence-quality table. Both are now mapped, the full set of ten was
   enumerated from the file rather than assumed, and `stream_clinvar()` warns if a
   future release introduces an eleventh.

## Proven end-to-end on CPU (no GPU)

The whole pipeline has been executed with **real ESM2 weights on this laptop**, so the
stages are measurements rather than intentions.

```bash
uv run python scripts/make_proof_subset.py     # 539 proteins <=400 residues
bash scripts/run_pipeline.sh                    # CPU stages
```

`make_proof_subset.py` keeps every protein whose sequence is at most 400 residues — a
deterministic rule, no sampling — giving 539 proteins / 7,605 variants across all four
tiers. `data/processed/proof/README.md` records what that subset cannot show.

Measured on this machine (Intel x86_64, `esm2_t6_8M_UR50D`, batch 8):

| stage | scale | wall time |
|---|---|---|
| features, train split | 4,710 variants | 11 min |
| features, val split | 1,230 variants | 3 min |
| features, test split | 1,665 variants | slower per variant — see note |
| generation, 1x | 2,763 synthetic | ~4 min per policy |
| filtering | 2,763 → 1,874 | seconds |
| training + evaluation | all arms | seconds |

*Note:* batching happens within a protein, so the effective batch is bounded by that
protein's variant count. The test split averages 3.1 variants/protein versus train's
8.7, and runs several times slower per variant despite being smaller. Batching across
equal-length sequences would fix it, and matters far more on a GPU.

### Feature sanity, checked against real output

- Pathogenic variants score **−1.547** mean wild-type-marginal log-odds, benign
  **−0.407** — the expected direction.
- Zero-shot AUROC **0.634** from an 8M-parameter model; no NaNs; every embedding distinct.

### Results (proof scale — validation, not findings)

AUROC change vs the real-data-only baseline, `per_protein_logreg_combo`, ratio 1x, seed 0:

| arm | ultra_sparse | sparse | moderate | rich |
|---|---|---|---|---|
| neighbour unfiltered | **+0.0637** | −0.0069 | 0.0000 | 0.0000 |
| neighbour filtered | +0.0279 | −0.0122 | 0.0000 | 0.0000 |
| threshold unfiltered | +0.0045 | −0.0410 | 0.0000 | 0.0000 |
| threshold filtered | −0.0117 | −0.0439 | 0.0000 | 0.0000 |

`moderate`/`rich` are exactly zero because they were not augmented — a control showing
untouched proteins are unaffected, not a result about variant-rich genes.

The cleanest observation: both policies produced **byte-identical sequences, embeddings
and zero-shot scores** (verified directly) and differ *only* in the manufactured label,
disagreeing on **49.9%** of variants. That alone moves ultra_sparse AUROC by 14x more
for one policy than the other.

Single seed, single ratio, smallest model, length-biased subset, no significance
testing. See `../paper/notes/claims.md` for what this does and does not support —
including the pre-registered claim it **falsified** (filtering never flipped a sign; it
only damped the effect).

## Next steps

Full scale runs on a free Colab GPU: `bash ../train/launch.sh` (see `../train/README.md`).
The remaining open question is how to define low homology — see
`../paper/notes/experiment_plan.md`.
