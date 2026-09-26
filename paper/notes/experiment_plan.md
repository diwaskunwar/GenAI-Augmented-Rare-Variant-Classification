# Experiment plan

Maps the 5 README steps onto concrete, runnable experiments.

## Step 1 — Real-data-only baseline
- Input: `code/data/processed/variants_{train,val,test}.parquet` (built by `scripts/build_splits.py`).
- Splits are **within-protein**, because the clinical use case is "predict an unseen
  variant in a gene where a few variants are already classified".
- Features: ESM2 per-variant representations. Three baselines worth having:
  1. Zero-shot ESM2 log-odds (wild-type marginal) — no training, strong reference point.
  2. Logistic regression on mean-pooled ESM2 embeddings of the mutated sequence.
  3. Small MLP head on the embedding difference (mutant − wild-type at the mutated position).
- Metrics: AUROC, AUPRC, and Spearman, **reported per sparsity tier**
  (`ultra_sparse` ≤10, `sparse` 11–30, `moderate` 31–100, `rich` >100 labelled variants).

## Step 2 — Generation
- ESM2 masked-token sampling at the variant position (and at neighbouring positions
  for context-shifted variants), conditioned on the wild-type sequence.
- Labels for synthetic variants are *inherited*, not observed. Two labelling policies
  must be compared, because this choice is where the hallucination risk enters:
  - **Neighbour-inherit**: synthetic variant takes the label of the seed variant.
  - **Score-threshold**: label assigned by a zero-shot fitness score cut-off.
- Budget sweep: 1x, 5x, 20x synthetic-to-real ratio per protein.

## Step 3 — Plausibility filter
Candidate filters, evaluated as an ablation (this is the paper's methodological core):
- Evo / ESM2 pseudo-likelihood floor relative to the wild-type sequence.
- Substitution-matrix (BLOSUM62) sanity bound.
- Position conservation from the ProteinGym MSA for that protein.
- Distance-to-nearest-real-variant in embedding space (rejects off-manifold samples).

## Step 4 — Retrain and compare
Grid: {baseline} x {unfiltered augmentation} x {filtered augmentation} x {1x, 5x, 20x}
x {4 sparsity tiers}. Fixed seeds, 5 repeats, paired tests across proteins.

## Step 5 — Report
The contribution is the *conditional* answer: the tier and filter settings where
augmentation gives a real lift, and the settings where it injects label noise.
A negative result on `rich` proteins is expected and worth reporting.

## Known gaps to resolve
- **Low-homology split is not yet defined.** `reference_files/clinical_substitutions.csv`
  ships MSA filenames but no depth/Neff column, so "low homology" cannot be read off
  directly. Options: (a) compute Neff from the ProteinGym MSAs (large download, per
  protein), or (b) use labelled-variant count as the scarcity proxy — which is what
  `build_splits.py` currently does. Decide before the methods section is written.
- **Compute.** No model is run on the local machine (Intel Mac: no CUDA, no MPS — CPU
  inference is too slow to be worth it, and Evo needs flash-attention). Model code is
  written and reviewed locally, then executed on Colab / a university cluster / a rented
  GPU, where `uv sync` against the committed `uv.lock` reproduces the environment and
  resolves torch to a current CUDA build. Add Evo there with `uv add evo-model`.
- ClinVar cross-check requires mapping ClinVar's genomic coordinates to ProteinGym's
  RefSeq protein IDs + `mutant` strings (e.g. `R327Q` on `NP_006205.1`).
