# Collaboration and work tracking

Who is doing what on this paper, what is finished, and what is still open. Update this
file as things move; it is the shared record for all three authors.

Paper: *The Label, Not the Sequence: Locating the Failure Mode of Generative Data
Augmentation for Rare-Variant Classification.*
Build with `bash paper/build.sh` → `paper/raw/build/` (PDF and DOCX).
Assemble the journal package with `bash paper/build_submission.sh` → `paper/submission/`.

---

## Authors

| | Field | Role on this paper |
|---|---|---|
| **Diwas Kunwar** (corresponding) | Artificial intelligence engineering | Study conception, experimental protocol, pipeline implementation, running experiments, drafting |
| **Pushkar Niroula** | Artificial intelligence engineering | Generation and evaluation procedure design, analysis of results |
| **Anil Bhusal** | Pharmaceutical sciences (B.Pharm) | Variant interpretation, clinical relevance, label-reliability assessment, what the findings mean for laboratory practice |

These roles are what the manuscript's *Authors' contributions* statement currently says.
**Each author must confirm their own line is accurate before submission.** Journals treat
authorship statements as a research-integrity matter, not a formality.

---

## Ownership by area

| Area | Files | Owner |
|---|---|---|
| Data preparation, splits | `code/scripts/build_splits.py`, `make_proof_subset.py` | Diwas |
| ESM2 features, training, evaluation | `code/models/` | Diwas |
| Generation and labelling policies | `code/generation/synthesize.py` | Diwas, Pushkar |
| Plausibility filters | `code/generation/filters.py` | Pushkar |
| ClinVar cross-check, label reliability | `code/scripts/clinvar_crosscheck.py`, `sensitivity_contested.py` | Anil (interpretation), Diwas (implementation) |
| Estimator comparison | `code/scripts/pooled_vs_pergene.py` | Diwas |
| VUS deployment set and scoring | `code/scripts/build_vus_input.py`, `score_vus.py` | Diwas (implementation), Anil (interpretation) |
| Figures | `code/scripts/make_figures.py` | Diwas |
| GPU runs | `train/` | Diwas |
| Manuscript: Background, clinical framing | `paper/raw/sections/01_background.tex` | Anil, Diwas |
| Manuscript: Methods | `paper/raw/sections/02_methods.tex` | Diwas, Pushkar |
| Manuscript: Results, case study | `paper/raw/sections/03_results.tex` | Diwas, Anil |
| Manuscript: Discussion, Conclusions | `paper/raw/sections/04_discussion.tex`, `05_conclusions.tex` | All three |

---

## Status

### Done

- [x] Data pipeline: ProteinGym + ClinVar download, checksums, within-protein splits
- [x] Label-reliability analysis: 12.1% of matched variants contested between laboratories
- [x] Unlabelled deployment set: 626,880 ClinVar VUS in the benchmark's proteins
- [x] Baseline classifiers and zero-shot scoring
- [x] Generation with two labelling policies; verified bit-for-bit identical sequences
- [x] Plausibility filters (BLOSUM62, score floor, embedding)
- [x] Four-arm grid at ESM2-8M over 539 proteins
- [x] Full ESM2-150M baseline over 1,512 proteins, all tiers and methods
- [x] Per-gene versus pooled-across-genes estimator comparison, both scales
- [x] Cold-start case: score a gene that contributed no labels of its own
- [x] Robustness of the estimator result on genes that can carry a per-gene AUROC
- [x] Mechanism check: does the gain track label scarcity? (it does not)
- [x] ClinVar VUS deployment set prepared and verified against the reference sequences
- [x] Contested-label sensitivity analysis
- [x] SDHC case study
- [x] Six figures, all generated from the result files
- [x] 151 tests passing, no model weights or network required
- [x] Manuscript in Springer submission format
- [x] Four-arm grid at ESM2-150M over 1,512 proteins (completed 2026-09-27)
- [x] Deployment run: 27,794 ClinVar VUS over 1,419 proteins scored under all four arms
- [x] Bibliography expanded from 5 to 17 references, every entry verified against the
      publisher record (2026-10-12)

### Open — blocking submission

| # | Item | Owner | Notes |
|---|---|---|---|
| 1 | Confirm the *Authors' contributions* statement | All three | Each person confirms their own line. Source comment in `paper/raw/sections/07_declarations.tex` |
| 2 | ORCID identifiers | All three | Register at orcid.org if you do not have one; add to `paper/raw/main.tex` |
| 3 | Decide repository visibility | Diwas | Currently private. The manuscript's Declarations state the code is released, so that only becomes true when it goes public |
| 3b | Decide whether the title still fits | All three | *The Label, Not the Sequence* describes the original thesis, which still holds. But the paper now also carries a positive recommendation — fit across genes, not per gene — that is arguably the most actionable thing in it and is invisible from the title. Three options: leave it, widen the subtitle, or lead with the estimator result. This is an authorship judgement, not a technical one, so it is not being changed unilaterally |

### Open — would strengthen the paper

| # | Item | Owner | Why it matters |
|---|---|---|---|
| 5 | Ratio sweep (5x, 20x) | Diwas | Claim C4 is untested; only 1x was run. Cheap now that the Kaggle path works: ~2.8 GPU-hours for 5x |
| 6 | Clinical review of the contested-variant set | Anil | See below |
| 7b | Clinical read on the VUS deployment result | Anil | The scoring is done (`results/tables/vus_deployment.csv`): augmentation changes the call on up to 22.1% of 27,794 real VUS. Which genes get reordered, and whether the direction is clinically tolerable, is the part that makes it a result rather than a measurement. Start from `results/tables/vus_top_movers.csv`, which carries VariationIDs |
| 8 | Conservation filter | Pushkar | Specified in Methods but unimplemented; needs the per-protein MSA download |
| 9 | Evo comparison | Pushkar | Referenced but unused; all generation is ESM2, so the paper's thesis rests on one generator |
| 10 | Second classifier family | Diwas | Everything is logistic regression. If the per-gene failure is partly an artefact of that choice the central negative result softens. CPU-only, features already on disk |
| 11 | Generation variance | Diwas | One synthetic sample per policy; the spread over generation seeds is not characterised |

---

## What changed on 2026-09-27

The paper gained a positive result to sit beside the null one, and two of the day's checks
went against what we first wrote. Both are in `paper/notes/claims.md` in full.

**New finding.** One classifier fitted across all genes beats one fitted per gene by
+0.173 macro per-gene AUROC at ESM2-150M and +0.125 at ESM2-8M. It holds when the scored
gene contributes no labels at all (+0.130), and strengthens to +0.143 on the genes that
can carry a per-gene AUROC individually. Roughly twice the largest augmentation effect
that survived testing anywhere, with no generated sequences and no manufactured labels.

**Two claims we withdrew after checking.**

1. That pooling also beats the untrained zero-shot score. It does over all genes, but not
   once genes too sparse to evaluate are removed. Withdrawn everywhere it appeared.
2. That the mechanism is sample starvation. If it were, the gain would fall as a gene's
   training set grows. It is flat (Spearman −0.018, p = 0.58). The Discussion's
   explanation was rewritten around what the data support.

Both checks could have gone the other way, and in each case the version that omitted the
check was the more impressive one. Flagging them here so neither gets quietly restored.

## Two numbers Anil should look at first

Preparing the deployment set turned up two facts that bear on clinical use, and neither
is an artefact of our implementation:

1. **4.3% of ClinVar's uncertain variants in these genes do not match the benchmark's
   protein sequence.** ClinVar records a change against the submitter's transcript; the
   benchmark pins one RefSeq protein. Where they disagree on isoform the substitution
   lands on a different residue or past the end of the sequence. Is 4.3% in line with
   what you would expect from isoform drift, or does it point at something else?

2. **43.7% of the pool sits in a protein longer than ESM2 can read (1,022 residues).**
   That is a hard ceiling on this whole class of method, and it falls on exactly the
   large multi-domain genes rare-disease panels are full of. Which genes on a panel you
   would actually order does this exclude?

Both are in Methods now. A clinical read on what they mean for practice would strengthen
that section considerably.

## Item 6: clinical review of the contested set

`code/data/processed/clinvar_contested.parquet` holds the **6,617** benchmark variants
where ClinVar records conflicting classifications between submitting laboratories, while
the benchmark assigns each a confident binary label. The SDHC case study in
Section 3.5 walks through one gene in detail.

If Anil reviews a sample of these and forms a view on *why* laboratories disagree
— recurrent gene families, particular substitution classes, variants resting on a single
submitter — that becomes a real methodological contribution and belongs in Methods and
Results, not just in the interpretation.

**It is not in the manuscript yet, and must not be added until the review actually
happens.** Writing that a clinical review was performed when it was not is the kind of
claim that ends a submission if a reviewer probes it. Once it is done, say so and it can
be written up properly.

---

## Working on this

```bash
cd code && uv sync                 # environment, exact versions from uv.lock
uv run pytest -q                   # 151 tests, no weights or network needed
bash scripts/run_pipeline.sh       # CPU stages
bash ../train/launch.sh            # GPU stages on Colab
cd ../paper && bash build.sh       # rebuild PDF and DOCX
```

Tables and figures in the manuscript are generated from `code/results/`, never typed in
by hand. If you change an experiment, rebuild and the paper updates.

Run `uv run pytest -q` before pushing. The tests exist because most ways this pipeline
breaks are silent: an inverted sign convention and generation reconstructing held-out
test variants both got through review and were caught only by running things.
