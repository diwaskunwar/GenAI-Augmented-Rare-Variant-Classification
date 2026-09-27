# Collaboration and work tracking

Who is doing what on this paper, what is finished, and what is still open. Update this
file as things move; it is the shared record for all three authors.

Paper: *The Label, Not the Sequence: Locating the Failure Mode of Generative Data
Augmentation for Rare-Variant Classification.*
Build with `bash paper/build.sh` → `paper/build/` (PDF and DOCX).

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
| Manuscript: Background, clinical framing | `paper/sections/01_background.tex` | Anil, Diwas |
| Manuscript: Methods | `paper/sections/02_methods.tex` | Diwas, Pushkar |
| Manuscript: Results, case study | `paper/sections/03_results.tex` | Diwas, Anil |
| Manuscript: Discussion, Conclusions | `paper/sections/04_discussion.tex`, `05_conclusions.tex` | All three |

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
- [x] ClinVar VUS deployment set prepared and verified against the reference sequences
- [x] Contested-label sensitivity analysis
- [x] SDHC case study
- [x] Six figures, all generated from the result files
- [x] 114 tests passing, no model weights or network required
- [x] Manuscript in Springer submission format; repository published

### Open — blocking submission

| # | Item | Owner | Notes |
|---|---|---|---|
| 1 | Confirm the *Authors' contributions* statement | All three | Each person confirms their own line. Source comment in `paper/sections/07_declarations.tex` |
| 2 | ORCID identifiers | All three | Register at orcid.org if you do not have one; add to `paper/main.tex` |
| 3 | Decide repository visibility | Diwas | Currently private. The manuscript's Declarations state the code is released, so that only becomes true when it goes public |

### Open — would strengthen the paper

| # | Item | Owner | Why it matters |
|---|---|---|---|
| 4 | Augmentation grid at ESM2-150M | Diwas | **The reviewer's first question.** Reported effects come from ESM2-8M. In progress: `bash train/supervise.sh` now relaunches after a reclaimed session and every stage resumes from what is on disk. Train and test features are already done and cached in `train/artifacts/` |
| 5 | Ratio sweep (5x, 20x) | Diwas | Claim C4 is untested; only 1x was run. Run it with `RATIOS=1,5 bash train/supervise.sh` once item 4 lands |
| 6 | Clinical review of the contested-variant set | Anil | See below |
| 7 | Score the VUS deployment set | Diwas, Anil | Set is built and verified (`data/processed/vus_input.parquet`, 27,794 variants over 1,419 genes); the GPU scoring stage runs as part of `train/supervise.sh`. Anil's read on which genes get reordered is the part that makes it a result rather than a measurement |
| 8 | Conservation filter | Pushkar | Specified in Methods but unimplemented; needs the per-protein MSA download |
| 9 | Evo comparison | Pushkar | Referenced but unused; all generation is ESM2 |

---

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
uv run pytest -q                   # 114 tests, no weights or network needed
bash scripts/run_pipeline.sh       # CPU stages
bash ../train/launch.sh            # GPU stages on Colab
cd ../paper && bash build.sh       # rebuild PDF and DOCX
```

Tables and figures in the manuscript are generated from `code/results/`, never typed in
by hand. If you change an experiment, rebuild and the paper updates.

Run `uv run pytest -q` before pushing. The tests exist because most ways this pipeline
breaks are silent: an inverted sign convention and generation reconstructing held-out
test variants both got through review and were caught only by running things.
