# The Label, Not the Sequence

**Can we use AI to invent extra training data for rare-disease genetics — and does it actually work?**

Short answer: no, and the reason is not the one the field expects. This repository holds the
experiment, the code, the results and the manuscript.

This README is written for someone new to the intersection of AI and medicine. It assumes no
genetics background. Start here, then read `paper/` for the formal version.

---

## 1. The clinical problem

A child has a rare disease. Doctors sequence their DNA and find a change — say, in the gene
`SDHC`, the amino acid at position 68 is a **S** where it should be, or an **E** where almost
everyone else has an **S**.

Is that change what made the child sick, or is it harmless background variation that everyone
carries a bit of?

If the lab can answer, the family gets a diagnosis. If it cannot, the result goes into the
record as a **VUS — variant of uncertain significance**. A VUS is not a diagnosis. It is a
shrug. Families can wait years.

### Why labs often cannot answer

They need examples. To learn "changes like this one are harmful," a model needs variants in the
*same gene* that have already been classified by laboratories.

For most genes, those barely exist:

| | |
|---|---|
| Proteins in our benchmark | **2,300** |
| Variants with a trusted classification | **62,140** |
| Median per protein | **14** |
| Proteins with 10 or fewer | **881** (38%) |
| ClinVar variants in those same proteins still *unclassified* | **626,880** |

Fourteen examples. That is the entire training set for a typical gene. And there are ten times
more unanswered variants than answered ones.

Worse, the problem is self-reinforcing: **the genes that most need a good predictor are exactly
the genes with the least data to build one.** A well-studied gene like `BRCA1` has thousands of
classified variants. A gene implicated in rare disease last year has eight.

---

## 2. The idea everybody reaches for

AI models called **protein language models** (we use Meta's **ESM2**) have read millions of
protein sequences. They can be asked: *"given this protein, how surprising is it to see an E at
position 68?"* They produce a plausibility score.

So the obvious move: **generate synthetic variants to pad out the training set.** Fourteen real
examples become a hundred. Machine learning likes more data.

This is an active research direction, and the objection usually raised against it is that the
model might invent unrealistic sequences — biological nonsense.

### The hole nobody checks

To *train* on a synthetic variant you need two things:

```
  the sequence   ...A C D E F G H...     ← the model generates this
  the label      harmful / harmless      ← nobody generates this. you make it up.
```

Real variants come with a label earned from clinical evidence — patients, families, functional
assays. A synthetic variant has no patients. **Its label has to be invented by a rule.**

And here is the asymmetry that gives this project its name:

- **A bad sequence can be caught.** You can look at it, score it, compare it to known proteins,
  filter it out. People build exactly these filters.
- **A bad label cannot.** Once it is written into the training table, it is a row of numbers
  identical in form to a row backed by twenty years of clinical evidence. Nothing downstream can
  tell them apart. No filter inspects it. The model simply believes it.

So: is the risk in the sequences, or in the labels?

---

## 3. The experiment, in one example

We made the question answerable by running the same thing twice, changing **only** the labelling
rule — identical sequences, identical model, identical everything else. Then any difference is
caused by the labels and by nothing else. (We verify this bit-for-bit rather than trusting it;
see `code/scripts/verify_policy_identity.py`.)

Two labelling rules, both of which a competent researcher would defend:

- **`neighbour`** — *"it sits where a known harmful variant sits, so call it harmful."*
  Position is what matters.
- **`threshold`** — *"ask ESM2 how disruptive the swap is; if the score is bad enough, call it
  harmful, otherwise harmless."* Chemistry is what matters.

### Worked example: the gene `SDHC`

`SDHC` is 169 amino acids long and causes hereditary paraganglioma–pheochromocytoma. In our data
it has **7 training variants** (6 harmful, 1 harmless) and **2 held-out test variants**. Textbook
sparse gene.

We generated 7 synthetic variants from 3 seed positions. **The seven sequences are byte-identical
under both rules.** Only the labels differ:

| synthetic | from seed | ESM2 score | `neighbour` says | `threshold` says |
|---|---|---|---|---|
| S68W  | S68P  | −0.791 | harmful | harmful |
| G75T  | G75R  | −0.553 | harmful | harmful |
| S68E  | S68P  | −0.266 | harmful | **harmless** |
| G75A  | G75D  | +0.282 | harmful | **harmless** |
| G75L  | G75D  | +0.384 | harmful | **harmless** |
| H127I | H127R | +0.954 | harmful | **harmless** |
| H127L | H127Y | +2.073 | harmful | **harmless** |

**Five of seven disagree.** Same molecules. Both rules defensible. And notice the failure modes
are instructive in opposite directions:

- `neighbour` calls `H127L` harmful even though ESM2 scores it **+2.073** — the model thinks that
  swap is *more* natural than the original amino acid.
- `threshold` quietly manufactures a training set that is far more "harmless" than the real one.

Neither rule is stupid. That is the point. A lab picks one, and never sees what the other would
have produced.

---

## 4. Two real families

Every number below is from this repository's own data files, not from memory. The point of
putting two cases side by side is that the same question lands completely differently
depending on which child walks in.

### Case A — a child who is not growing. This is exactly our problem.

A seven-year-old is far below the growth curve. No growth-hormone deficiency, nothing on the
scans. The paediatrician sequences a panel of growth genes and finds a single amino-acid
change in **`SHOX`**, a gene in the region shared by the X and Y chromosomes that controls
limb growth.

Here is what the lab is working with, from our benchmark:

| | `SHOX` | `GH1` | `STAT5B` |
|---|---|---|---|
| Classified variants, all of history | **10** | 9 | **4** |
| Of those, usable for training | 7 | 5 | 2 |
| Variants in that same gene still unclassified | **90** | 75 | **252** |

`STAT5B` is the one to sit with: **four** variants that anyone has ever classified, against
**252** waiting. Sixty-three unanswered questions for every answered one. Each of those 252 is
a family who was sequenced and told "we found something, and we don't know what it means."

This is the sparse regime the whole study is about. All three sit in our `ultra_sparse` tier —
10 or fewer classified variants — and `STAT5B` is at the far end of it. A lab here
genuinely cannot train a per-gene predictor, which is precisely why generating synthetic
training variants is tempting — and why we tested whether it works.

**Contrast with the common case.** Most achondroplasia — the best-known form of short stature —
is caused by the *same* `FGFR3` change recurring independently in unrelated people. That variant
has been seen thousands of times, is in every database, and a lab answers it in minutes with no
AI at all. `FGFR3` sits in our `moderate` tier with 49 classified variants.

So "short stature" is not one problem. The recurrent variant is solved. The private variant in
`SHOX` that only this one family carries is the hard one, and that is where this work lives.

### Case B — an autistic child. Mostly *not* our problem, and the reason matters.

A three-year-old is diagnosed as autistic. The family asks for genetic testing, hoping for an
explanation. Can a tool like ours help?

Usually no, for two separate reasons, and both are worth understanding because they mark the
edge of what this entire line of research can touch.

**First: most autism is not a single protein.** Autism is strongly heritable, but the heritability
is spread across many common variants of small effect plus rare new mutations, rather than
concentrated in one gene with one typo in it. There is often no single protein to hand a model
and ask "is this amino acid swap harmful?" Our method needs exactly that and has nothing to say
otherwise.

Even where a single gene *is* responsible, it is frequently a kind of change we cannot score at
all. We handle **missense substitutions only** — one amino acid swapped for another. Fragile X
syndrome, a leading single-gene cause of autism, is a stretch of DNA repeated too many times.
That is not a substitution. Our model cannot see it. The same goes for deleted genes, duplicated
chromosome segments, truncations and changes outside the protein-coding sequence.

**Second: where autism *is* monogenic, those genes are comparatively data-rich** — which is the
opposite of the problem we study:

| gene | syndrome | classified variants | our tier | still unclassified |
|---|---|---|---|---|
| `TSC2` | tuberous sclerosis | **376** | rich | 3,619 |
| `SCN2A` | developmental epilepsy / autism | 270 | rich | 1,117 |
| `MECP2` | Rett syndrome | 197 | rich | 351 |
| `SYNGAP1` | intellectual disability / autism | 126 | rich | 527 |
| `CTNNB1` | intellectual disability / autism | **13** | **sparse** | 299 |

Four of those five are in our `rich` tier, where a lab already has enough real labels to train on
and augmentation has the least to offer. `CTNNB1` is the exception — 13 classified
variants, 299 unanswered, squarely in our sparse regime.

And note `TSC2`: 376 classified variants is the most any of these has, and **3,619** variants in
that one gene are still unclassified. "Data-rich" is relative. Nobody is comfortable here.

### What both families should take from our result

Nothing in this repository will get either child a diagnosis today. Our headline finding is a
**negative** one, and it is a warning aimed at method developers:

- If a lab had built a per-gene predictor for `SHOX` and padded its 7 real variants with
  synthetic ones, we find **no gain**: measured gene by gene the change was −0.0241 AUROC,
  indistinguishable from doing nothing (p = 0.55), with 138 of 187 genes not moving at all. The
  tier-level number that first looked like a +0.0637 improvement was an averaging artefact.
- Worse, which way the synthetic labels pointed was decided by a choice nobody writes down. Two
  defensible labelling rules, applied to byte-identical molecules, disagreed on **49.9%** of them.
- The cheaper thing that *does* help is to stop training one model per gene. A single model
  trained across all genes at once beat the per-gene approach by **+0.1245** AUROC
  (p = 0.00014) with the small encoder and **+0.1729** (p = 1e-25) with the larger one, and it
  still scored 0.84 on genes it had never seen a single label from. For `SHOX` with 7 variants,
  that is the difference between a model that cannot be fitted and one that can.

  (The first two bullets are ESM2-8M, the study's primary scale; the third is reported at both.
  Every figure here is traceable to a file in `code/results/tables/` — see `paper/notes/numbers.md`.)

### Can this be used on a real patient?

**No.** This is a methods study, not a diagnostic tool, and it is not validated, registered or
approved for clinical use anywhere. Real variant classification follows the ACMG/AMP guidelines
and is done by qualified laboratory staff who weigh family history, functional assays, population
frequency and much else that no sequence model sees. Computational predictions are *one piece of
supporting evidence* in that process and never the verdict.

What this work is for is the people building those computational predictions — so that the tools
that eventually do reach the clinic are not quietly trained on labels somebody invented.

---

## 5. What we used

| | |
|---|---|
| **Benchmark** | ProteinGym clinical substitution set — real variants, real labels |
| **Clinical database** | ClinVar (GRCh38), for the unclassified variants and for label-reliability checks |
| **AI model** | ESM2, three sizes: 8M, 150M (19× larger) and 650M |
| **Classifier** | Logistic regression on ESM2 embeddings + the zero-shot score; the central comparison repeated with gradient boosting, a random forest and a small neural network |
| **Published predictors** | 31 scores from ProteinGym's clinical files (dbNSFP 4.4a and its own baselines), plus AlphaMissense joined on identical protein sequence |
| **Compute** | Free Kaggle GPU kernels (Tesla T4). The whole project cost £0 |
| **Language** | Python 3.11, dependencies via `uv`, 164 automated tests |

Everything is run four ways (`neighbour`/`threshold` × filtered/unfiltered) at 8M and 150M,
giving a complete grid. At 150M the grid is also run at 5× and 20× augmentation, and two arms
are regenerated under three further seeds to measure how much one draw of the generator
matters. At 650M we ran the baseline and both policies at 5× and 20× (the `neighbour` arms by
relabelling the identical `threshold` molecules). Every paired test was recomputed on one
machine with one version of the test (`code/scripts/rerun_paired_tables.sh`). All of it is
measured with proper statistics: paired tests gene by gene, and
confidence intervals that resample **proteins** rather than variants (variants inside one protein
are not independent — they share a sequence).

> **Reading the scores:** we report **AUROC**. 0.5 means the model is guessing. 1.0 means perfect.
> A change of +0.17 is large; +0.02 is small; a *negative* change means the model got worse.

---

## 6. What we found

**1. The invented labels are not stable.** The two rules disagree on **49.9%** of labels at the
small model and **30.6%** at the large one. Not random disagreement either — **82%** of it runs
one way, with `neighbour` calling harmful what `threshold` calls harmless. So the choice of rule
does not just add noise; it systematically shifts how harmful your training set looks, and nobody
can see it happening.

**2. The apparent benefit was a measurement artefact.** Pool every variant together and
augmentation looks like it helps: **+0.064** AUROC in the sparsest genes. Measure it *per gene* —
which is the actual clinical task, since a lab works on one patient's gene at a time — and the
same model on the same data goes the **other way: −0.024**, with **138 of 187 genes completely
unchanged** and p = 0.55. The gain was a handful of variant-rich genes dominating a pooled
average. This reproduces at both model sizes, in all four arms.

**3. A bigger model does not fix it.** Going from 8M to 150M parameters, the *untrained* ESM2
score gained **0.19** AUROC while the supervised per-gene classifier did not follow — it ends up
**0.14 behind the untrained model**. Put plainly: *training on a dozen examples is worse than not
training at all.* A better encoder does not rescue that.

**4. One honest positive, reported small.** Of twelve comparisons, two survive statistical
testing, both using `threshold` in the second-sparsest tier (+0.089 and +0.066 at 8M). At the
larger model only one of the two is still there, at **+0.025** — roughly a quarter of its former
size — and the other disappears. Real and reproducible, but far smaller than the pooled numbers
advertised.

> Raising the ratio changes this. At 20×, `threshold` gains **+0.062** per gene at 150M
> (p = 0.0001), and it and its filtered counterpart are the only results in the study that
> survive correction across the 36 tests of the pre-registered 1×/5×/20× sweep. Rerun at
> 650M on the same variants, the gain falls to **+0.026** and is no longer significant —
> and the `neighbour` arms, flat at 150M, become the ones with gains (+0.034, p = 0.006),
> though nothing at 650M survives correction. Which rule helps is not even fixed.

**5. A better way to train.** Stop fitting one classifier *per gene* and fit **one
classifier across all genes**: **+0.174** AUROC per gene at 150M (p = 8e-26) and **+0.204** at
650M — roughly twice the best
augmentation effect anywhere, with no generated sequences and no invented labels. It even works
when the gene being scored contributed **zero** training examples (**+0.130**), which is precisely
the situation a newly discovered rare-disease gene is always in.

> We checked whether this works because it supplies missing labels. It does not — the gain has
> **no relationship** to how few labels a gene has (Spearman −0.023, p = 0.48). What pooling
> actually supplies is the *prior* that the harmful/harmless boundary looks similar across genes.
> That matters: if scarcity were the binding constraint, manufacturing labels would have helped.
> It is not, and it does not.

**5b. But not a better predictor.** Laboratories already have label-free predictors, and
most of them beat this classifier. Against 15 published predictors that never saw clinical
labels, the pooled classifier (0.86 per gene) loses to 11 — AlphaMissense 0.95, PoET 0.94,
TranceptEVE 0.93, EVE 0.92, CADD 0.92. Fitting across genes *on top of* a predictor never
hurts and helps 10 of 13, but adds nothing measurable to the three strongest. At 650M the
classifier no longer even beats its own untrained score (+0.011, p = 0.17). So the advice is:
start from an established unsupervised predictor; use your labels, pooled across genes, to
refine a weaker one; manufacture labels last.

**6. The ground truth is shakier than the field admits.** For **12.1%** of benchmark variants,
the submitting laboratories *themselves disagree* while the benchmark records a confident
yes-or-no. Remove those variants and the ranking of methods in the sparsest genes does not
survive. Any effect smaller than that should be read with suspicion — including some published
ones.

**7. On real patients' unclassified variants.** We scored **27,794 actual ClinVar VUS** across
1,419 proteins. Augmentation changes the call on up to **22.1%** of them — 4,731 pushed toward
harmless, 1,404 toward harmful — while the held-out results show no evidence the new ordering is
any better. That is the uncomfortable part: one variant in five on a real worklist moves, for no
demonstrated gain.

---

## 7. What this is for

**The direct outcome.** A laboratory deciding whether to adopt generative augmentation now has a
clear answer: not yet, and here is specifically why — not because the sequences are unrealistic,
but because the labels are invented and uninspectable. And they have a cheaper thing to do
instead, which is to pool across the genes they already have data for before generating anything.

**What we want to achieve:**

1. Move the field's attention from sequence realism to **label provenance**. Filters that inspect
   sequences are solving the visible half of the problem.
2. Make **per-gene evaluation** the default in this literature. Pooled tier-level numbers flatter
   augmentation, and we show by how much.
3. Make the **12.1% contested-label check** routine. It costs nothing and it bounds what any
   result can mean.
4. Point the methods work somewhere more promising: stop manufacturing labels altogether — let
   synthetic variants shape *representations* rather than supervise them, or carry the uncertainty
   of an invented label into the objective instead of discarding it the moment it is written down.

---

## 8. Running it

```bash
cd code
uv sync                                  # dependencies (never pip)

bash scripts/download_data.sh            # ~818 MB, checksums in data/MANIFEST.md
bash scripts/run_pipeline.sh             # CPU: splits, ClinVar cross-check, stats, tests
bash ../train/kaggle_launch.sh           # GPU: feature extraction on a free Kaggle kernel
                                         # (needs KAGGLE_API_TOKEN in train/.env, gitignored)
```

`bash paper/build.sh` rebuilds the manuscript as PDF and DOCX. Every table and figure is generated
from the result files, never typed by hand, so re-running the pipeline updates the paper.

Nothing regenerable is committed. A fresh clone is ~6 MB; the working tree reaches ~2.8 GB once
data and environments are built.

### Layout

```
code/
  scripts/     download, splits, ClinVar cross-check, figures, sensitivity analyses
  models/      ESM2 feature extraction, training, evaluation
  generation/  synthesis and the plausibility filters
  results/     metric tables and figures the manuscript is built from
  tests/       151 tests; no model weights, no network
train/         launcher for the GPU stages on a free Kaggle kernel
paper/raw/     LaTeX sources, generated tables, build scripts
paper/submission/  the journal package: manuscript, tables, figures, annexure
paper/notes/   provenance: every prose number traced to its result file
```

**Good first files to read**, in order: `code/generation/synthesize.py` (where labels get
invented), `code/scripts/verify_policy_identity.py` (how we prove the two arms differ only in
labels), `code/scripts/pooled_vs_pergene.py` (the result that actually works).

Two notes files are worth your time: `paper/notes/numbers.md` maps every number in the manuscript
to the file it came from and the command that regenerates it, and `paper/notes/claims.md` is a log
of every claim we had to correct, including the ones that went against our first interpretation.

---

## 9. Status, and what is still open

Complete: the four-arm grid at 8M and 150M; the 1×/5×/20× ratio sweep at 150M (36 paired
tests); both policies at 5× and 20× at 650M; the estimator comparison with cold-start and
evaluable-gene checks at 150M and 650M, repeated under four classifier families; the
comparison against 31 published predictors including AlphaMissense, and pooling stacked on
top of each label-free one; the temporal check on recently evaluated labels; generation
variance from four draws each of `neighbour` 1×, `threshold` 5× and `threshold` 20×
(see below); the label-reliability and contested-label checks; and the deployment run over
27,794 VUS. Every paired test was recomputed on one machine after two fixes to tie handling
(`code/scripts/rerun_paired_tables.sh`). 164 tests pass.

Open, and stated as such in the paper:

1. **Does pooling beat not training at all?** At 150M, on all genes, yes (+0.036, p = 1e-4);
   on genes with enough held-out variants, marginal (+0.023, p = 0.061); at 650M, no
   (+0.011, p = 0.17). More compute will not settle it; it needs deeper per-gene coverage.
2. **Generation variance, partly covered.** The 20× `threshold` result holds in four draws
   (+0.056 to +0.065, p ≤ 0.0003 each). The `threshold` 1× arms, the `neighbour` arms above
   1×, the filtered 20× `threshold` arm, and every arm at 650M rest on one draw each.
3. **Selection.** The 5× `threshold` result was picked as the smallest of twelve p-values.
   The 650M `neighbour` gains were not pre-specified and survive no correction.
4. **8M paired tests predate the tie fix.** Their feature files were not kept, so they could
   not be recomputed.
5. **One generator.** All generation is ESM2; "the label, not the sequence" rests on one
   generator's evidence.
6. **The conservation filter** is specified but unimplemented (needs an MSA download).

Before submission: ORCIDs for all three authors, and each author confirming their own line in the
contributions statement — both tracked in [`COLLABORATION.md`](COLLABORATION.md).

---

Kunwar, Niroula, Bhusal. Code MIT-licensed. All data public; none redistributed.
