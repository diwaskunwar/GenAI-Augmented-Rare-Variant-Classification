# What the paper claims, and what would falsify each claim

Written **before** the proof run finished, deliberately. Predictions committed in
advance cannot be retrofitted to whatever the numbers turn out to be, and a claim with
no stated falsifier is not a finding — it is a story. Each claim below names the
measurement that supports it *and* the result that would kill it.

Status of each claim is updated only from `code/results/tables/`, never from
expectation.

---

## The contribution, in one sentence

Synthetic variant augmentation from a protein language model is not uniformly good or
bad for rare-variant pathogenicity classification; **it has a sign, and the sign is
predictable from label scarcity and from whether the synthetic labels are inferred or
inherited.** The paper's job is to measure that sign and say when to trust it.

This is worth publishing whichever way the sign goes. A clean negative — "augmentation
does not help, here is the mechanism by which it hurts" — is a more useful result for a
clinical lab than another marginal benchmark win, because it tells them not to deploy
something that looks appealing.

---

## C1 — Label scarcity determines whether augmentation helps

**Claim.** The effect of augmentation on AUROC is positive in the `ultra_sparse` tier
and non-positive in `moderate` / `rich`.

**Measurement.** Per-tier AUROC, baseline vs augmented, same test set, same seed.
`results/tables/metrics_*.csv`.

**Falsified if.** The augmented arm fails to beat baseline in `ultra_sparse`, or beats
it just as much in `moderate`. Either outcome means scarcity is not the governing
variable and the framing is wrong.

**Honest risk.** With few proteins per tier the per-tier differences may not separate
from noise. Then the correct claim is "no measurable effect at this scale", not a
softened version of C1.

---

## C2 — The labelling policy matters more than the generation

**Claim.** `neighbour` (inherit the seed variant's label) and `threshold` (infer the
label from an ESM2 score) produce materially different downstream accuracy, even with
identical generated sequences.

**Why this is the interesting claim.** Most of the discussion around generative
augmentation in biology is about whether the *sequences* are realistic. This says the
harder problem is that a synthetic variant has no ground truth at all, so the label is
manufactured — and that manufacturing step, not sequence realism, is where the error
enters. This is the paper's actual novelty; C1 alone would be unsurprising.

**Measurement.** Same generated set, both policies, compared per tier.

**Falsified if.** The two policies land within noise of each other. That would mean the
label channel is not where the damage happens, and the hallucination framing from
Burger (2026) does not apply the way this project assumes.

---

## C3 — Plausibility filtering changes the sign, not just the magnitude

**Claim.** There is at least one (tier, ratio) setting where unfiltered augmentation
hurts and filtered augmentation helps.

**Measurement.** Three arms — baseline, unfiltered, filtered — at ratios 1x / 5x / 20x.

**Falsified if.** Filtering only ever scales the effect without flipping it. Then
filtering is a tuning knob, not a safeguard, and the paper should say so.

---

## C4 — More synthetic data stops helping, then starts hurting

**Claim.** AUROC as a function of synthetic-to-real ratio is non-monotone: it rises to
an optimum and falls, because at high ratios the manufactured labels outnumber and
outvote the real ones.

**Measurement.** Ratio sweep 1x / 5x / 20x per tier.

**Falsified if.** The curve is monotone in either direction across the whole sweep.

---

## C5 — The gains, where they exist, exceed the benchmark's own label noise

**Claim.** Any improvement claimed is larger than the disagreement rate already present
between independent labellings of the same variants.

**Status: measured. 12.1%.**

`code/data/processed/clinvar_contested.parquet` — **6,617 of the 54,673** matched
variants (12.1%) carry ClinVar's `conflicting classifications of pathogenicity`,
meaning the submitting laboratories actively disagree about them, while ProteinGym
assigns each one a confident binary label (4,450 Benign / 2,167 Pathogenic).

This is the right noise floor and it does not depend on the two sources being
independent, because the disagreement is measured *inside* ClinVar, between labs. The
earlier candidate — 99.975% ProteinGym/ClinVar agreement — was discarded: ProteinGym's
clinical set is Invitae-sourced and Invitae submits to ClinVar, so that number measures
round-trip consistency and would have badly overstated how solid the labels are.

**Consequence.** Roughly one benchmark variant in eight is contested by the people who
classify variants professionally. An augmentation effect smaller than that is not
distinguishable from disagreement about the right answer. The paper should report
effect sizes against this floor and run a sensitivity analysis that drops contested
variants from the test set.

---

## What the proof run can and cannot settle

The CPU proof run (ESM2-8M, 539 proteins ≤400 residues) is a **feasibility and
correctness** demonstration. It can show that every stage executes on real weights, that
the comparison produces a signed effect, and that the per-tier contrast is measurable.

It cannot settle C1–C4 for the paper, for reasons recorded in
`code/data/processed/proof/README.md`: the `rich` tier is nearly absent, short proteins
are over-represented, the pathogenic base rate shifts by up to 31 points against the
full benchmark, and ESM2-8M is the weakest model in the family. Numbers from the proof
run belong in a "pipeline validation" subsection, never in the results table.

The full claims need ESM2-650M over all 2,300 proteins on a GPU. The proof run's purpose
is to make that GPU run a matter of changing two flags, not of debugging.

---

# Proof-run evidence (2026-09-09)

ESM2-8M, 539 proteins ≤400 residues, ratio 1x, single seed 0, classifier
`per_protein_logreg_combo`. Source: `code/results/tables/proof_arm_comparison.md`.

AUROC change against the real-data-only baseline:

| arm | ultra_sparse | sparse | moderate | rich | all | macro/protein |
|---|---|---|---|---|---|---|
| neighbour unfiltered | **+0.0637** | −0.0069 | 0.0000 | 0.0000 | +0.0364 | −0.0190 |
| neighbour filtered   | +0.0279 | −0.0122 | 0.0000 | 0.0000 | +0.0124 | −0.0333 |
| threshold unfiltered | +0.0045 | −0.0410 | 0.0000 | 0.0000 | +0.0118 | +0.0192 |
| threshold filtered   | −0.0117 | −0.0439 | 0.0000 | 0.0000 | −0.0063 | +0.0141 |

`moderate` and `rich` are exactly 0.0000 because those tiers were not augmented. That is
a control confirming the per-protein models for untouched proteins are unaffected — it
is **not** evidence about augmentation in variant-rich genes.

## C1 — partially supported, and the real result is sharper

The gain is real but confined to `ultra_sparse` (+0.064). The `sparse` tier **loses in
all four arms** (−0.007 to −0.044), which C1 did not predict. The honest statement is
narrower and more interesting than the claim as written: augmentation helps only at the
extreme of scarcity, and begins to hurt as soon as there is a moderate amount of real
data to dilute. C1 should be rewritten around that boundary.

## C2 — supported, and it is the strongest result

The two policies generated **byte-identical sequences, embeddings, and zero-shot
scores** — verified directly — and differ *only* in the manufactured label, on which
they disagree for **49.9%** of variants. Downstream, in `ultra_sparse`:
neighbour **+0.0637** vs threshold **+0.0045**, a fourteen-fold difference in effect
from label assignment alone.

This is as clean a demonstration as the design allows that the label channel, not
sequence realism, carries the damage. It is the paper's novelty claim and it survived.

## C3 — falsified as stated

Filtering never flipped a sign. It **reduced** the neighbour gain (+0.064 → +0.028) and
pushed threshold from marginally positive to negative (+0.005 → −0.012). On this
evidence the plausibility filters remove useful synthetic data along with noise, acting
as a magnitude damper rather than a safeguard. C3 must be rewritten, and the paper
should report that BLOSUM + score-floor filtering did not rescue a failing arm.

## C4 — untested

Only ratio 1x was run. The non-monotonicity claim needs the 1x/5x/20x sweep, which is
what the Colab GPU run is for.

## C5 — now answered, and it exposes a fragility

`scripts/sensitivity_contested.py` re-evaluates every arm with the clinically contested
variants dropped from the test set. This is the valid form of the test: not "is the
effect bigger than 12.1%" (a unit error — a fraction of variants against an AUROC
difference), but **does the ordering of arms survive when the disputed labels go?**

On the proof data (1,665 test variants, 127 contested = 7.6%):

| tier | ranking |
|---|---|
| all | **PRESERVED** — neighbour > threshold > baseline |
| sparse | **PRESERVED** — baseline > neighbour > threshold |
| `ultra_sparse` | **CHANGED** — threshold drops below baseline |

The change lands in exactly the tier the headline effect lives in. The neighbour
policy's lead survives, so C2's direction holds; but the marginal threshold-policy
effect in `ultra_sparse` depends on variants whose correct label clinical laboratories
dispute, and must not be reported without that caveat.

## What these numbers are not

Single seed, single ratio, smallest ESM2 model, length-biased subset, no significance
testing, and per-tier test sets of a few hundred variants. Effects of ±0.01–0.06 AUROC
at this scale are suggestive, not established. Nothing here belongs in a results table;
it belongs in a pipeline-validation subsection. What it *does* establish is that the
full experiment is correctly implemented and will produce a signed, interpretable
answer when run at scale.

---

# Correction after significance testing (2026-09-26)

Adding seed variance, protein-level bootstrap intervals and paired per-protein tests
overturned the reading of C1, and the correction is recorded here rather than quietly
folded into the text.

## What changed

The pooled tier-level table reports **+0.0637** AUROC for the neighbour arm in
`ultra_sparse`. Scored per gene, which is the clinical task, the same arm on the same
test variants gives **-0.0241**: 22 genes improved, 27 worsened, 138 unchanged,
paired Wilcoxon p = 0.55.

The pooled gain came from augmentation shifting score calibration *between* proteins,
tidying the cross-gene ranking without helping any individual gene.

## A second problem the correction exposed

Every protein in the `ultra_sparse` test split contributes 1-3 variants, median 2. A
gene with one has no defined AUROC; a gene with two, one per class, can only score 0 or
1. Per-gene discrimination in that tier is a coin flip by construction.

The scarcity that motivates augmentation is the same scarcity that prevents measuring
whether it worked. Both facts have one cause.

## What survives

Of twelve arm-by-tier comparisons, two reach p < 0.05, both in `sparse` and both under
the `threshold` policy: +0.0893 (p = 0.010) unfiltered and +0.0661 (p = 0.037)
filtered. This inverts the pooled reading, which favoured the other policy in the other
tier.

## Status of each claim after correction

- **C1** (scarcity governs the sign) --- **not supported.** The apparent benefit was an
  averaging artefact.
- **C2** (labelling policy dominates) --- **still supported.** The policies still
  disagree on 49.9% of labels with sequences held identical, and still produce different
  downstream behaviour. What changed is which policy looks better.
- **C3** (filtering flips the sign) --- **still falsified.**
- **C4** (ratio non-monotonicity) --- still untested.
- **C5** (effects exceed the label-noise floor) --- moot for the arms that no longer
  show an effect; the contested-label characterisation stands on its own.

## Why this is the right outcome

The paper now reports no reliable benefit from generative augmentation. That is a more
useful result for a laboratory than a marginal positive would have been, and the
mechanism explaining it --- the manufactured label, which no sequence filter can
inspect --- is unchanged and still the contribution.

---

## Addition, 2026-09-27: the estimator, not the training-set size

While recovering the ESM2-150M feature files from the interrupted cloud runs, both the
train and test feature sets landed on the laptop intact. That made the full 150M baseline
computable locally, and it exposed a comparison that had been sitting in every metrics
table since the first run without being examined.

Three estimators, all evaluated the same way (AUROC within each gene, averaged over
genes):

| estimator | ESM2-8M | ESM2-150M |
|---|---|---|
| one model per gene | 0.5965 | 0.6886 |
| no training (zero-shot) | 0.6743 | 0.8256 |
| one model across genes | **0.7210** | **0.8615** |

Paired over genes, pooling beats per-gene fitting by +0.1245 at 8M (p = 1.4e-4) and
+0.1729 at 150M (95% CI +0.143 to +0.202, p = 1e-25; 332 genes better, 105 worse, 566
unchanged). It also beats the untrained score, by +0.0467 (p = 0.048) and +0.0359
(p = 1.2e-4). In `ultra_sparse` the pooled advantage is +0.2005.

**This is not the pooling artefact of Section 3.4.** That one is about how scores are
*summarised* --- a single pooled AUROC over all variants versus the mean of per-gene
AUROCs on the same scores. This one is about how the classifier is *fitted*, with the
summary held fixed at per-gene. The two must not be conflated in the write-up, and the
Results section says so explicitly.

Why it matters: the largest augmentation effect that survived testing anywhere was
+0.0893, in one tier, under one policy. Sharing labelled variants across genes is roughly
twice that, in the tier augmentation was supposed to rescue, at two encoder scales on two
independent feature extractions, with no generative model and no manufactured labels.

The paper now has a positive recommendation to sit beside the null result, which is a
better paper than the null alone. Recorded here rather than folded silently into the
Results because it was found after the correction, not before it.

### Caveat the write-up carries

Pooling assumes the genes share enough structure for one decision boundary. That holds
across this benchmark; whether it holds for a panel assembled on different criteria is
not answerable from these data, and the Results section says so.

### Open marker, 2026-09-27

Section 3.9 describes the deployment measurement and inputs the generated table
`sections/05_vus_generated.tex`. That file is a placeholder until the GPU scoring stage
finishes and writes `code/results/tables/vus_deployment.csv`. **No numeric claim about
the deployment set may be written into the prose until that file exists.** The section is
phrased so it states what was prepared and what is measured, not what was found.

### Cold start, 2026-09-27

The pooled estimator saw each gene's own training variants, so it did not answer the case
rare-disease genetics actually faces: a newly implicated gene with nothing classified in
it. That case is also the one augmentation cannot address in principle, since a gene with
no real variants offers nothing to generate from.

`--cold-start N` refits the pooled model once per sampled gene with that gene removed.

| | ESM2-8M (120 genes) | ESM2-150M (300 genes) |
|---|---|---|
| cold start macro per-gene AUROC | 0.7252 | 0.8422 |
| vs per-gene | +0.1345 (p = 0.013) | +0.1296, CI +0.078 to +0.181 (p = 3.4e-6) |
| vs zero-shot | +0.0446 (p = 0.29) | +0.0377, CI +0.003 to +0.074 (p = 0.042) |

The 8M comparison against zero-shot does not separate from noise at 120 genes; the
direction matches and the 150M run, with more genes, does separate. We report both rather
than the one that looks better.

A gene contributing no labels is scored better than a gene contributing its full dozen.
Three tests pin the property this rests on (`tests/test_estimators.py::TestColdStart`):
the target gene's labelling is inverted relative to every other gene, so a model that
leaked its variants into the fit would score it well, and the test requires it to score
badly.

### Robustness check, 2026-09-27: does the estimator result rest on degenerate genes?

Section 3.5 argues a gene with two held-out variants cannot support a per-gene AUROC.
Resting a headline claim on exactly those genes would be incoherent, so every comparison
was repeated on the 279 genes (of 1,512) with at least four held-out variants. Training
data untouched; only the evaluation set narrows.

| comparison | all genes | genes with >= 4 test variants |
|---|---|---|
| pooled vs per-gene | +0.1729 (p = 1e-25) | **+0.1431** (CI +0.097 to +0.190, p = 5e-9) |
| cold start vs per-gene | +0.1296 (p = 3e-6) | **+0.1573** (CI +0.105 to +0.212, p = 2e-7) |
| pooled vs zero-shot | +0.0359 (p = 1.2e-4) | +0.0234, **CI spans zero** (p = 0.048) |
| cold start vs zero-shot | +0.0377 (p = 0.042) | +0.0183, **not significant** (p = 0.25) |

**The main claim strengthens; the secondary claim does not survive.**

- Fitting across genes rather than per gene is large, robust and not an artefact of the
  genes the paper itself says cannot be evaluated. This is the recommendation.
- Whether pooling also beats the *untrained* zero-shot score is marginal. On the
  restricted set the bootstrap interval spans zero while the signed-rank test returns
  p = 0.048 on the 82 genes where the estimators differ at all. The two tests answer
  different questions and here they disagree, which is itself the signal. The manuscript
  states the strong claim only for the per-gene comparison and explicitly declines the
  other.

Reported because the check could have gone the other way, and the version of this result
that omitted it would have been the more impressive one.

### Mechanism check, 2026-09-27: is pooling just compensating for scarcity?

The obvious explanation for the estimator result is starvation: a per-gene classifier
fitted on three variants should be rescued more by borrowing than one fitted on fifteen.
If so, the gain from pooling would fall as a gene's training set grows.

It does not. `scripts/gain_vs_size.py`:

| | ESM2-8M | ESM2-150M |
|---|---|---|
| Spearman(training-set size, gain) | -0.016 (p = 0.77) | -0.018 (p = 0.58) |
| mean gain, ~3 training variants | | +0.1914 |
| mean gain, ~15 training variants | | +0.1464 |

Flat at both scales. The Discussion previously explained the result as sample starvation;
that explanation is now removed, because the data do not support it. The reading the paper
gives instead: what pooling adds is not evidence about the gene (the cold-start result
shows a gene's own variants can be deleted without cost) but the prior that the
pathogenic/benign boundary is largely shared between genes. A per-gene fit discards that
prior to gain specificity, and over this range the specificity is not worth its cost.

This matters for the paper's central argument. If the shortage were of labels in the
gene of interest, the genes with fewest labels would gain most from borrowing. They do
not, so manufacturing more labels for that gene was never addressing the binding
constraint. Three tests plant a gradient in synthetic data and require the procedure to
find it, so the null is a result rather than an absence of one.

### Also corrected today

The `--min-test-variants 4` restriction removes the `ultra_sparse` tier entirely: no gene
in it has more than three held-out variants. The manuscript said "279 genes" without
saying they are all `sparse`. Fixed, together with an explanation of why the
`ultra_sparse` comparison remains valid while Section 3.5's warning also stands: coarse
two-variant AUROCs are noise both estimators carry equally, so a paired test over 424 of
them costs power, not validity. No claim about an individual sparse gene is supportable;
a claim about the average of many is.

## 2026-09-27 — the grid completed at ESM2-150M, and the deployment run

### Corrected: "no per-gene change at ESM2-150M is distinguishable from noise"

This was true when only the `neighbour` arms had been run at that scale. With all four
arms complete it is false as written: the unfiltered `threshold` arm gains +0.0248 per
gene in `sparse` over 181 genes, p = 0.036. The claim is now scoped to `ultra_sparse`,
where it still holds, and the surviving `sparse` effect is reported in its own paragraph
in Section 3.6 together with its attenuation — it was +0.0893 at ESM2-8M, so roughly a
quarter survives. Its filtered counterpart falls from +0.0661 to +0.0146 (p = 0.24) and
does not survive at all.

This is the closest thing in the paper to a positive augmentation result, and it is now
reported at both scales rather than only at the smaller one. It does not change the
conclusion, which concerns `ultra_sparse` and the per-gene measure, but stating it
narrowly is the honest form.

### Corrected: the scope sentences

Section 3.1, Section 4.3 (Limitations) and the README each said the `threshold` arms had
not been run at ESM2-150M and that the policy comparison rested on the smaller model.
All four arms are now complete at both scales; the sentences are rewritten and the
"policy comparison rests on the smaller model" caveat is withdrawn. Table 3's caption no
longer explains a dash, because there are none — `make_results.py` now adds that sentence
only when the table actually contains one.

### The pooling artefact, restated more strongly

At ESM2-150M every one of the four arms has a positive pooled change in `ultra_sparse`
and a negative paired per-gene change. Previously this could only be shown for two arms
at that scale.

### Section 3.9 now reports numbers

The deployment section described three measurements and reported none, because
`vus_deployment.csv` did not exist. It does now, from 27,794 ClinVar variants of
uncertain significance over 1,419 proteins scored under all four arms.

One reporting decision worth recording. The top-20% overlap was specified as a median
Jaccard index. Because the deployment set is capped at twenty variants per protein, the
top fifth is four variants for 1,364 of the 1,419 proteins, and the Jaccard index of two
four-element sets can only be 0, 1/7, 1/3, 3/5 or 1. The median therefore came out at
exactly 0.6 for all four arms, which would have been published as four identical numbers
implying the arms agree equally. The means are 0.500 to 0.684, a real spread. The table
now reports the mean and the caption states why.

## The fivefold result, and what was nearly claimed for it

The 5x sweep produced the only augmentation effect in the study to reach nominal
significance under the paired per-gene test: threshold-unfiltered, +0.0398 over 360 genes,
p = 0.0078. Three things nearly went wrong in writing it up.

First, the number was read off the arm-comparison table before any test existed, where it
appeared simply as the largest macro per-gene delta anywhere in the work. Writing it in at
that point would have published an untested macro delta, which is the exact error the
pooling-artefact result exists to warn against. It was held back until `significance.py`
had run on it.

Second, a draft sentence said a false-discovery-rate correction "would retain it". That was
asserted, not computed. Computing it shows Benjamini--Hochberg requires p <= 0.00417 at the
first of twelve ranks and rejects every hypothesis in the table. Both corrections fail, and
the manuscript now says so in the body, the abstract and the conclusions. The claim was
demoted from "survives a paired test" to "reaches nominal significance, not established".

Third, a caveat was raised and then withdrawn on inspection. The arm is scored over 360
genes where the neighbour arms are scored over 300, which looked like a differing gene set
and therefore a confound. Reading `significance.py` shows `keep` is the intersection of
genes defined under both the arm and the baseline, so the test is already paired on common
genes, and `n_proteins` counts genes whose AUROC *moved*, not genes compared. The caveat
was wrong and was dropped rather than hedged into the text.

What the result does not disturb: the label-channel finding, which it sharpens (identical
molecules, identical filter retention, one policy inert and the other not), and the
one-fold pooling artefact, which remains what the one-fold data show.
