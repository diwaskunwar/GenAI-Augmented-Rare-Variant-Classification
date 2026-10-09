## The Label, Not the Sequence

The problem

When doctors sequence a patient's DNA to find the cause of a rare disease, they often discover mutations but cannot tell whether they are harmful or harmless. These are called variants of uncertain significance (VUS).

The main reason is a lack of labeled data. A typical protein may have only around 14 variants with known classifications, while hundreds of thousands of other variants remain unclassified in ClinVar. The genes that need better prediction often have the least data available.

The proposed solution and its problem

Researchers have proposed using AI models such as ESM2 to generate synthetic DNA mutations and increase the training data.

However, generating realistic mutations is only half the problem. Synthetic mutations have no confirmed clinical classifications, so researchers must assign labels to them. These labels may incorrectly identify harmless mutations as harmful, or vice versa.

The key insight

Synthetic sequences can be inspected, compared with known mutations, and filtered if they appear unrealistic. But their assigned labels are different. Once a synthetic label enters the training data, a classifier cannot distinguish it from a label supported by real clinical evidence.

Therefore, the main problem may not be the sequences AI generates, but the labels assigned to them.

What the experiment found

1. Unreliable labels: Two reasonable labeling methods disagreed on approximately 30–50% of the labels assigned to the same synthetic variants.

2. No meaningful improvement: AI-generated data appeared helpful when all variants were evaluated together, but showed no benefit—and slightly worse results—when evaluated per gene, which better reflects the real clinical task.

3. Bigger models did not help: Increasing the size of the AI model did not solve the problem.

4. A better alternative: Training one classifier across multiple genes allowed it to share knowledge between them. This approach improved performance by 0.17, outperforming the benefits that remained from synthetic data augmentation.

The main takeaway

Instead of generating more synthetic mutations with uncertain labels, researchers can achieve better results by allowing models to learn across multiple genes.

The central argument is simple: the problem is not necessarily what AI generates, but how researchers label what it generates. Synthetic sequences can be examined and filtered, but incorrect labels can silently mislead the model.
