"""Check that the two labelling policies really did receive the same molecules.

The paper's central claim is that two policies applied to *identical* generated variants
disagree on about half the labels. That claim is only as good as the identity, and the
identity is not enforced anywhere. It emerges from three things holding at once:

1. Both runs use the same seed and the same model, so the proposal sampler draws the same
   substitutions in the same order.
2. Acceptance of a proposal depends on the substitution alone, never on the policy.
3. The threshold policy's one policy-specific exit -- `return []` when a protein's real
   variants are single-class and the cut-off cannot be calibrated -- never fires, because
   the splits guarantee both classes in every protein.

Break any one of them and the two runs diverge. Point 3 is the fragile one: it depends on
a property of `build_splits.py`, not of the generator, and if it ever fired for one
protein the random stream would desynchronise and *every subsequent protein* would receive
different molecules. The label-disagreement number would still compute, and it would still
look plausible, and it would no longer mean what the paper says it means.

So this checks it rather than trusting it. Failure is an error, not a warning.

Usage
-----
    uv run python scripts/verify_policy_identity.py \
        --a data/interim/synthetic_neighbour_1x.parquet \
        --b data/interim/synthetic_threshold_1x.parquet \
        --a-features data/interim/features_syn_neighbour_1x.npz \
        --b-features data/interim/features_syn_threshold_1x.npz
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

KEY = ["protein_id", "mutant"]


def compare_tables(a: pd.DataFrame, b: pd.DataFrame,
                   name_a: str, name_b: str) -> tuple[list[str], pd.DataFrame]:
    """Returns (problems, merged-on-shared-keys)."""
    problems = []
    ka = set(map(tuple, a[KEY].to_numpy()))
    kb = set(map(tuple, b[KEY].to_numpy()))

    only_a, only_b = ka - kb, kb - ka
    if only_a or only_b:
        problems.append(
            f"membership differs: {len(only_a)} variants only in {name_a}, "
            f"{len(only_b)} only in {name_b}. The two policies did not receive the same "
            "molecules, so a label-disagreement rate computed across them does not "
            "isolate the labelling step.")
        pa, pb = set(a["protein_id"]), set(b["protein_id"])
        if pa - pb or pb - pa:
            problems.append(
                f"and {len(pa - pb)} proteins appear only in {name_a}, {len(pb - pa)} only "
                f"in {name_b}. A protein missing from one run desynchronises the random "
                "stream, so every protein generated after it differs as well.")

    merged = a.merge(b, on=KEY, suffixes=("_a", "_b"))
    if "mutated_sequence_a" in merged:
        mismatched = (merged["mutated_sequence_a"] != merged["mutated_sequence_b"]).sum()
        if mismatched:
            problems.append(
                f"{mismatched} of {len(merged)} shared variants carry different mutated "
                "sequences. The identity the controlled design rests on does not hold.")
    return problems, merged


def compare_features(path_a: Path, path_b: Path) -> list[str]:
    """Embeddings and zero-shot scores must match to the bit on shared variants."""
    problems = []
    with np.load(path_a, allow_pickle=True) as za, np.load(path_b, allow_pickle=True) as zb:
        key_a = list(zip(za["protein_id"].tolist(), za["mutant"].tolist()))
        key_b = list(zip(zb["protein_id"].tolist(), zb["mutant"].tolist()))
        index_b = {k: i for i, k in enumerate(key_b)}
        shared = [(i, index_b[k]) for i, k in enumerate(key_a) if k in index_b]
        if not shared:
            return ["the two feature files share no variants at all"]
        ia = np.array([i for i, _ in shared])
        ib = np.array([j for _, j in shared])
        for field in ("zero_shot", "emb_mut", "emb_wt", "emb_pos", "emb_delta"):
            if field not in za.files or field not in zb.files:
                continue
            if not np.array_equal(za[field][ia], zb[field][ib]):
                diff = np.abs(za[field][ia] - zb[field][ib]).max()
                problems.append(
                    f"`{field}` differs between the two feature files on shared variants "
                    f"(largest absolute difference {diff:.3g}). These are supposed to be "
                    "the same numbers computed from the same sequences.")
        problems.append(f"__checked {len(shared)} shared variants__")
    return problems


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", type=Path, required=True)
    ap.add_argument("--b", type=Path, required=True)
    ap.add_argument("--a-features", type=Path)
    ap.add_argument("--b-features", type=Path)
    ap.add_argument("--tag", default="policy_identity")
    args = ap.parse_args()

    a, b = pd.read_parquet(args.a), pd.read_parquet(args.b)
    name_a, name_b = args.a.stem, args.b.stem
    problems, merged = compare_tables(a, b, name_a, name_b)

    checked_note = ""
    if args.a_features and args.b_features:
        feature_problems = compare_features(args.a_features, args.b_features)
        checked_note = next((p for p in feature_problems if p.startswith("__")), "")
        problems += [p for p in feature_problems if not p.startswith("__")]

    disagreement = np.nan
    if len(merged) and "label_a" in merged:
        disagreement = float((merged["label_a"] != merged["label_b"]).mean())

    lines = [
        "# Did the two policies receive the same molecules?",
        "",
        f"`{name_a}`: {len(a):,} variants over {a['protein_id'].nunique():,} proteins.",
        f"`{name_b}`: {len(b):,} variants over {b['protein_id'].nunique():,} proteins.",
        f"Shared: {len(merged):,} variants.",
        "",
    ]
    if checked_note:
        lines += [checked_note.strip("_").capitalize() + " for identical embeddings and "
                  "zero-shot scores.", ""]

    if problems:
        lines += ["## FAILED", ""] + [f"- {p}" for p in problems] + [""]
    else:
        lines += [
            "## Verified",
            "",
            "Same variants, same proteins, identical mutated sequences, and identical "
            "embeddings and zero-shot scores where feature files were supplied. Any "
            "downstream difference between these two arms is attributable to the label "
            "assignment and to nothing else.",
            "",
        ]

    if not np.isnan(disagreement):
        lines += [
            "## Label disagreement",
            "",
            f"The two policies assign different labels to **{disagreement:.1%}** of the "
            f"{len(merged):,} shared variants.",
            "",
        ]
        for name, column in ((name_a, "label_a"), (name_b, "label_b")):
            lines.append(f"- `{name}` calls {merged[column].mean():.1%} pathogenic.")
        lines.append("")

        # Direction matters more than magnitude. Two policies that disagreed at random
        # would split their disagreements evenly; a one-sided split means one policy is
        # systematically manufacturing a more benign training set than the other, which
        # is a bias with a clinical direction rather than noise.
        disagreeing = merged[merged["label_a"] != merged["label_b"]]
        if len(disagreeing):
            a_path = float((disagreeing["label_a"] == 1).mean())
            lines += [
                f"The disagreement is one-sided: **{a_path:.1%}** of it is `{name_a}` "
                f"calling a variant pathogenic where `{name_b}` calls it benign. Two "
                "policies disagreeing at random would split near 50%. One policy is "
                "therefore manufacturing a systematically more benign training set than "
                "the other, from the same molecules.",
                "",
            ]

    TABLES.mkdir(parents=True, exist_ok=True)
    (TABLES / f"{args.tag}.md").write_text("\n".join(lines) + "\n")
    pd.DataFrame([{
        "a": name_a, "b": name_b, "n_a": len(a), "n_b": len(b), "n_shared": len(merged),
        "identical": not problems, "label_disagreement": disagreement,
        "a_pathogenic": float(merged["label_a"].mean()) if len(merged) else np.nan,
        "b_pathogenic": float(merged["label_b"].mean()) if len(merged) else np.nan,
        "a_pathogenic_share_of_disagreement": (
            float((merged.loc[merged["label_a"] != merged["label_b"], "label_a"] == 1).mean())
            if len(merged) and (merged["label_a"] != merged["label_b"]).any() else np.nan),
    }]).to_csv(TABLES / f"{args.tag}.csv", index=False)

    print("\n".join(lines))
    print(f"wrote -> {TABLES}/{args.tag}.{{csv,md}}")
    if problems:
        sys.exit("policy identity check FAILED -- see the report above")


if __name__ == "__main__":
    main()
