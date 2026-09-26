"""Re-evaluate every arm on a test set with clinically contested variants removed.

12.1% of matched benchmark variants carry ClinVar's `conflicting classifications of
pathogenicity`: the submitting laboratories disagree, while the benchmark assigns a
confident binary label. Those variants have a label, but not a trustworthy one.

The question this answers is not "is the effect bigger than 12.1%" -- that compares a
fraction of variants against an AUROC difference and is a unit error. It is the valid
form of the test: **does the ranking of arms survive when the disputed labels are
dropped?** An effect that only exists because of contested variants is an artefact of
labelling disagreement, not a property of the method.

Outputs (results/tables/):
    sensitivity_contested.csv  -- per arm, AUROC on full vs clean test set
    sensitivity_contested.md   -- readable summary, including whether ranks change
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import (  # noqa: E402
    concat_features, load, pathogenicity_score, per_protein_scores, safe_auroc,
)

PROCESSED = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
TIERS = ["ultra_sparse", "sparse"]


def contested_keys() -> set[tuple[str, str]]:
    path = PROCESSED / "clinvar_contested.parquet"
    if not path.exists():
        raise SystemExit(
            f"missing {path} -- run scripts/clinvar_crosscheck.py first"
        )
    df = pd.read_parquet(path, columns=["protein_id", "mutant"])
    return set(zip(df["protein_id"], df["mutant"]))


def evaluate(test: dict, scores: np.ndarray, mask: np.ndarray) -> dict[str, float]:
    out = {}
    y = test["label"][mask]
    s = scores[mask]
    out["all"] = safe_auroc(y, s)
    for tier in TIERS:
        m = test["tier"][mask] == tier
        out[tier] = safe_auroc(y[m], s[m]) if m.any() else np.nan
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--test", type=Path, required=True)
    ap.add_argument("--baseline-tag", default="baseline")
    ap.add_argument("--arms", nargs="*", default=[],
                    help="pairs of name=path_to_synthetic_features")
    ap.add_argument("--kind", default="combo", choices=["mut", "delta", "combo"])
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    train, test = load(args.train), load(args.test)
    contested = contested_keys()

    test_keys = list(zip(test["protein_id"], test["mutant"]))
    is_contested = np.fromiter((k in contested for k in test_keys),
                               dtype=bool, count=len(test_keys))
    clean = ~is_contested
    full = np.ones(len(test_keys), dtype=bool)

    print(f"test variants {len(test_keys):,} | contested {is_contested.sum():,} "
          f"({is_contested.mean():.1%}) | clean {clean.sum():,}")
    if is_contested.sum() == 0:
        print("no contested variants in this test set -- nothing to compare")

    rows = []
    arms: list[tuple[str, dict | None]] = [(args.baseline_tag, None)]
    for spec in args.arms:
        name, _, path = spec.partition("=")
        if not path:
            raise SystemExit(f"--arms entries must be name=path, got {spec!r}")
        arms.append((name, load(Path(path))))

    for name, synthetic in arms:
        tr = train if synthetic is None else concat_features([train, synthetic])
        scores = per_protein_scores(tr, test, args.kind, args.seed)
        on_full = evaluate(test, scores, full)
        on_clean = evaluate(test, scores, clean)
        for tier in ["all"] + TIERS:
            rows.append({
                "arm": name, "tier": tier,
                "auroc_full": on_full[tier], "auroc_clean": on_clean[tier],
                "shift": on_clean[tier] - on_full[tier],
            })
        print(f"  {name}: all {on_full['all']:.4f} -> {on_clean['all']:.4f}")

    table = pd.DataFrame(rows)
    TABLES.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLES / "sensitivity_contested.csv", index=False)

    lines = [
        "# Sensitivity to clinically contested labels",
        "",
        f"Test variants: **{len(test_keys):,}**, of which **{is_contested.sum():,}** "
        f"({is_contested.mean():.1%}) carry ClinVar `conflicting classifications of "
        "pathogenicity`.",
        "",
        "`auroc_full` uses the whole test set; `auroc_clean` drops the contested "
        "variants. What matters is not the absolute shift but whether the **ordering of "
        "arms** is preserved.",
        "",
        table.to_markdown(index=False, floatfmt=".4f"),
        "",
    ]

    # Does the ranking survive? That is the actual question.
    for tier in ["all"] + TIERS:
        sub = table[table["tier"] == tier].dropna(subset=["auroc_full", "auroc_clean"])
        if len(sub) < 2:
            continue
        order_full = list(sub.sort_values("auroc_full", ascending=False)["arm"])
        order_clean = list(sub.sort_values("auroc_clean", ascending=False)["arm"])
        verdict = "PRESERVED" if order_full == order_clean else "CHANGED"
        lines += [
            f"**{tier}: ranking {verdict}**",
            "",
            f"- full  : {' > '.join(order_full)}",
            f"- clean : {' > '.join(order_clean)}",
            "",
        ]
        if verdict == "CHANGED":
            lines.append(
                "  A changed ranking means the comparison between these arms depends on "
                "variants whose correct label clinical laboratories dispute. The effect "
                "should not be reported without this caveat.\n"
            )

    (TABLES / "sensitivity_contested.md").write_text("\n".join(lines) + "\n")
    print(f"\nwrote -> {TABLES}/sensitivity_contested.{{csv,md}}")


if __name__ == "__main__":
    main()
