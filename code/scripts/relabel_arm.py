"""Build one policy's arm from another policy's features, by swapping labels only.

The two labelling policies propose byte-identical molecules: same rows, same sequences,
same embeddings (checked at 150M for both 5x and 20x, where every feature array agrees
and only ``label`` differs). So an arm featurised once under one policy is, after a
label swap, the other policy's arm -- exactly, not approximately. This is how the
neighbour arms reach ESM2-650M without a second featurisation pass.

Inputs:
    --features   the featurised arm, or several shards of it (concatenated in order)
    --donor      any feature file of the target policy at any scale; only its
                 (protein_id, mutant) -> label map is read
    --check      a feature file of the *source* policy at the donor's scale; its labels
                 must match --features on every key, which proves the two arms were built
                 from the same generated set before any label is swapped

Refuses to write unless every key is found and the check passes.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from models.train_eval import concat_features, load  # noqa: E402


def label_map(d: dict) -> dict[tuple[str, str], int]:
    keys = list(zip(d["protein_id"], d["mutant"]))
    if len(set(keys)) != len(keys):
        raise SystemExit("duplicate (protein_id, mutant) keys; a label swap would be ambiguous")
    return dict(zip(keys, d["label"].tolist()))


def relabel(features: dict, donor: dict, check: dict) -> dict:
    keys = list(zip(features["protein_id"], features["mutant"]))
    source, target = label_map(check), label_map(donor)
    missing = [k for k in keys if k not in source or k not in target]
    if missing or len(keys) != len(source) or len(keys) != len(target):
        raise SystemExit(f"arms do not cover the same molecules: {len(missing)} keys missing, "
                         f"{len(keys)} rows vs {len(source)} source and {len(target)} target")
    if any(source[k] != lab for k, lab in zip(keys, features["label"].tolist())):
        raise SystemExit("--check labels disagree with --features; not the same generated set")
    out = dict(features)
    out["label"] = np.array([target[k] for k in keys], dtype=features["label"].dtype)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", type=Path, nargs="+", required=True)
    ap.add_argument("--donor", type=Path, required=True)
    ap.add_argument("--check", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    parts = [load(p) for p in args.features]
    features = parts[0] if len(parts) == 1 else concat_features(parts)
    out = relabel(features, load(args.donor), load(args.check))
    changed = float((out["label"] != features["label"]).mean())
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.out, **out)
    print(f"{len(out['label']):,} rows, {changed:.1%} relabelled -> {args.out}")


if __name__ == "__main__":
    main()
