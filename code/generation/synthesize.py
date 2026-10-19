"""Synthesize additional labelled-like variants for sparse proteins with ESM2.

Given the real training variants of a protein, propose new single substitutions and
assign each a provisional label. Labels are the crux: a synthetic variant has no
experimental or clinical evidence behind it, so the label must be *inferred*, and the
inference is exactly where hallucination enters. Two policies are implemented so the
paper can compare them head to head:

``neighbour``   a synthetic variant inherits the label of the real seed variant it was
                derived from (same position, different substituted residue). Assumes
                that what matters is *where* the substitution lands, not what it is.
``threshold``   the label comes from the ESM2 wild-type-marginal score against a
                cut-off calibrated on the protein's own real variants. Assumes the
                model's fitness estimate is a usable proxy for pathogenicity.

Neither is trustworthy on its own -- that is the point. `generation/filters.py` then
decides which proposals survive, and `models/train_eval.py` measures whether any of it
helped.

**Does not run on the project laptop** -- see ``models/esm_features.py`` for why.

Usage
-----
    uv run python generation/synthesize.py \\
        --train data/processed/variants_train.parquet \\
        --out data/interim/synthetic_train.parquet \\
        --ratio 5 --policy neighbour --tiers ultra_sparse sparse
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from models.esm_features import ESM_MODELS, parse_mutant, pick_device

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def mutate(seq: str, pos: int, new_aa: str) -> str:
    """Apply a 1-based single substitution."""
    return seq[: pos - 1] + new_aa + seq[pos:]


@torch.no_grad()
def position_logprobs(model, alphabet, batch_converter, seq, positions, device, chunk):
    """{1-based position: log-softmax vector} from a masked forward pass on the wild type."""
    out = {}
    for start in range(0, len(positions), chunk):
        block = positions[start : start + chunk]
        _, _, tokens = batch_converter([(f"s{i}", seq) for i in range(len(block))])
        tokens = tokens.to(device)
        for row, pos in enumerate(block):
            tokens[row, pos] = alphabet.mask_idx
        logprobs = torch.log_softmax(model(tokens)["logits"], dim=-1)
        for row, pos in enumerate(block):
            out[pos] = logprobs[row, pos].float().cpu()
    return out


def propose_for_protein(
    grp: pd.DataFrame, logprobs: dict[int, torch.Tensor], alphabet,
    ratio: int, policy: str, temperature: float, rng: np.random.Generator,
    forbidden: set[str] | None = None,
) -> list[dict]:
    """Propose `ratio` x len(grp) synthetic variants at the protein's observed positions.

    `forbidden` holds mutants that must never be produced for this protein -- in
    practice the held-out val and test variants. Generation samples substitutions at
    positions that are already known to harbour variants, so it will otherwise
    occasionally reconstruct a real held-out variant by chance and train on it.
    """
    wt_seq = grp["target_seq"].iloc[0]
    seen = set(grp["mutant"]) | (forbidden or set())
    seeds = [(m, lab) for m, lab in zip(grp["mutant"], grp["label"])]

    # For the threshold policy, calibrate on this protein's own real variants: the
    # cut-off is the score that best separates its known pathogenic from known benign.
    cutoff = None
    if policy == "threshold":
        real_scores = []
        for mutant, label in seeds:
            wt_aa, pos, mt_aa = parse_mutant(mutant)
            lp = logprobs[pos]
            real_scores.append(
                (float(lp[alphabet.get_idx(mt_aa)] - lp[alphabet.get_idx(wt_aa)]), label)
            )
        pathogenic = [s for s, lab in real_scores if lab == 1]
        benign = [s for s, lab in real_scores if lab == 0]
        if pathogenic and benign:
            cutoff = (np.median(pathogenic) + np.median(benign)) / 2
        else:
            return []  # cannot calibrate without both classes

    proposals: list[dict] = []
    target = ratio * len(grp)
    attempts = 0
    while len(proposals) < target and attempts < target * 20:
        attempts += 1
        seed_mutant, seed_label = seeds[rng.integers(len(seeds))]
        wt_aa, pos, _ = parse_mutant(seed_mutant)
        lp = logprobs[pos]

        # Sample the substituted residue from ESM2's masked distribution at this
        # position, restricted to the 20 standard amino acids.
        idx = [alphabet.get_idx(a) for a in AMINO_ACIDS]
        probs = torch.softmax(lp[idx] / temperature, dim=-1).numpy()
        new_aa = AMINO_ACIDS[rng.choice(len(AMINO_ACIDS), p=probs / probs.sum())]

        mutant = f"{wt_aa}{pos}{new_aa}"
        if new_aa == wt_aa or mutant in seen:
            continue
        seen.add(mutant)

        score = float(lp[alphabet.get_idx(new_aa)] - lp[alphabet.get_idx(wt_aa)])
        if policy == "neighbour":  # noqa: SIM108 -- the branch is the subject of
            label = int(seed_label)   # this paper; a ternary would bury it.
        else:
            label = int(score < cutoff)  # lower log-odds = more disruptive = pathogenic

        proposals.append({
            "protein_id": grp["protein_id"].iloc[0],
            "target_seq": wt_seq,
            "mutated_sequence": mutate(wt_seq, pos, new_aa),
            "mutant": mutant,
            "label": label,
            "synthetic": True,
            "seed_mutant": seed_mutant,
            "esm_score": score,
            "policy": policy,
            "tier": grp["tier"].iloc[0],
        })
    return proposals


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--train", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--model", default="esm2_t33_650M_UR50D", choices=sorted(ESM_MODELS))
    ap.add_argument("--ratio", type=int, default=5, help="synthetic variants per real variant")
    ap.add_argument("--policy", choices=["neighbour", "threshold"], default="neighbour")
    ap.add_argument("--tiers", nargs="*", default=["ultra_sparse", "sparse"],
                    help="only augment these sparsity tiers; augmenting rich proteins is "
                         "the control condition, not the treatment")
    ap.add_argument("--temperature", type=float, default=1.0)
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--max-len", type=int, default=1022)
    ap.add_argument("--exclude", type=Path, nargs="*", default=None,
                    help="variant tables whose (protein, mutant) pairs must never be\n"
                         "generated. Defaults to the val and test splits sitting\n"
                         "alongside --train, which is what prevents a synthetic variant\n"
                         "from reconstructing a held-out one.")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--allow-cpu", action="store_true")
    ap.add_argument("--checkpoint-every", type=int, default=100,
                    help="write a resumable checkpoint every N proteins (0 disables)")
    ap.add_argument("--no-resume", action="store_true",
                    help="ignore any existing checkpoint and generate from scratch")
    args = ap.parse_args()

    import esm

    device = pick_device(args.allow_cpu)
    df = pd.read_parquet(args.train)

    # Held-out variants must be unreachable by generation. Default to the val/test
    # splits next to the training file; --exclude overrides, and an explicit empty
    # list disables the guard.
    exclude_paths = args.exclude
    if exclude_paths is None:
        exclude_paths = [
            p for p in (args.train.parent / f"variants_{s}.parquet" for s in ("val", "test"))
            if p.exists() and p != args.train
        ]
    forbidden: dict[str, set[str]] = {}
    for path in exclude_paths:
        held = pd.read_parquet(path, columns=["protein_id", "mutant"])
        for pid, mutant in zip(held["protein_id"], held["mutant"]):
            forbidden.setdefault(pid, set()).add(mutant)
    if exclude_paths:
        print(f"excluding {sum(len(v) for v in forbidden.values()):,} held-out variants "
              f"from generation ({', '.join(p.name for p in exclude_paths)})")

    if args.tiers:
        df = df[df["tier"].isin(args.tiers)]
    df = df[df["target_seq"].str.len() <= args.max_len].reset_index(drop=True)
    print(f"augmenting {df.protein_id.nunique()} proteins / {len(df)} real variants "
          f"at ratio {args.ratio}x with policy '{args.policy}'", flush=True)

    model, alphabet = getattr(esm.pretrained, args.model)()
    model = model.to(device).eval()
    batch_converter = alphabet.get_batch_converter()
    rng = np.random.default_rng(args.seed)

    # One masked forward pass per (protein, position), so this loop is as long as feature
    # extraction and just as expensive to lose. Two things follow, and both were learned
    # the hard way on infrastructure that reclaims the machine without warning.
    #
    # It reports progress, because a stage that prints only at its start and end is
    # indistinguishable from a hung one.
    #
    # It checkpoints, because without that a session reclaimed at minute 39 of a 40-minute
    # generation costs the whole stage. The checkpoint stores the rows produced so far
    # alongside the proteins already done, so a rerun resumes rather than restarting.
    import time as _time

    ckpt_path = args.out.with_suffix(".checkpoint.parquet")
    stamp_path = args.out.with_suffix(".checkpoint.json")
    # A checkpoint is only valid for the settings that produced it. Resuming across a
    # changed policy or ratio would blend two different experiments into one synthetic
    # set, and nothing downstream could detect it. The stamp lives in a sidecar rather
    # than in ``DataFrame.attrs`` because whether attrs survives a parquet round trip
    # depends on the pandas and pyarrow versions, and the remote machine's are not ours
    # to choose.
    stamp = {"policy": args.policy, "ratio": args.ratio, "seed": args.seed,
             "model": args.model, "tiers": sorted(args.tiers or []),
             "max_len": args.max_len}

    rows: list[dict] = []
    completed: set[str] = set()
    if ckpt_path.exists() and stamp_path.exists() and not args.no_resume:
        prior_stamp = json.loads(stamp_path.read_text())
        if prior_stamp == stamp:
            prior = pd.read_parquet(ckpt_path)
            rows = prior.to_dict("records")
            completed = set(prior["protein_id"])
            print(f"resuming from checkpoint: {len(completed)} proteins, "
                  f"{len(rows)} variants already generated", flush=True)
        else:
            differing = sorted(k for k in stamp if prior_stamp.get(k) != stamp[k])
            print(f"checkpoint was written with different {differing} -- ignoring it",
                  flush=True)

    total_proteins = df["protein_id"].nunique()
    started = _time.time()

    def write_checkpoint() -> None:
        ckpt_path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_parquet(ckpt_path, index=False)
        stamp_path.write_text(json.dumps(stamp, indent=2) + "\n")

    for index, (pid, grp) in enumerate(df.groupby("protein_id", sort=False), start=1):
        if pid in completed:
            continue
        positions = sorted({parse_mutant(m)[1] for m in grp["mutant"]})
        logprobs = position_logprobs(
            model, alphabet, batch_converter, grp["target_seq"].iloc[0], positions,
            device, args.batch_size,
        )
        rows += propose_for_protein(
            grp, logprobs, alphabet, args.ratio, args.policy, args.temperature, rng,
            forbidden=forbidden.get(pid),
        )
        completed.add(pid)
        if args.checkpoint_every and index % args.checkpoint_every == 0:
            write_checkpoint()
        if index % 50 == 0 or index == total_proteins:
            elapsed = _time.time() - started
            rate = index / elapsed if elapsed else 0
            print(f"  {index}/{total_proteins} proteins | {len(rows)} proposed | "
                  f"{rate:.1f} prot/s | elapsed {elapsed / 60:.1f}m | "
                  f"eta {(total_proteins - index) / rate / 60 if rate else 0:.1f}m",
                  flush=True)

    out = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.out, index=False)
    ckpt_path.unlink(missing_ok=True)
    stamp_path.unlink(missing_ok=True)
    print(f"generated {len(out)} synthetic variants "
          f"({out.label.mean():.1%} labelled pathogenic) -> {args.out}")


if __name__ == "__main__":
    main()
