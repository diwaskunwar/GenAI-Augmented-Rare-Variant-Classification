"""Extract ESM2 features and zero-shot scores for a variant table.

Produces, per variant:

``emb_mut``   mean-pooled ESM2 representation of the mutated sequence
``emb_wt``    mean-pooled representation of the wild-type sequence
``emb_pos``   the per-residue representation at the mutated position (mutant sequence)
``emb_delta`` ``emb_pos`` minus the wild-type representation at the same position
``zero_shot`` wild-type-marginal log-odds ``log p(mt | x_wt) - log p(wt | x_wt)``

The wild-type-marginal score is the standard ESM zero-shot variant-effect estimate
(Meier et al. 2021): mask the mutated position in the *wild-type* sequence, read the
log-probabilities of the wild-type and mutant residues, subtract. It needs one forward
pass per (protein, position), not one per variant, so it is cached across variants.

**This does not run on the project laptop.** ESM2 on CPU is too slow to be useful, so
the script refuses to start without a GPU unless ``--allow-cpu`` is passed explicitly.
Run it on Colab / a cluster / a rented GPU after ``uv sync``.

Usage
-----
    uv run python models/esm_features.py \\
        --variants data/processed/variants_train.parquet \\
        --out data/interim/features_train.npz \\
        --model esm2_t33_650M_UR50D
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[1]

# name -> (loader attribute on esm.pretrained, final layer index to read)
ESM_MODELS = {
    "esm2_t6_8M_UR50D": 6,
    "esm2_t12_35M_UR50D": 12,
    "esm2_t30_150M_UR50D": 30,
    "esm2_t33_650M_UR50D": 33,
    "esm2_t36_3B_UR50D": 36,
}


def pick_device(allow_cpu: bool) -> torch.device:
    if torch.cuda.is_available():
        return torch.device("cuda")
    if not allow_cpu:
        raise SystemExit(
            "No CUDA device found.\n"
            "ESM2 inference on CPU is too slow for this project's variant counts, so this\n"
            "script refuses to run without a GPU. Move to Colab / a cluster / a rented GPU\n"
            "(`uv sync` reproduces the environment there), or pass --allow-cpu if you really\n"
            "mean it -- e.g. a smoke test on a few hundred variants with esm2_t12_35M_UR50D."
        )
    return torch.device("cpu")


def parse_mutant(mutant: str) -> tuple[str, int, str]:
    """'R327Q' -> ('R', 327, 'Q'). Position is 1-based, as in the source data."""
    return mutant[0], int(mutant[1:-1]), mutant[-1]


@torch.no_grad()
def wt_marginal_scores(
    model, alphabet, batch_converter, seq: str, positions: list[int], device, chunk: int,
) -> dict[int, torch.Tensor]:
    """Log-probability vector over the alphabet at each masked position of `seq`.

    One masked forward pass per position, batched `chunk` at a time. Returns
    {1-based position: log_softmax vector}.
    """
    out: dict[int, torch.Tensor] = {}
    for start in range(0, len(positions), chunk):
        block = positions[start : start + chunk]
        # Tokenize the wild-type once per row, then overwrite the target position with
        # the mask token -- esm's batch_converter will not tokenize a literal "<mask>"
        # embedded in a sequence string.
        _, _, tokens = batch_converter([(f"seq{i}", seq) for i in range(len(block))])
        tokens = tokens.to(device)
        for row, pos in enumerate(block):
            tokens[row, pos] = alphabet.mask_idx  # +0 offset: index 0 is BOS
        logits = model(tokens)["logits"]
        logprobs = torch.log_softmax(logits, dim=-1)
        for row, pos in enumerate(block):
            out[pos] = logprobs[row, pos].float().cpu()
    return out


@torch.no_grad()
def embed(model, batch_converter, seqs: list[str], layer: int, device, chunk: int):
    """Mean-pooled and per-residue representations for a list of equal-purpose sequences."""
    pooled, per_residue = [], []
    for start in range(0, len(seqs), chunk):
        block = seqs[start : start + chunk]
        _, _, tokens = batch_converter([(f"s{i}", s) for i, s in enumerate(block)])
        tokens = tokens.to(device)
        reps = model(tokens, repr_layers=[layer])["representations"][layer]
        for row, s in enumerate(block):
            r = reps[row, 1 : len(s) + 1].float()  # strip BOS/EOS
            pooled.append(r.mean(0).cpu().numpy())
            per_residue.append(r.cpu().numpy())
    return pooled, per_residue


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variants", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--model", default="esm2_t33_650M_UR50D", choices=sorted(ESM_MODELS))
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--max-len", type=int, default=1022, help="ESM2 context limit")
    ap.add_argument("--allow-cpu", action="store_true")
    ap.add_argument("--tiers", nargs="*", default=None,
                    help="restrict to these sparsity tiers; omit for all")
    ap.add_argument("--checkpoint-every", type=int, default=100,
                    help="write a resumable checkpoint every N proteins (0 disables)")
    args = ap.parse_args()

    import esm  # imported late so --help works without torch weights on disk

    device = pick_device(args.allow_cpu)
    layer = ESM_MODELS[args.model]

    df = pd.read_parquet(args.variants)
    if args.tiers:
        before = len(df)
        df = df[df["tier"].isin(args.tiers)].reset_index(drop=True)
        print(f"tier filter {args.tiers}: {len(df)} of {before} variants")
    too_long = df["target_seq"].str.len() > args.max_len
    if too_long.any():
        print(f"skipping {too_long.sum()} variants in sequences longer than {args.max_len}")
        df = df[~too_long].reset_index(drop=True)

    model, alphabet = getattr(esm.pretrained, args.model)()
    model = model.to(device).eval()
    batch_converter = alphabet.get_batch_converter()

    zero_shot = np.zeros(len(df), dtype=np.float32)
    emb_mut = np.zeros((len(df), model.embed_dim), dtype=np.float32)
    emb_wt = np.zeros((len(df), model.embed_dim), dtype=np.float32)
    emb_pos = np.zeros((len(df), model.embed_dim), dtype=np.float32)
    emb_delta = np.zeros((len(df), model.embed_dim), dtype=np.float32)

    # Resumable checkpoints. A free Colab VM can be reclaimed mid-run, and this loop
    # otherwise holds everything in memory until the final savez -- a reclaimed VM then
    # costs the entire run. The checkpoint stores the arrays plus the set of proteins
    # already done, so a restart picks up where it stopped.
    ckpt_path = args.out.with_suffix(".checkpoint.npz")
    completed: set[str] = set()
    if ckpt_path.exists():
        with np.load(ckpt_path, allow_pickle=True) as z:
            if len(z["zero_shot"]) == len(df):
                zero_shot = z["zero_shot"]
                emb_mut, emb_wt = z["emb_mut"], z["emb_wt"]
                emb_pos, emb_delta = z["emb_pos"], z["emb_delta"]
                completed = set(z["completed"].tolist())
                print(f"resuming from checkpoint: {len(completed)} proteins already done",
                      flush=True)
            else:
                print("checkpoint shape does not match this input -- ignoring it",
                      flush=True)

    # Known inefficiency: batching happens *within* a protein, so the effective batch
    # size is bounded by that protein's variant count. On the sparse tiers this project
    # targets that is often 3-7, which wastes most of the batch. Measured on CPU with
    # esm2_t6_8M: the train split (~8.7 variants/protein) ran at roughly 7 variants/s,
    # while the test split (~3.1 variants/protein) ran several times slower despite
    # being a third of the size. The fix is to batch across proteins by grouping
    # equal-length sequences, which matters much more on a GPU than it does here.
    # Progress reporting matters more than it looks: this loop can run for hours on a
    # GPU with no side effects until the final savez, so without periodic output there
    # is no way to distinguish "working" from "hung" short of attaching to the process.
    import time as _time

    total_proteins = df["protein_id"].nunique()
    started = _time.time()
    done_variants = 0

    for protein_index, (protein_id, grp) in enumerate(
        df.groupby("protein_id", sort=False), start=1
    ):
        if protein_id in completed:
            done_variants += len(grp)
            continue

        wt_seq = grp["target_seq"].iloc[0]
        parsed = [parse_mutant(m) for m in grp["mutant"]]
        positions = sorted({p for _, p, _ in parsed})

        logprobs = wt_marginal_scores(
            model, alphabet, batch_converter, wt_seq, positions, device, args.batch_size
        )
        wt_pooled, wt_residues = embed(
            model, batch_converter, [wt_seq], layer, device, args.batch_size
        )
        mut_pooled, mut_residues = embed(
            model, batch_converter, grp["mutated_sequence"].tolist(), layer, device,
            args.batch_size,
        )

        for row, (idx, (wt_aa, pos, mt_aa)) in enumerate(zip(grp.index, parsed)):
            lp = logprobs[pos]
            zero_shot[idx] = (lp[alphabet.get_idx(mt_aa)] - lp[alphabet.get_idx(wt_aa)]).item()
            emb_mut[idx] = mut_pooled[row]
            emb_wt[idx] = wt_pooled[0]
            emb_pos[idx] = mut_residues[row][pos - 1]
            emb_delta[idx] = mut_residues[row][pos - 1] - wt_residues[0][pos - 1]

        done_variants += len(grp)
        completed.add(protein_id)

        if args.checkpoint_every and protein_index % args.checkpoint_every == 0:
            ckpt_path.parent.mkdir(parents=True, exist_ok=True)
            np.savez(
                ckpt_path, zero_shot=zero_shot, emb_mut=emb_mut, emb_wt=emb_wt,
                emb_pos=emb_pos, emb_delta=emb_delta,
                completed=np.array(sorted(completed), dtype=object),
            )
            print(f"  checkpoint written ({len(completed)} proteins)", flush=True)

        if protein_index % 50 == 0 or protein_index == total_proteins:
            elapsed = _time.time() - started
            rate = done_variants / elapsed if elapsed else 0
            remaining = (len(df) - done_variants) / rate if rate else 0
            print(
                f"  {protein_index}/{total_proteins} proteins | "
                f"{done_variants}/{len(df)} variants | "
                f"{rate:.1f} var/s | elapsed {elapsed / 60:.1f}m | "
                f"eta {remaining / 60:.1f}m",
                flush=True,
            )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        args.out,
        protein_id=df["protein_id"].to_numpy(),
        mutant=df["mutant"].to_numpy(),
        label=df["label"].to_numpy(),
        tier=df["tier"].to_numpy(),
        zero_shot=zero_shot,
        emb_mut=emb_mut,
        emb_wt=emb_wt,
        emb_pos=emb_pos,
        emb_delta=emb_delta,
    )
    ckpt_path.unlink(missing_ok=True)
    print(f"wrote {len(df)} variants x {model.embed_dim}-d features -> {args.out}")


if __name__ == "__main__":
    main()
