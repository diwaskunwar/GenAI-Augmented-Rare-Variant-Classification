"""ESM2 feature extraction on a Kaggle GPU kernel.

Why Kaggle rather than Colab: a Kaggle kernel runs to completion or to a twelve-hour
limit, whereas free Colab reclaims the VM whenever it likes. Five sessions were lost that
way during this project, one after four hours, and the last attempt could not get a
machine at all. The work here is two feature-extraction passes totalling roughly two GPU
hours, which fits comfortably inside one kernel run and does not need the checkpointing
and resumption the Colab path required.

Inputs arrive as a Kaggle Dataset holding the two variant tables that still need features:
the ESM2-150M threshold arm, and the sampled ClinVar deployment set. Everything
downstream -- training, paired tests, deployment scoring -- is CPU work and runs on the
laptop, so nothing else needs to be uploaded and nothing large comes back.

Outputs land in /kaggle/working and are retrieved with `kaggle kernels output`.
"""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

IN = Path("/kaggle/input")
OUT = Path("/kaggle/working")
MODEL = "esm2_t33_650M_UR50D"
LAYER = 33
MAX_LEN = 1022

# Kaggle images carry torch already; only the ESM package is missing. Installing torch
# here is the standard way to break a Kaggle GPU image, so it is left alone.
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "fair-esm"], check=True)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
import esm  # noqa: E402

assert torch.cuda.is_available(), "no GPU on this kernel; enable the accelerator"
device = torch.device("cuda")
print(f"torch {torch.__version__} on {torch.cuda.get_device_name(0)}", flush=True)


def parse_mutant(m: str) -> tuple[str, int, str]:
    return m[0], int(m[1:-1]), m[-1]


@torch.no_grad()
def wt_marginals(model, alphabet, convert, seq, positions, chunk):
    """Log-probability vector at each masked position of the wild-type sequence."""
    out = {}
    for start in range(0, len(positions), chunk):
        block = positions[start:start + chunk]
        _, _, tokens = convert([(f"s{i}", seq) for i in range(len(block))])
        tokens = tokens.to(device)
        for row, pos in enumerate(block):
            tokens[row, pos] = alphabet.mask_idx
        logprobs = torch.log_softmax(model(tokens)["logits"], dim=-1)
        for row, pos in enumerate(block):
            out[pos] = logprobs[row, pos].float().cpu()
    return out


@torch.no_grad()
def embed(model, convert, seqs, chunk):
    pooled, per_residue = [], []
    for start in range(0, len(seqs), chunk):
        block = seqs[start:start + chunk]
        _, _, tokens = convert([(f"s{i}", s) for i, s in enumerate(block)])
        reps = model(tokens.to(device), repr_layers=[LAYER])["representations"][LAYER]
        for row, s in enumerate(block):
            r = reps[row, 1:len(s) + 1].float()
            pooled.append(r.mean(0).cpu().numpy())
            per_residue.append(r.cpu().numpy())
    return pooled, per_residue


def featurise(variants: Path, out: Path, batch: int) -> None:
    df = pd.read_parquet(variants)
    df = df[df["target_seq"].str.len() <= MAX_LEN].reset_index(drop=True)
    print(f"\n=== {variants.name}: {len(df)} variants, "
          f"{df['protein_id'].nunique()} proteins ===", flush=True)

    model, alphabet = getattr(esm.pretrained, MODEL)()
    model = model.to(device).eval()
    convert = alphabet.get_batch_converter()

    n = len(df)
    dim = model.embed_dim
    zero_shot = np.zeros(n, dtype=np.float32)
    emb_mut = np.zeros((n, dim), dtype=np.float32)
    emb_wt = np.zeros((n, dim), dtype=np.float32)
    emb_pos = np.zeros((n, dim), dtype=np.float32)
    emb_delta = np.zeros((n, dim), dtype=np.float32)

    started = time.time()
    done = 0
    total_proteins = df["protein_id"].nunique()
    for index, (_, grp) in enumerate(df.groupby("protein_id", sort=False), start=1):
        wt = grp["target_seq"].iloc[0]
        parsed = [parse_mutant(m) for m in grp["mutant"]]
        positions = sorted({p for _, p, _ in parsed})

        logprobs = wt_marginals(model, alphabet, convert, wt, positions, batch)
        wt_pooled, wt_res = embed(model, convert, [wt], batch)
        mut_pooled, mut_res = embed(model, convert, grp["mutated_sequence"].tolist(), batch)

        for row, (idx, (wt_aa, pos, mt_aa)) in enumerate(zip(grp.index, parsed)):
            lp = logprobs[pos]
            zero_shot[idx] = (lp[alphabet.get_idx(mt_aa)]
                              - lp[alphabet.get_idx(wt_aa)]).item()
            emb_mut[idx] = mut_pooled[row]
            emb_wt[idx] = wt_pooled[0]
            emb_pos[idx] = mut_res[row][pos - 1]
            emb_delta[idx] = mut_res[row][pos - 1] - wt_res[0][pos - 1]

        done += len(grp)
        if index % 100 == 0 or index == total_proteins:
            elapsed = time.time() - started
            rate = done / elapsed if elapsed else 0
            print(f"  {index}/{total_proteins} proteins | {done}/{n} variants | "
                  f"{rate:.1f} var/s | {elapsed / 60:.1f}m elapsed | "
                  f"eta {(n - done) / rate / 60 if rate else 0:.1f}m", flush=True)

    np.savez_compressed(
        out,
        protein_id=df["protein_id"].to_numpy(), mutant=df["mutant"].to_numpy(),
        label=df["label"].to_numpy(), tier=df["tier"].to_numpy(),
        zero_shot=zero_shot, emb_mut=emb_mut, emb_wt=emb_wt,
        emb_pos=emb_pos, emb_delta=emb_delta,
    )
    print(f"wrote {out} ({out.stat().st_size / 1e6:.0f} MB)", flush=True)
    del model
    torch.cuda.empty_cache()


def main() -> None:
    """Featurise exactly the variants the ESM2-150M features already cover.

    The scale comparison is only a comparison if the two encoders saw the same variants.
    Rather than re-derive whatever filter produced the 150M subset, scale_keys.parquet
    lists its (protein_id, mutant) pairs directly, so the subset is identical by
    construction and a later reader can check that claim against one small file.
    """
    print("contents of /kaggle/input:", flush=True)
    if IN.exists():
        for path in sorted(IN.rglob("*")):
            if path.is_file():
                print(f"  {path} ({path.stat().st_size / 1e6:.1f} MB)", flush=True)
    else:
        raise SystemExit("/kaggle/input does not exist")

    def find(name: str) -> Path:
        hit = next((p for p in IN.rglob(name)), None)
        if hit is None:
            raise SystemExit(f"{name} is not mounted; stage it with the dataset")
        return hit

    keys = pd.read_parquet(find("scale_keys.parquet")).astype(str)
    print(f"scale keys: {len(keys):,} variants, "
          f"{keys['protein_id'].nunique()} proteins", flush=True)

    for split in ("test", "train"):          # test first: smaller, and publishes sooner
        target = OUT / f"features_{split}.npz"
        if target.exists():
            print(f"skip {split}: already present", flush=True)
            continue

        want = keys[keys["split"] == split][["protein_id", "mutant"]]
        table = pd.read_parquet(find(f"variants_{split}.parquet"))
        before = len(table)
        table = table.astype({"protein_id": str, "mutant": str}).merge(
            want, on=["protein_id", "mutant"], how="inner")

        # A silent partial match would produce a feature file that looks fine and covers
        # the wrong variants, which is exactly the error this file exists to prevent.
        if len(table) != len(want):
            raise SystemExit(
                f"{split}: matched {len(table):,} of {len(want):,} keys against "
                f"{before:,} rows; the splits and the key table disagree")

        print(f"\n=== {split}: {len(table):,} variants, "
              f"{table['protein_id'].nunique()} proteins ===", flush=True)
        staged = OUT / f"_subset_{split}.parquet"
        table.to_parquet(staged, index=False)
        featurise(staged, target, 8)
        staged.unlink()

    print("\nALL DONE", flush=True)
    for path in sorted(OUT.glob("*")):
        if path.is_file():
            print(f"  {path.name} ({path.stat().st_size / 1e6:.1f} MB)", flush=True)


if __name__ == "__main__":
    main()
