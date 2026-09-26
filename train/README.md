# train/

Runs the full-scale experiment on a **free Google Colab GPU**, using
[`google-colab-cli`](https://github.com/googlecolab/google-colab-cli).

```bash
bash train/launch.sh                 # T4, full grid
GPU=L4 bash train/launch.sh          # pick the accelerator
RATIOS=1,5 bash train/launch.sh      # shrink the grid
KEEP=1 bash train/launch.sh          # leave the VM up for inspection
```

Results land in `train/results/results/tables/`.

## Why this is a separate uv project

`code/` is pinned to **Python 3.11**, and that is forced by hardware, not preference:
this laptop is an Intel Mac (x86_64), and torch publishes **no macOS x86_64 wheel at any
current version** — 2.2.2 is the last one, and it supports at most cp312. Verified:

```
$ uv add torch          # in a Python 3.13 project
error: Distribution `torch==2.14.0` can't be installed because it doesn't have a
source distribution or wheel for the current platform
hint: You're on macOS (`macosx_15_0_x86_64`), but `torch` only has wheels for:
manylinux_2_28_aarch64, manylinux_2_28_x86_64, macosx_14_0_arm64, win_amd64
```

`google-colab-cli` requires **Python >=3.13**. The two constraints are irreconcilable in
one environment, so `train/` is its own uv project with its own `uv.lock`. It depends
only on the Colab CLI — no torch, no ESM — because it never runs the model locally; it
only drives the remote VM.

None of this constrains the *Colab* side: those VMs are Linux with a current CUDA torch,
so the full pipeline runs there unmodified.

## How it works

`launch.sh` orchestrates, `remote_pipeline.py` executes on the VM:

1. `colab new --gpu T4` — provision the VM.
2. Create the remote directory tree, then upload six source files from `code/`
   (`build_splits.py`, `compare_arms.py`, `esm_features.py`, `train_eval.py`,
   `synthesize.py`, `filters.py`).
3. `colab exec -f remote_pipeline.py` — the VM downloads ProteinGym itself (10 MB from
   S3, much faster than uploading), then runs splits → features → baseline →
   generate → filter → featurise → augmented arms → comparison.
4. `colab download` the results archive; `colab stop` releases the VM.

Two deliberate choices worth knowing:

- **Colab's preinstalled torch is left alone.** Colab ships a torch matched to the VM's
  CUDA driver; reinstalling it from PyPI is the usual way to break a GPU session.
  `remote_pipeline.py` installs only genuinely missing packages (`fair-esm`, etc.).
- **The remote stages are the same scripts as the CPU proof run**, with different flags
  (`esm2_t33_650M_UR50D` instead of `esm2_t6_8M_UR50D`, no `--allow-cpu`, full protein
  set instead of the ≤400-residue subset). That is what the proof run bought: the GPU
  run is a change of flags, not a debugging session.

## Configuration

| variable | default | meaning |
|---|---|---|
| `SESSION` | `rarevariant` | Colab session name |
| `GPU` | `T4` | `T4`, `L4`, `A100`, … (free tier is normally T4) |
| `ESM_MODEL` | `esm2_t33_650M_UR50D` | any model in `ESM_MODELS` |
| `RATIOS` | `1,5,20` | synthetic-to-real ratios |
| `POLICIES` | `neighbour,threshold` | labelling policies to compare |
| `TIERS` | `ultra_sparse sparse` | which tiers get augmented |
| `KEEP` | unset | `KEEP=1` leaves the VM running |

`ESM_MODEL`, `RATIOS`, `POLICIES`, `TIERS` are read by `remote_pipeline.py` on the VM,
so set them in the environment before `launch.sh` passes them through.

## Cost expectations

The free Colab tier gives a T4 with an idle timeout and a session cap. The full grid
(2 policies × 3 ratios × 2 filter arms = 12 augmented arms, plus baseline) involves a
lot of ESM2-650M inference over 2,300 proteins. If the session is cut short, shrink the
grid first (`RATIOS=1,5`), then the model (`ESM_MODEL=esm2_t30_150M_UR50D`) — and record
which setting produced which table, because arms from different models are not
comparable.

Authentication happens on the first `colab` command and opens a browser once.
