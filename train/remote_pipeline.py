"""Full-scale pipeline, executed on a Colab GPU VM.

Sent to the VM by `launch.sh` after the code files have been uploaded. Everything here
runs remotely; nothing in this file is meant to execute on the laptop.

Design notes
------------
* **Colab's preinstalled torch is used as-is.** Colab ships a torch build matched to the
  VM's CUDA driver; reinstalling it from PyPI is the most common way to break a Colab
  GPU session. Only genuinely missing packages are installed.
* **Data is downloaded on the VM, not uploaded.** The ProteinGym clinical benchmark is
  a 10 MB public S3 object; pulling it from the VM's network is far faster than pushing
  it from a laptop, and it keeps the upload to a handful of small source files.
* **Stages mirror `code/scripts/run_pipeline.sh` exactly**, so a result produced here is
  the same computation as the CPU proof run with different flags -- which is the point
  of having done the proof run at all.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path("/content/code")

# Settings arrive as a JSON file uploaded next to this script rather than as environment
# variables: `colab exec` does not forward the caller's environment, and prepending an
# os.environ prelude to this file breaks `from __future__`, which must stay first.
_settings = Path("/content/pipeline_env.json")
if _settings.exists():
    os.environ.update(json.loads(_settings.read_text()))
MODEL = os.environ.get("ESM_MODEL", "esm2_t33_650M_UR50D")
RATIOS = [int(r) for r in os.environ.get("RATIOS", "1,5,20").split(",")]
POLICIES = os.environ.get("POLICIES", "neighbour,threshold").split(",")
TIERS = os.environ.get("TIERS", "ultra_sparse sparse").split()
MAX_LEN = os.environ.get("MAX_LEN", "1022")
# When set, shrink the benchmark to proteins at most this long before doing anything.
# Used for smoke tests: it exercises every stage on a fraction of the data.
SUBSET_MAX_LEN = os.environ.get("SUBSET_MAX_LEN", "").strip()

# Free Colab reclaims VMs without warning, taking the local disk with them. Feature
# extraction is the expensive stage and it checkpoints, but a checkpoint on ephemeral
# disk is worthless once the VM is gone. When Drive is mounted, interim artefacts live
# there instead, so a reclaimed session costs only the work since the last checkpoint.
DRIVE_ROOT = Path("/content/drive/MyDrive/genai-rare")
USE_DRIVE = Path("/content/drive/MyDrive").exists()
INTERIM = (DRIVE_ROOT / "interim") if USE_DRIVE else (ROOT / "data" / "interim")

PROTEINGYM = "https://proteingym.s3.amazonaws.com/clinical_substitutions.parquet"
PROTEINGYM_REF = (
    "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/"
    "reference_files/clinical_substitutions.csv"
)


def archive_results() -> None:
    if USE_DRIVE:
        subprocess.run(["cp", "-r", str(ROOT / "results"), str(DRIVE_ROOT)], check=False)
    """Snapshot results so far. Called after every arm, not only at the end: a free VM
    can be reclaimed mid-grid, and an archive written only on completion means the arms
    that *did* finish are lost along with the ones that did not."""
    subprocess.run(
        ["tar", "czf", "/content/results.tar.gz", "-C", str(ROOT), "results"],
        check=False,
    )


def run(cmd: list[str], *, label: str) -> None:
    print(f"\n=== {label} ===", flush=True)
    started = time.time()
    result = subprocess.run(cmd, cwd=ROOT)
    if result.returncode != 0:
        raise SystemExit(f"FAILED ({label}): exit {result.returncode}")
    print(f"--- {label} done in {time.time() - started:.0f}s", flush=True)


def ensure_packages() -> None:
    """Install only what is missing. Colab's torch is left strictly alone."""
    import importlib.util

    needed = []
    for module, package in [
        ("esm", "fair-esm"),
        ("pandas", "pandas"),
        ("pyarrow", "pyarrow"),
        ("sklearn", "scikit-learn"),
        ("Bio", "biopython"),
        ("tabulate", "tabulate"),
    ]:
        if importlib.util.find_spec(module) is None:
            needed.append(package)

    if needed:
        print(f"installing: {needed}", flush=True)
        subprocess.run([sys.executable, "-m", "pip", "install", "-q", *needed], check=True)
    else:
        print("all packages already present", flush=True)


def report_hardware() -> None:
    import torch

    print(f"torch {torch.__version__} | CUDA available: {torch.cuda.is_available()}", flush=True)
    if not torch.cuda.is_available():
        raise SystemExit(
            "No GPU on this VM. Provision one with `colab new --gpu T4` (or L4/A100) -- "
            "running the full benchmark on CPU is what this whole setup exists to avoid."
        )
    print(f"device: {torch.cuda.get_device_name(0)}", flush=True)


def fetch_data() -> None:
    raw = ROOT / "data" / "raw" / "proteingym"
    raw.mkdir(parents=True, exist_ok=True)
    for url, name in [
        (PROTEINGYM, "clinical_substitutions.parquet"),
        (PROTEINGYM_REF, "reference_clinical_substitutions.csv"),
    ]:
        target = raw / name
        if target.exists():
            print(f"have {name}", flush=True)
            continue
        print(f"downloading {name}", flush=True)
        subprocess.run(["curl", "-fsSL", "-o", str(target), url], check=True)


def main() -> None:
    started = time.time()
    INTERIM.mkdir(parents=True, exist_ok=True)
    print(f"interim artefacts -> {INTERIM} "
          f"({'Drive, survives VM loss' if USE_DRIVE else 'LOCAL, lost if VM is reclaimed'})",
          flush=True)
    ensure_packages()
    report_hardware()
    fetch_data()

    py = sys.executable
    run([py, "scripts/build_splits.py"], label="1/5 splits")

    # `data` is where every later stage reads its splits from: the full benchmark
    # normally, or the length-limited subset when running a smoke test.
    data = "data/processed"
    if SUBSET_MAX_LEN:
        run([py, "scripts/make_proof_subset.py", "--max-len", SUBSET_MAX_LEN],
            label=f"1b/5 subset (<= {SUBSET_MAX_LEN} residues)")
        data = "data/processed/proof"
        print(f"SMOKE TEST: using {data}", flush=True)

    for split in ("train", "test"):
        run(
            [py, "models/esm_features.py",
             "--variants", f"{data}/variants_{split}.parquet",
             "--out", str(INTERIM / f"features_{split}.npz"),
             "--model", MODEL, "--max-len", MAX_LEN, "--tiers", *TIERS],
            label=f"2/5 features [{split}]",
        )

    run(
        [py, "models/train_eval.py",
         "--train", str(INTERIM / "features_train.npz"),
         "--test", str(INTERIM / "features_test.npz"),
         "--tag", "baseline"],
        label="3/5 baseline",
    )

    arms = []
    # Ratio is the OUTER loop on purpose. Free Colab can reclaim the VM at any time, so
    # the arms are ordered by scientific priority: every policy at the cheapest ratio
    # completes before any expensive ratio starts. Losing the session then costs a
    # ratio point, not the policy comparison the central claim rests on.
    for ratio in RATIOS:
        for policy in POLICIES:
            tag = f"{policy}_{ratio}x"
            syn = str(INTERIM / f"synthetic_{tag}.parquet")

            run(
                [py, "generation/synthesize.py",
                 "--train", f"{data}/variants_train.parquet",
                 "--out", syn, "--model", MODEL, "--policy", policy,
                 "--ratio", str(ratio), "--tiers", *TIERS, "--max-len", MAX_LEN],
                label=f"4/5 generate [{tag}]",
            )

            filtered = str(INTERIM / f"synthetic_{tag}_filtered.parquet")
            run(
                [py, "generation/filters.py",
                 "--synthetic", syn, "--real", f"{data}/variants_train.parquet",
                 "--real-features", str(INTERIM / "features_train.npz"),
                 "--out", filtered, "--filters", "blosum", "score_floor"],
                label=f"4/5 filter [{tag}]",
            )

            # The filtered set is always a subset of the unfiltered one, so ESM2
            # runs once per policy and the filtered features are selected from it.
            unfiltered_feat = str(INTERIM / f"features_syn_{tag}.npz")
            filtered_feat = str(INTERIM / f"features_syn_{tag}_filtered.npz")
            run(
                [py, "models/esm_features.py", "--variants", syn,
                 "--out", unfiltered_feat, "--model", MODEL, "--max-len", MAX_LEN],
                label=f"5/5 featurise [{tag}]",
            )
            run(
                [py, "scripts/subset_features.py", "--features", unfiltered_feat,
                 "--keep", filtered, "--out", filtered_feat],
                label=f"5/5 subset features [{tag}]",
            )

            for kind, feat in (("unfiltered", unfiltered_feat), ("filtered", filtered_feat)):
                arm_tag = f"{tag}_{kind}"
                run(
                    [py, "models/train_eval.py",
                     "--train", str(INTERIM / "features_train.npz"),
                     "--test", str(INTERIM / "features_test.npz"),
                     "--augment", feat, "--tag", arm_tag],
                    label=f"5/5 train [{arm_tag}]",
                )
                arms.append(arm_tag)
                archive_results()

    run([py, "scripts/compare_arms.py", "--baseline", "baseline", "--arms", *arms],
        label="comparison")
    archive_results()

    archive = Path("/content/results.tar.gz")
    subprocess.run(
        ["tar", "czf", str(archive), "-C", str(ROOT), "results"], check=True
    )
    print(f"\nALL DONE in {(time.time() - started) / 60:.1f} min", flush=True)
    print(f"results archive: {archive} ({archive.stat().st_size / 1e6:.1f} MB)", flush=True)


if __name__ == "__main__":
    # Completion markers. The launcher polls for these because the job runs detached:
    # `colab exec` is synchronous with a short timeout and cannot hold a multi-hour run.
    done = Path("/content/PIPELINE_DONE")
    failed = Path("/content/PIPELINE_FAILED")
    for marker in (done, failed):
        marker.unlink(missing_ok=True)
    try:
        main()
        done.write_text("ok\n")
    except BaseException:
        import traceback
        failed.write_text(traceback.format_exc())
        raise
