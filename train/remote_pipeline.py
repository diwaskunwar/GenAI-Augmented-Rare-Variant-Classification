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
# Which blocks of work to attempt, in order. Free Colab hands back a VM after roughly an
# hour, so a run is normally assembled from several sessions; naming the stages lets a
# session be pointed at the part that is still missing instead of walking the whole
# pipeline to discover that everything up to the last stage is already on disk.
STAGES = os.environ.get("STAGES", "grid,vus,stats").split(",")
# VUS deployment set: how many uncertain variants to keep per protein. The full pool is
# 626,880 and does not fit in a free session; capping per protein keeps every gene
# represented rather than spending the budget on the few heavily sequenced ones.
VUS_PER_PROTEIN = os.environ.get("VUS_PER_PROTEIN", "20")
# Cold start refits a classifier once per sampled gene. The fits run in parallel, but a
# Colab VM has few cores and they are better spent keeping the GPU stages fed, so the
# remote default is half what the laptop uses. The test is paired across genes, and 150 is
# still ample for it.
COLD_START = os.environ.get("COLD_START", "150")
# Refitting is deterministic -- L-BFGS logistic regression on a fixed design matrix -- so
# extra seeds cost time and tell you nothing beyond confirming that. Two is enough to
# demonstrate it; the laptop runs more where it is cheap.
SEEDS = os.environ.get("SEEDS", "2")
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


def features_match(npz: Path, variants: Path, tiers: list[str] | None,
                   max_len: int) -> bool:
    """Does an existing feature file actually describe this variants table?

    Restored artefacts are the reason this check exists. `launch.sh` re-uploads feature
    files rescued from a reclaimed session, and the skip logic in `run` only asks whether
    a file exists. A file left over from a different model, tier selection or benchmark
    version would then be accepted and concatenated against mismatched rows -- producing
    features that are well-formed, misaligned, and wrong in a way no downstream stage can
    detect.

    The filters replicated here mirror `models/esm_features.py`: tier selection first,
    then the ESM2 context limit. If that script's filtering changes, this must change
    with it, which is why the two are named the same way.
    """
    import numpy as np
    import pandas as pd

    try:
        with np.load(npz, allow_pickle=True) as z:
            keys = set(zip(z["protein_id"].tolist(), z["mutant"].tolist()))
    except Exception as exc:  # a truncated or partial restore
        print(f"    cannot read {npz.name}: {exc}", flush=True)
        return False

    df = pd.read_parquet(variants)
    if tiers:
        df = df[df["tier"].isin(tiers)]
    df = df[df["target_seq"].str.len() <= max_len]
    expected = set(zip(df["protein_id"].tolist(), df["mutant"].tolist()))
    if keys == expected:
        return True
    print(f"    {npz.name} covers {len(keys)} variants, this input needs "
          f"{len(expected)} ({len(expected - keys)} missing, "
          f"{len(keys - expected)} extra) -- recomputing", flush=True)
    return False


def run(cmd: list[str], *, label: str, produces: list[str] | None = None) -> None:
    """Run a stage, unless everything it produces is already on disk.

    Resumability is the whole design constraint here. Free Colab reclaimed five sessions
    during this project, one after four hours, and a pipeline that restarts from stage
    one on every relaunch can never finish a run longer than a session. `produces` names
    the stage's outputs; when they all exist and are non-empty the stage is skipped, so
    relaunching after a reclamation costs only the stage that was interrupted.

    Feature files are safe to test this way because `esm_features.py` writes its final
    `.npz` in one call at the end and removes its checkpoint afterwards: a file that
    exists is a file that finished.
    """
    if produces:
        paths = [Path(p) if Path(p).is_absolute() else ROOT / p for p in produces]
        if all(p.exists() and p.stat().st_size > 0 for p in paths):
            print(f"\n=== {label} === SKIP (already on disk)", flush=True)
            return
    print(f"\n=== {label} ===", flush=True)
    started = time.time()
    # `-u` because the child's stdout is a log file, not a terminal, so Python
    # block-buffers it. A stage that prints only at its start and end then appears to
    # produce nothing for however long it runs, and on infrastructure that reclaims the
    # machine without warning there is no way to tell working from hung.
    if cmd[0] == sys.executable and "-u" not in cmd:
        cmd = [cmd[0], "-u", *cmd[1:]]
    result = subprocess.run(cmd, cwd=ROOT, check=False)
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
        ("scipy", "scipy"),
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
    print(f"stages: {STAGES} | model: {MODEL} | ratios: {RATIOS} | policies: {POLICIES}",
          flush=True)
    ensure_packages()
    report_hardware()
    fetch_data()

    py = sys.executable
    run([py, "scripts/build_splits.py"], label="splits",
        produces=["data/processed/variants_train.parquet",
                  "data/processed/variants_test.parquet",
                  "data/processed/protein_manifest.csv"])

    # `data` is where every later stage reads its splits from: the full benchmark
    # normally, or the length-limited subset when running a smoke test.
    data = "data/processed"
    if SUBSET_MAX_LEN:
        run([py, "scripts/make_proof_subset.py", "--max-len", SUBSET_MAX_LEN],
            label=f"subset (<= {SUBSET_MAX_LEN} residues)",
            produces=["data/processed/proof/variants_train.parquet"])
        data = "data/processed/proof"
        print(f"SMOKE TEST: using {data}", flush=True)

    real = {split: INTERIM / f"features_{split}.npz" for split in ("train", "test")}
    for split in ("train", "test"):
        variants = ROOT / data / f"variants_{split}.parquet"
        if real[split].exists() and not features_match(
            real[split], variants, TIERS, int(MAX_LEN)
        ):
            real[split].unlink()
        run(
            [py, "models/esm_features.py",
             "--variants", f"{data}/variants_{split}.parquet",
             "--out", str(real[split]),
             "--model", MODEL, "--max-len", MAX_LEN, "--tiers", *TIERS],
            label=f"features [{split}]", produces=[str(real[split])],
        )

    run(
        [py, "models/train_eval.py",
         "--train", str(real["train"]), "--test", str(real["test"]),
         "--tag", "baseline"],
        label="baseline", produces=["results/tables/metrics_baseline.csv"],
    )
    archive_results()

    # Arm features are needed by both the grid comparison and the VUS deployment stage,
    # so the paths are computed once and the two stages agree on them by construction.
    arm_features: dict[str, Path] = {}
    arms: list[str] = []

    if "grid" in STAGES:
        # Ratio is the OUTER loop on purpose. Free Colab can reclaim the VM at any time,
        # so the arms are ordered by scientific priority: every policy at the cheapest
        # ratio completes before any expensive ratio starts. Losing the session then
        # costs a ratio point, not the policy comparison the central claim rests on.
        for ratio in RATIOS:
            for policy in POLICIES:
                tag = f"{policy}_{ratio}x"
                syn = str(INTERIM / f"synthetic_{tag}.parquet")

                run(
                    [py, "generation/synthesize.py",
                     "--train", f"{data}/variants_train.parquet",
                     "--out", syn, "--model", MODEL, "--policy", policy,
                     "--ratio", str(ratio), "--tiers", *TIERS, "--max-len", MAX_LEN,
                     "--exclude", f"{data}/variants_val.parquet",
                     f"{data}/variants_test.parquet"],
                    label=f"generate [{tag}]", produces=[syn],
                )

                filtered = str(INTERIM / f"synthetic_{tag}_filtered.parquet")
                run(
                    [py, "generation/filters.py",
                     "--synthetic", syn, "--real", f"{data}/variants_train.parquet",
                     "--real-features", str(real["train"]),
                     "--out", filtered, "--filters", "blosum", "score_floor"],
                    label=f"filter [{tag}]", produces=[filtered],
                )

                # The filtered set is always a subset of the unfiltered one, so ESM2
                # runs once per policy and the filtered features are selected from it.
                unfiltered_feat = str(INTERIM / f"features_syn_{tag}.npz")
                filtered_feat = str(INTERIM / f"features_syn_{tag}_filtered.npz")
                if (Path(unfiltered_feat).exists()
                        and not features_match(Path(unfiltered_feat), Path(syn),
                                               None, int(MAX_LEN))):
                    Path(unfiltered_feat).unlink()
                run(
                    [py, "models/esm_features.py", "--variants", syn,
                     "--out", unfiltered_feat, "--model", MODEL, "--max-len", MAX_LEN],
                    label=f"featurise [{tag}]", produces=[unfiltered_feat],
                )
                run(
                    [py, "scripts/subset_features.py", "--features", unfiltered_feat,
                     "--keep", filtered, "--out", filtered_feat],
                    label=f"subset features [{tag}]", produces=[filtered_feat],
                )

                for kind, feat in (("unfiltered", unfiltered_feat),
                                   ("filtered", filtered_feat)):
                    arm_tag = f"{tag}_{kind}"
                    run(
                        [py, "models/train_eval.py",
                         "--train", str(real["train"]), "--test", str(real["test"]),
                         "--augment", feat, "--tag", arm_tag],
                        label=f"train [{arm_tag}]",
                        produces=[f"results/tables/metrics_{arm_tag}.csv"],
                    )
                    arm_features[arm_tag] = Path(feat)
                    arms.append(arm_tag)
                    archive_results()

        run([py, "scripts/compare_arms.py", "--baseline", "baseline", "--arms", *arms],
            label="comparison")

        # The controlled design is load-bearing for the central claim, and nothing
        # enforces it: the two policies receive identical molecules only because the
        # proposal sampler consumes the same random draws either way. Check it rather
        # than assume it. A failure here invalidates the label-disagreement number, so
        # the stage exits nonzero and the pipeline stops.
        for ratio in RATIOS:
            pair = [INTERIM / f"synthetic_{policy}_{ratio}x.parquet"
                    for policy in ("neighbour", "threshold")]
            feats = [INTERIM / f"features_syn_{policy}_{ratio}x.npz"
                     for policy in ("neighbour", "threshold")]
            if not all(p.exists() for p in pair):
                continue
            cmd = [py, "scripts/verify_policy_identity.py",
                   "--a", str(pair[0]), "--b", str(pair[1]),
                   "--tag", f"policy_identity_{ratio}x"]
            if all(f.exists() for f in feats):
                cmd += ["--a-features", str(feats[0]), "--b-features", str(feats[1])]
            run(cmd, label=f"policy identity [{ratio}x]",
                produces=[f"results/tables/policy_identity_{ratio}x.csv"])
        archive_results()

    # --- deployment on real unlabelled variants -------------------------------------
    # This is the only stage scored against variants nobody has classified, which is the
    # situation the method would actually be used in. It runs after the grid because the
    # comparison it makes is baseline-against-arm, so it needs the arm features; it runs
    # before the ratio sweep in priority terms for the same reason the 1x arms do.
    if "vus" in STAGES:
        vus_pool = ROOT / "data" / "processed" / "clinvar_vus_pool.parquet"
        if not vus_pool.exists():
            print("\n=== vus === SKIP: clinvar_vus_pool.parquet was not uploaded",
                  flush=True)
        else:
            vus_input = "data/processed/vus_input.parquet"
            run(
                [py, "scripts/build_vus_input.py", "--per-protein", VUS_PER_PROTEIN,
                 "--tiers", *TIERS, "--max-len", MAX_LEN, "--out", vus_input],
                label="vus input", produces=[vus_input],
            )
            vus_feat = INTERIM / "features_vus.npz"
            if vus_feat.exists() and not features_match(
                vus_feat, ROOT / vus_input, None, int(MAX_LEN)
            ):
                vus_feat.unlink()
            # Batching in esm_features.py happens within a protein, so the effective
            # batch is bounded by that protein's variant count. The labelled splits
            # average about seven variants per protein and waste most of a batch; the VUS
            # set is capped at VUS_PER_PROTEIN, so a batch that size is actually filled.
            # Same computation, fewer kernel launches.
            vus_batch = str(max(8, int(VUS_PER_PROTEIN) + 4))
            run(
                [py, "models/esm_features.py", "--variants", vus_input,
                 "--out", str(vus_feat), "--model", MODEL, "--max-len", MAX_LEN,
                 "--batch-size", vus_batch],
                label="vus features", produces=[str(vus_feat)],
            )
            # Only the 1x arms are compared here: the deployment question is whether
            # augmentation reorders real variants, and answering it at every ratio would
            # multiply the cost without changing what is being asked.
            specs = [f"{tag}={path}" for tag, path in arm_features.items()
                     if "_1x_" in tag and Path(path).exists()]
            if not specs:
                specs = [f"{name}={INTERIM / f'features_syn_{name}.npz'}"
                         for name in (f"{pol}_1x" for pol in POLICIES)
                         if (INTERIM / f"features_syn_{name}.npz").exists()]
            # `--arms` takes one or more values, so passing the flag with an empty list
            # is an argparse error rather than a no-op. A grid that did not finish should
            # still get the baseline scored, not crash the stage.
            arm_flag = ["--arms", *specs] if specs else []
            if not specs:
                print("    no 1x arm features on disk; scoring the baseline alone",
                      flush=True)
            run(
                [py, "scripts/score_vus.py", "--train", str(real["train"]),
                 "--vus", str(vus_feat), "--vus-table", vus_input, *arm_flag],
                label="vus deployment", produces=["results/tables/vus_deployment.csv"],
            )
            archive_results()

    # --- uncertainty on everything reported -----------------------------------------
    if "stats" in STAGES:
        specs = [f"{tag}={path}" for tag, path in arm_features.items()
                 if Path(path).exists()]
        if specs:
            # Tagged by model, or a run at a second scale would overwrite the first.
            sig_tag = f"significance_{MODEL}"
            run(
                [py, "scripts/significance.py", "--train", str(real["train"]),
                 "--test", str(real["test"]), "--arms", *specs,
                 "--seeds", SEEDS, "--tag", sig_tag],
                label="significance", produces=[f"results/tables/{sig_tag}.csv"],
            )
            archive_results()
        else:
            print("\n=== significance === SKIP: no arm features on disk", flush=True)

        # Needs no synthetic data, so it runs whether or not the grid completed.
        run(
            [py, "scripts/pooled_vs_pergene.py", "--train", str(real["train"]),
             "--test", str(real["test"]), "--tag", "pooled_vs_pergene",
             "--model", MODEL, "--cold-start", COLD_START],
            label="per-gene vs pooled",
            produces=["results/tables/pooled_vs_pergene.csv"],
        )
        # Repeated on genes that can carry a per-gene AUROC at all. The paper argues that
        # genes with two held-out variants cannot, so the estimator result must not rest
        # on them.
        run(
            [py, "scripts/pooled_vs_pergene.py", "--train", str(real["train"]),
             "--test", str(real["test"]), "--tag", "pooled_vs_pergene_min4",
             "--model", MODEL, "--cold-start", COLD_START,
             "--min-test-variants", "4"],
            label="per-gene vs pooled (evaluable genes)",
            produces=["results/tables/pooled_vs_pergene_min4.csv"],
        )
        run(
            [py, "scripts/gain_vs_size.py",
             "--estimators", "results/tables/pooled_vs_pergene.csv",
             "--tag", "gain_vs_size", "--model", MODEL],
            label="gain against gene size",
            produces=["results/tables/gain_vs_size.csv"],
        )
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
