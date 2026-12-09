"""The three open research items, on a Kaggle GPU.

What is left after the four-arm grid are robustness questions rather than new claims:

1. **Classifier family.** Every number in the paper comes from logistic regression. If the
   per-gene failure is partly an artefact of that one choice, the central negative result
   softens. This needs no new features and runs first, so the answer arrives in minutes
   even if the rest of the kernel is lost.
2. **Generation variance.** One synthetic sample per policy was drawn. A different draw
   gives a different arm, and that spread has never been measured. Three further seeds.
3. **Ratio sweep.** Only 1x was run, so claim C4 is untested. 5x for both policies.

Unlike the first kernel, this one does not reimplement anything. The repository's own
scripts are uploaded and invoked, so what runs here is what the local test suite covers.
Reimplementing featurisation once was defensible for a single pass; doing it again for
generation, filtering and training would be three more chances to diverge silently from
the code the paper describes.

Ordering is by value per hour and by risk. The cheap, highest-value item runs first;
within the expensive items, each policy's artefacts are written as they complete, so a
kernel that dies at hour six still leaves everything finished before it.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tarfile
import time
import traceback
from pathlib import Path

IN = Path("/kaggle/input")
OUT = Path("/kaggle/working")
CODE = OUT / "code"
# Baked at push time by the launch script, like STAGES: Kaggle does not carry the
# caller's environment into a kernel. SCALE picks which encoder's features this run
# trains on, and every path and arm tag below is derived from it so the two scales
# cannot be mixed in one table.
SCALE = os.environ.get("SCALE", "esm150m")
MODELS = {"esm150m": "esm2_t30_150M_UR50D", "esm650m": "esm2_t33_650M_UR50D"}
if SCALE not in MODELS:
    raise SystemExit(f"SCALE={SCALE!r} is not one of {sorted(MODELS)}")
MODEL = MODELS[SCALE]
# Human-readable label for table captions; the tag must match the features actually used.
MODEL_LABEL = {"esm150m": "ESM2-150M", "esm650m": "ESM2-650M"}[SCALE]
MAX_LEN = "1022"
TIERS = ["ultra_sparse", "sparse"]

# Stages can be selected from the kernel metadata if a run needs splitting across
# sessions; by default everything runs.
STAGES = os.environ.get("STAGES", "families,seeds,ratio").split(",")

# Kaggle images carry torch, scikit-learn, scipy and joblib. fair-esm supplies the model;
# biopython supplies the BLOSUM62 matrix the plausibility filter reads. Installing torch
# here is the standard way to break a Kaggle GPU image, so it is left alone.
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "fair-esm", "biopython"],
               check=True)

# Import every third-party module the uploaded scripts need, before hours of GPU work
# rather than after. The previous run spent twenty minutes generating an arm and then
# failed on `import Bio` in the filter that followed it.
for module in ("esm", "Bio", "sklearn", "scipy", "joblib", "pandas", "numpy"):
    __import__(module)
print("dependency check passed", flush=True)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

assert torch.cuda.is_available(), "no GPU on this kernel; enable the accelerator"
print(f"torch {torch.__version__} on {torch.cuda.get_device_name(0)}", flush=True)


def find(name: str) -> Path:
    """Locate a mounted input by basename.

    The first kernel of this project printed `inputs: []` and exited cleanly because its
    glob assumed the dataset mounts one level below /kaggle/input. It mounts at
    /kaggle/input/datasets/<user>/<slug>/, three levels down. Searching recursively and
    failing loudly is the fix.
    """
    hits = [p for p in IN.rglob(name) if p.is_file()]
    if not hits:
        listing = sorted(str(p) for p in IN.rglob("*") if p.is_file())
        raise SystemExit(f"{name} is not mounted. /kaggle/input holds:\n  " +
                         "\n  ".join(listing or ["(nothing)"]))
    return hits[0]


def sh(args: list[str], label: str) -> None:
    """Run a repository script from the code root, streaming its output."""
    print(f"\n=== {label} ===", flush=True)
    started = time.time()
    result = subprocess.run([sys.executable, *args], cwd=CODE, check=False)
    if result.returncode != 0:
        raise SystemExit(f"{label} failed with exit code {result.returncode}")
    print(f"--- {label} done in {(time.time() - started) / 60:.1f}m ---", flush=True)


def stage(name: str) -> bool:
    return name in STAGES


# ----------------------------------------------------------------- unpack the repository
print("contents of /kaggle/input:", flush=True)
for path in sorted(IN.rglob("*")):
    if path.is_file():
        print(f"  {path} ({path.stat().st_size / 1e6:.1f} MB)", flush=True)

def install_code() -> None:
    """Put the repository's scripts where the kernel can run them.

    Kaggle unpacks archives on upload, so a tarball of the source arrives already
    extracted as a directory and `code.tar.gz` never exists on the mount. Both shapes are
    handled: the directory is copied if present, the tarball extracted if it is not.

    macOS `tar` writes an AppleDouble `._name` sidecar beside every file. Those are not
    Python and must not land next to the modules, so they are skipped on the way in.
    """
    CODE.mkdir(parents=True, exist_ok=True)
    roots = [p for p in IN.rglob("code")
             if p.is_dir() and (p / "models").is_dir() and (p / "scripts").is_dir()]
    if roots:
        src = roots[0]
        copied = 0
        for path in src.rglob("*"):
            if path.is_file() and not path.name.startswith("._"):
                dest = CODE / path.relative_to(src)
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(path.read_bytes())
                copied += 1
        print(f"copied {copied} source files from {src}", flush=True)
        return

    archives = [p for p in IN.rglob("code.tar.gz") if p.is_file()]
    if not archives:
        listing = sorted(str(p) for p in IN.rglob("*") if p.is_file())
        raise SystemExit("neither a code/ directory nor code.tar.gz is mounted. "
                         "/kaggle/input holds:\n  " + "\n  ".join(listing or ["(nothing)"]))
    with tarfile.open(archives[0]) as tar:
        members = [m for m in tar.getmembers() if not Path(m.name).name.startswith("._")]
        tar.extractall(CODE, members=members)
    print(f"extracted {archives[0]}", flush=True)


install_code()
print(f"code root holds: {sorted(p.name for p in CODE.iterdir())}", flush=True)

DATA = CODE / "data" / "processed"
INTERIM = CODE / "data" / "interim" / SCALE
DATA.mkdir(parents=True, exist_ok=True)
INTERIM.mkdir(parents=True, exist_ok=True)

for name in ("variants_train.parquet", "variants_val.parquet", "variants_test.parquet"):
    (DATA / name).write_bytes(find(name).read_bytes())
for name in ("features_train.npz", "features_test.npz"):
    (INTERIM / name).write_bytes(find(name).read_bytes())
print("staged inputs into the code tree", flush=True)


def publish(path: Path) -> None:
    """Copy a finished artefact to /kaggle/working so it survives the session."""
    if path.exists():
        (OUT / path.name).write_bytes(path.read_bytes())
        print(f"  published {path.name} ({path.stat().st_size / 1e6:.1f} MB)", flush=True)


# ------------------------------------------------------ 1. does the classifier matter?
if stage("families"):
    sh(["scripts/classifier_families.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--model", MODEL_LABEL, "--jobs", "4", "--tag", "classifier_families_150m"],
       "classifier families (ESM2-150M)")
    tables = CODE / "results" / "tables"
    for name in ("classifier_families_150m.csv", "classifier_families_150m.md"):
        publish(tables / name)


# ------------------------------- 1b. does the pooled win survive the measurable genes?
if stage("families_evaluable"):
    # The manuscript withdraws the pooled-beats-zero-shot claim because per-gene AUROC is
    # degenerate on genes with one or two held-out variants. Those genes are in the
    # unrestricted table above, so that table cannot settle it either way. Repeating the
    # comparison on genes with at least four held-out variants is the same restriction
    # pooled_vs_pergene.py already applies, and it is what decides whether the manuscript
    # is being honest or merely understating the result.
    sh(["scripts/classifier_families.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--min-test-variants", "4",
        "--model", MODEL_LABEL, "--jobs", "4",
        "--tag", "classifier_families_150m_min4"],
       "classifier families, genes with >=4 held-out variants (ESM2-150M)")
    tables = CODE / "results" / "tables"
    for name in ("classifier_families_150m_min4.csv", "classifier_families_150m_min4.md"):
        publish(tables / name)


def rows_in(path: Path) -> int | None:
    """Row count of a finished artefact, or None if it cannot be read.

    A kernel killed mid-write still has /kaggle/working saved, so a half-written file can
    be published and then mounted by the next run. Treating "the file exists" as "the
    stage is done" would therefore resume onto a truncated artefact and report numbers
    computed from it. Opening the file is the cheap way to tell the two apart.
    """
    try:
        if path.suffix == ".parquet":
            return len(pd.read_parquet(path, columns=["mutant"]))
        if path.suffix == ".npz":
            with np.load(path, allow_pickle=True) as z:
                return len(z[next(iter(z.keys()))])
    except Exception as exc:
        print(f"  {path.name} is present but unreadable ({exc}); recomputing", flush=True)
        return None
    return None


def reusable(path: Path, expect: int | None = None) -> bool:
    """True when `path` holds a complete artefact this run can skip recomputing."""
    if not path.exists():
        return False
    n = rows_in(path)
    if n is None:
        return False
    if expect is not None and n != expect:
        print(f"  {path.name} has {n:,} rows, expected {expect:,}; recomputing",
              flush=True)
        return False
    print(f"  reusing {path.name} ({n:,} rows)", flush=True)
    return True


def generate(tag: str, policy: str, ratio: int, seed: int) -> None:
    """Generate, filter and featurise one arm, publishing each artefact as it lands.

    Every step is skipped when its output is already present and complete, so a run that
    was cut short by the session limit resumes where it stopped rather than restarting.
    Artefacts reach a later run through the dataset: publish puts them in /kaggle/working,
    fetch brings them down, and STAGE_SYN=1 sends them back up, where link_mounted puts
    them in the tree this function looks at. Resuming does not reduce the total GPU-hours
    a job costs; it is what makes a job longer than one session possible at all.
    """
    syn = INTERIM / f"synthetic_{tag}.parquet"
    filtered = INTERIM / f"synthetic_{tag}_filtered.parquet"
    feats = INTERIM / f"features_syn_{tag}.npz"

    if reusable(feats) and reusable(syn) and reusable(filtered):
        print(f"--- {tag} already complete; skipping ---", flush=True)
        for path in (syn, filtered, feats):
            publish(path)
        return

    if not reusable(syn):
        sh(["generation/synthesize.py",
            "--train", str(DATA / "variants_train.parquet"),
            "--out", str(syn), "--model", MODEL, "--policy", policy,
            "--ratio", str(ratio), "--tiers", *TIERS, "--max-len", MAX_LEN,
            "--seed", str(seed),
            "--exclude", str(DATA / "variants_val.parquet"),
            str(DATA / "variants_test.parquet")],
           f"generate [{tag}]")
    publish(syn)

    expected = rows_in(syn)
    if not reusable(filtered):
        sh(["generation/filters.py",
            "--synthetic", str(syn), "--real", str(DATA / "variants_train.parquet"),
            "--real-features", str(INTERIM / "features_train.npz"),
            "--out", str(filtered), "--filters", "blosum", "score_floor"],
           f"filter [{tag}]")
    publish(filtered)

    # The filtered set is a subset of the unfiltered one, so ESM2 runs once per arm and
    # the filtered features are selected from the result on the laptop afterwards.
    # Featurisation is the expensive step -- 102 minutes for a fivefold arm -- so it is
    # the one that most needs checking against the generated set rather than merely
    # existing: a truncated feature file would otherwise be silently trained on.
    if not reusable(feats, expect=expected):
        sh(["models/esm_features.py",
            "--variants", str(syn), "--out", str(feats),
            "--model", MODEL, "--batch-size", "8", "--max-len", MAX_LEN],
           f"featurise [{tag}]")
    publish(feats)


def link_mounted() -> None:
    """Point the code tree at the arms on the read-only mount.

    Symlinks rather than copies: two of these are 390 MB apiece and numpy reads a link
    exactly as it reads a file. Metric files are copied, because a later stage writes
    beside them.
    """
    linked = 0
    for pattern in ("features_syn_*.npz", "synthetic_*_filtered.parquet"):
        for src in sorted(IN.rglob(pattern)):
            if not src.is_file():
                continue
            dest = INTERIM / src.name
            if not dest.exists():
                dest.symlink_to(src)
                linked += 1
    tables = CODE / "results" / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    copied = 0
    for src in sorted(IN.rglob("metrics_*.csv")):
        if src.is_file():
            (tables / src.name).write_bytes(src.read_bytes())
            copied += 1
    print(f"linked {linked} arms, copied {copied} metric files", flush=True)


def derive_filtered() -> list[str]:
    """Build each arm's filtered feature file from its unfiltered one. Returns arm tags."""
    arms = []
    for feats in sorted(INTERIM.glob("features_syn_*.npz")):
        if feats.stem.endswith("_filtered"):
            continue
        base = feats.stem.replace("features_syn_", "")
        arms.append(f"{SCALE}_{base}_unfiltered={feats}")
        keep = INTERIM / f"synthetic_{base}_filtered.parquet"
        if keep.exists():
            sub = INTERIM / f"features_syn_{base}_filtered.npz"
            if not sub.exists():
                sh(["scripts/subset_features.py", "--features", str(feats),
                    "--keep", str(keep), "--out", str(sub)], f"subset [{base}]")
            arms.append(f"{SCALE}_{base}_filtered={sub}")
    return arms


# --------------------------------- uncertainty on the arms the training stage produced
def stats() -> None:
    """Paired tests and bootstrap intervals, plus the generation-draw spread.

    Separate from train_arms because that stage takes hours and this one takes minutes:
    an effect that needs a significance test should not require refitting every arm to
    get one.
    """
    link_mounted()
    tables = CODE / "results" / "tables"

    # Cheapest first, and published the moment it lands. significance.py refits every gene
    # once per arm per seed; train_arms took 8.4 hours for thirteen arms, so thirteen arms
    # at five seeds would be roughly forty hours against a twelve-hour cap. A kernel killed
    # at the cap saves nothing, so the seconds-long job must not be queued behind it.
    draws = [t for t in (f"{SCALE}_neighbour_1x_unfiltered",
                         f"{SCALE}_neighbour_1x_seed1_unfiltered",
                         f"{SCALE}_neighbour_1x_seed2_unfiltered",
                         f"{SCALE}_neighbour_1x_seed3_unfiltered")
             if (tables / f"metrics_{t}.csv").exists()]
    if len(draws) >= 2 and (tables / f"metrics_{SCALE}_baseline.csv").exists():
        sh(["scripts/generation_variance.py",
            "--baseline", f"{SCALE}_baseline", "--arms", *draws,
            "--model", MODEL_LABEL, "--claimed", "0.0248",
            "--tag", "generation_variance_150m"],
           "spread across generation draws")
    else:
        print(f"only {len(draws)} draw metric file(s) mounted; skipping the spread",
              flush=True)
    for name in ("generation_variance_150m.csv", "generation_variance_150m.md"):
        publish(tables / name)

    # Only the arms that have no test behind them. The 1x arms were tested in an earlier
    # kernel and the seed replicates are answered by the spread above, so re-testing them
    # would buy nothing and cost the budget this has to fit inside.
    arms = [a for a in derive_filtered() if "_5x_" in a]
    if not arms:
        raise SystemExit("no 5x arms on the mount; nothing left to test")
    print(f"testing {len(arms)} untested arms: {[a.split('=')[0] for a in arms]}",
          flush=True)

    # Three seeds rather than five. Three still gives a spread, and five would put the
    # run over the cap on its own.
    sh(["scripts/significance.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--arms", *arms, "--seeds", "3", "--tag", "significance_150m_5x"],
       "significance over the untested 5x arms")

    for path in sorted(tables.glob("*")):
        if path.is_file() and path.suffix in (".csv", ".md", ".json"):
            publish(path)


# --------------------------- do the conclusions depend on when the labels were assigned?
def temporal() -> None:
    """Re-evaluate the main comparisons on recent versus older ClinVar classifications.

    The study is measured on one benchmark assembled at one moment, and the obvious
    objection is that it describes that snapshot rather than the problem. ClinVar records
    when each classification was last evaluated, so the held-out set can be cut at a date
    and the comparisons rerun on each side without retraining anything.

    ``variant_summary.txt.gz`` is 422 MB and is fetched here rather than uploaded, since
    shipping it with every dataset version would cost more transfer than the entire
    feature set. The consequence is that the file is whichever ClinVar publishes on the
    day the kernel runs, so the dates may differ slightly from the snapshot the rest of
    the study used; the run prints the size it fetched so the difference is at least
    recorded.
    """
    link_mounted()
    raw = CODE / "data" / "raw" / "clinvar"
    raw.mkdir(parents=True, exist_ok=True)
    summary = raw / "variant_summary.txt.gz"
    if not summary.exists():
        url = ("https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/"
               "variant_summary.txt.gz")
        print(f"fetching {url}", flush=True)
        subprocess.run(["curl", "-sSL", "-o", str(summary), url], check=True)
    print(f"variant_summary.txt.gz is {summary.stat().st_size / 1e6:.0f} MB", flush=True)

    for name in ("clinvar_overlap.parquet",):
        hits = [q for q in IN.rglob(name) if q.is_file()]
        if not hits:
            raise SystemExit(f"{name} is not mounted; stage it with the dataset")
        (DATA / name).write_bytes(hits[0].read_bytes())

    arms = [a for a in derive_filtered() if "5x_unfiltered" in a or "1x_unfiltered" in a]
    sh(["scripts/temporal_sensitivity.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--arms", *arms, "--model", MODEL_LABEL, "--tag", "temporal_sensitivity"],
       "recent versus older classifications")
    tables = CODE / "results" / "tables"
    for name in ("temporal_sensitivity.csv", "temporal_sensitivity.md"):
        publish(tables / name)


# ------------------------------- does the fivefold threshold result survive redrawing?
def ratio_replicates() -> None:
    """Three further draws of the threshold policy at fivefold, end to end.

    This is the experiment the manuscript names as its own falsification route. The
    +0.0398 result rests on one draw and reaches only nominal significance, because it is
    one of twelve tests in its table; replicating it makes it a single pre-specified
    hypothesis, which needs no multiplicity correction, and shows directly whether its
    sign is stable under resampling of the generator.

    Generation, training and the spread all happen here rather than across three kernels,
    because each round trip costs a 1.2 GB upload to move feature files that already
    exist on the machine that made them. Budget at roughly nine hours against a twelve
    hour cap: 2 hours per draw, then one fit per arm. Every artefact publishes as it
    lands, so a kernel killed late still returns the draws it finished.
    """
    link_mounted()
    tables = CODE / "results" / "tables"

    for seed in (1, 2, 3):
        generate(f"threshold_5x_seed{seed}", "threshold", 5, seed)

    # Seed 0 is the arm already reported; it is on the mount from the previous upload and
    # is the draw the other three are being compared against.
    draws = ["threshold_5x"] + [f"threshold_5x_seed{s}" for s in (1, 2, 3)]

    if not (tables / f"metrics_{SCALE}_baseline.csv").exists():
        sh(["models/train_eval.py",
            "--train", str(INTERIM / "features_train.npz"),
            "--test", str(INTERIM / "features_test.npz"),
            "--tag", f"{SCALE}_baseline"],
           "baseline (real data only)")
    publish(tables / f"metrics_{SCALE}_baseline.csv")

    trained: list[tuple[str, Path]] = []
    for tag in draws:
        feats = INTERIM / f"features_syn_{tag}.npz"
        if not feats.exists():
            print(f"  {feats.name} missing; skipping {tag}", flush=True)
            continue
        name = f"{SCALE}_{tag}_unfiltered"
        # A metric file carried in from a previous session means this arm is already
        # fitted. Fitting is cheaper than featurising but not free -- roughly 39 minutes
        # per arm -- so it is worth not repeating either.
        if not (tables / f"metrics_{name}.csv").exists():
            sh(["models/train_eval.py",
                "--train", str(INTERIM / "features_train.npz"),
                "--test", str(INTERIM / "features_test.npz"),
                "--augment", str(feats), "--tag", name],
               f"train [{name}]")
        else:
            print(f"  reusing metrics_{name}.csv", flush=True)
        publish(tables / f"metrics_{name}.csv")
        trained.append((name, feats))

    if len(trained) >= 2:
        sh(["scripts/generation_variance.py",
            "--baseline", f"{SCALE}_baseline", "--arms", *[n for n, _ in trained],
            "--model", MODEL_LABEL, "--claimed", "0.0398",
            "--tag", "generation_variance_threshold_5x"],
           "spread across threshold fivefold draws")
        for name in ("generation_variance_threshold_5x.csv",
                     "generation_variance_threshold_5x.md"):
            publish(tables / name)

        # The paired test, now on a single pre-specified hypothesis rather than one of
        # twelve, and across every draw rather than the first one.
        arms = [f"{n}={f}" for n, f in trained]
        sh(["scripts/significance.py",
            "--train", str(INTERIM / "features_train.npz"),
            "--test", str(INTERIM / "features_test.npz"),
            "--arms", *arms, "--seeds", "1",
            "--tag", "significance_threshold_5x_draws"],
           "paired tests for every fivefold draw")
        for name in ("significance_threshold_5x_draws.csv",
                     "significance_threshold_5x_draws.md"):
            publish(tables / name)
    else:
        print(f"only {len(trained)} draw(s) trained; no spread computed", flush=True)


def ratio20_redraw(seed: int) -> None:
    """One further draw of the threshold policy at twentyfold.

    The twentyfold threshold arms are the only results in the study that survive
    correction, and they rest on one draw each. One draw is roughly 7.7 hours of
    generation and featurisation, so three do not fit a twelve-hour session; each draw is
    its own stage and its own kernel, and they run side by side. Training and the paired
    tests run afterwards on the laptop, which holds every other arm already.
    """
    link_mounted()
    generate(f"threshold_20x_seed{seed}", "threshold", 20, seed)


def ratio20() -> None:
    """The twentyfold arm, which is the third point C4's prediction was registered on.

    C4 predicts AUROC against synthetic-to-real ratio is non-monotone, and is falsified
    if the curve is monotone across the whole sweep. Two points cannot be non-monotone,
    so the claim was untestable until this arm existed.

    Threshold runs first. It is the policy whose curve the claim turns on -- the
    neighbour policy is inert at both ratios already measured -- so a run cut short by
    the session limit or the weekly quota still answers the question for the policy that
    moves. At roughly 7.7 hours per policy this will not fit in one session; it is not
    meant to. Each step publishes as it lands and skips itself on the next run.
    """
    link_mounted()
    for policy in ("threshold", "neighbour"):
        generate(f"{policy}_20x", policy, 20, 0)


def ratio_curve() -> None:
    """Paired tests across the whole 1x/5x/20x sweep, which is what C4 reads.

    Separate from stats() because that stage tests one ratio against the baseline. The
    claim here is about the shape traced by three ratios, so every arm in the sweep has
    to appear in one table under one baseline and one test.
    """
    link_mounted()
    # Seeded replicates are redraws of a ratio already on the curve, not points on it.
    arms = [a for a in derive_filtered()
            if any(f"_{r}x_" in a for r in (1, 5, 20)) and "_seed" not in a]

    # A missing ratio is the one failure that would not look like one: significance.py
    # would happily test whatever arms it was handed and write a table named for a curve
    # that has a hole in it. C4 is a claim about shape, and two points have no shape, so
    # refuse rather than publish something a later reader would take for the sweep.
    found = {r for r in (1, 5, 20) if any(f"_{r}x_" in a for a in arms)}
    if found != {1, 5, 20}:
        raise SystemExit(
            f"ratio sweep is incomplete: have {sorted(found) or 'nothing'}, need [1, 5, 20]. "
            "The 1x and 5x features reach a kernel only through STAGE_SYN=1; relaunch with "
            "it set. Refusing to publish a curve with a point missing.")
    print(f"tracing the curve over {len(arms)} arms", flush=True)
    sh(["scripts/significance.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--arms", *arms, "--seeds", "3", "--tag", "significance_150m_ratio_curve"],
       "paired tests across the ratio sweep")
    for name in ("significance_150m_ratio_curve.csv",
                 "significance_150m_ratio_curve.md"):
        publish(CODE / "results" / "tables" / name)


def arms_significance() -> None:
    """Paired tests over every arm on the mount, whatever ratios those happen to be.

    stats() tests the fivefold arms under a tag naming the 150M encoder, which is right
    for the run it was written for and wrong for any other. This one derives both the
    arm list and the tag from what is actually mounted, so a second encoder scale can be
    tested without editing a filter or overwriting another scale's table.
    """
    link_mounted()
    arms = derive_filtered()
    if not arms:
        raise SystemExit("no synthetic arms on the mount; relaunch with STAGE_SYN=1")
    print(f"testing {len(arms)} arms at {SCALE}", flush=True)
    tag = f"significance_{SCALE}_arms"
    sh(["scripts/significance.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--arms", *arms, "--seeds", "3", "--tag", tag],
       f"paired tests over every mounted arm at {SCALE}")
    for name in (f"{tag}.csv", f"{tag}.md"):
        publish(CODE / "results" / "tables" / name)


# --------------------- train whatever arms are mounted (runs last; see the call at the end)
def train_arms() -> None:
    """Fit and score every synthetic arm whose features are on the mount.

    Fitting a logistic regression on features that already exist costs seconds, so this
    would ordinarily run on the laptop. It runs here because the project's rule is that no
    stage executes locally, and because keeping training beside generation means an arm is
    never scored against a feature file from a different run.

    The stage is deliberately generic: it discovers arms rather than naming them, so the
    same code trains the generation-seed replicates and the 5x ratio sweep without being
    edited between kernels.
    """
    link_mounted()
    syn = sorted(INTERIM.glob("features_syn_*.npz"))
    syn = [p for p in syn if not p.stem.endswith("_filtered")]
    if not syn:
        mounted = sorted(str(q) for q in IN.rglob("*.npz"))
        raise SystemExit("no synthetic arms reached " + str(INTERIM) +
                         ". /kaggle/input holds:\n  " + "\n  ".join(mounted or ["(no npz)"]))
    print(f"found {len(syn)} synthetic arms: {[p.stem for p in syn]}", flush=True)

    sh(["models/train_eval.py",
        "--train", str(INTERIM / "features_train.npz"),
        "--test", str(INTERIM / "features_test.npz"),
        "--tag", f"{SCALE}_baseline"],
       "baseline (real data only)")

    arms: list[str] = []
    for feats in syn:
        base = feats.stem.replace("features_syn_", "")
        # The filtered arm is a row subset of the unfiltered one, so it is derived rather
        # than refeaturised. Its parquet may not have travelled; if it has not, the arm is
        # skipped rather than silently trained on the wrong rows.
        keep = INTERIM / f"synthetic_{base}_filtered.parquet"
        pairs = [(f"{SCALE}_{base}_unfiltered", feats)]
        if keep.exists():
            sub = INTERIM / f"features_syn_{base}_filtered.npz"
            sh(["scripts/subset_features.py", "--features", str(feats),
                "--keep", str(keep), "--out", str(sub)], f"subset [{base}]")
            pairs.append((f"{SCALE}_{base}_filtered", sub))
        else:
            print(f"  no filtered parquet for {base}; unfiltered arm only", flush=True)

        for tag, path in pairs:
            if (CODE / "results" / "tables" / f"metrics_{tag}.csv").exists():
                print(f"  reusing metrics_{tag}.csv", flush=True)
            else:
                sh(["models/train_eval.py",
                    "--train", str(INTERIM / "features_train.npz"),
                    "--test", str(INTERIM / "features_test.npz"),
                    "--augment", str(path), "--tag", tag],
                   f"train [{tag}]")
            arms.append(tag)

    sh(["scripts/compare_arms.py", "--baseline", f"{SCALE}_baseline",
        "--arms", *arms, "--out", f"arm_comparison_{SCALE}_full"],
       "compare every arm against the baseline")

    # The generation-seed replicates, if they travelled, answer the question none of the
    # tables above can: how much of any of this is the draw rather than the method.
    seeds = [a for a in arms
             if "_seed" in a and a.endswith("_unfiltered")]
    if f"{SCALE}_neighbour_1x_unfiltered" in arms:
        seeds.insert(0, f"{SCALE}_neighbour_1x_unfiltered")
    if len(seeds) >= 2:
        sh(["scripts/generation_variance.py",
            "--baseline", f"{SCALE}_baseline", "--arms", *seeds,
            "--model", MODEL_LABEL, "--claimed", "0.0248",
            "--tag", "generation_variance_150m"],
           "spread across generation draws")
    else:
        print(f"only {len(seeds)} seed replicate(s) mounted; skipping the spread", flush=True)

    tables = CODE / "results" / "tables"
    for path in sorted(tables.glob("*")):
        if path.is_file() and path.suffix in (".csv", ".md", ".json"):
            publish(path)


def preflight() -> None:
    """Check every selected stage's inputs before any of them runs.

    v11 died seven minutes in because `temporal` wanted clinvar_overlap.parquet and the
    launcher only stages that under STAGE_SYN=1. It was first in the order, so it took
    the fifteen-hour `ratio20` down with it before that stage had generated a single
    variant. The cost of a missing input should be seconds at the start, not a dead run,
    and a run should report everything it is missing at once rather than one file per
    launch.
    """
    link_mounted()
    missing: list[str] = []

    if stage("temporal") and not any(q.is_file() for q in IN.rglob("clinvar_overlap.parquet")):
        missing.append(
            "temporal needs clinvar_overlap.parquet on the mount "
            "(the launcher stages it; check it reached the dataset version)")

    # Stages that read arms generated by an earlier kernel. Those travel only through
    # STAGE_SYN=1, and their absence is silent: derive_filtered() returns a short list
    # and the stage tests whatever it was handed.
    wanted = {"temporal": (1, 5), "ratio_curve": (1, 5, 20), "stats": (5,)}
    for name, ratios in wanted.items():
        if not stage(name):
            continue
        have = {r for r in ratios
                if any(f"_{r}x_" in a and "_seed" not in a for a in derive_filtered())}
        # ratio20 generates the 20x arms in this same run, so they need not be mounted.
        if stage("ratio20"):
            have.add(20)
        if set(ratios) - have:
            missing.append(
                f"{name} needs {sorted(ratios)}x arms, has {sorted(have) or 'none'}; "
                "relaunch with STAGE_SYN=1 to mount them")

    if missing:
        raise SystemExit("preflight failed:\n  " + "\n  ".join(missing))
    print("preflight: every selected stage has its inputs", flush=True)


preflight()


# ------------------------------------------------------- 2. how much does the draw vary?
if stage("seeds"):
    # Seed 0 is the arm already in the manuscript, so the replicates start at 1. Only the
    # neighbour policy is replicated: the question is the spread of a single policy's
    # sampling, and doubling it across policies would double the cost for no extra answer.
    for seed in (1, 2, 3):
        generate(f"neighbour_1x_seed{seed}", "neighbour", 1, seed)

# ----------------------------------------------------------- 3. does more synthetic help?
if stage("ratio"):
    for policy in ("neighbour", "threshold"):
        generate(f"{policy}_5x", policy, 5, 0)

# Training runs last whatever else is selected: an arm must exist before it can be fitted,
# and in a kernel that both generates and trains, ordering it any other way would score the
# previous kernel's arms and call them this one's.
_FAILED: list[tuple[str, str]] = []


def run_stage(name: str, fn) -> None:
    """Run one stage; record a failure instead of taking the rest of the kernel with it.

    Twice now a stage that takes minutes has killed one that takes hours, because a bare
    exception at the top level ends the process: v11 lost the twentyfold generation to a
    missing input file, and v13 lost the ratio curve to a dtype mismatch in an unrelated
    temporal join. The stages in this file are independent -- each reads from the mount
    and publishes its own tables -- so one failing is not a reason to discard the others.

    A failure is still a failure: ALL DONE is withheld and the exit code is non-zero, so
    a partial run cannot be mistaken for a complete one.
    """
    if not stage(name):
        return
    try:
        fn()
    except BaseException as exc:          # SystemExit included: a guard is not a success
        _FAILED.append((name, f"{type(exc).__name__}: {exc}"))
        traceback.print_exc()
        print(f"\n!! stage {name} failed; continuing with the rest", flush=True)


run_stage("ratio_replicates", ratio_replicates)
run_stage("temporal", temporal)

# Generation before training: an arm must exist before it can be fitted, and in a kernel
# that does both, any other order would score the previous kernel's arms as this one's.
run_stage("ratio20", ratio20)
for _seed in (1, 2, 3):
    run_stage(f"ratio20_seed{_seed}", lambda s=_seed: ratio20_redraw(s))
run_stage("train_arms", train_arms)
run_stage("stats", stats)

# Reads the whole sweep, so it runs after anything that could add an arm to it.
run_stage("ratio_curve", ratio_curve)
run_stage("arms_significance", arms_significance)

if _FAILED:
    print(f"\n{len(_FAILED)} stage(s) failed:", flush=True)
    for name, why in _FAILED:
        print(f"  {name}: {why}", flush=True)
    for path in sorted(OUT.glob("*")):
        if path.is_file():
            print(f"  {path.name} ({path.stat().st_size / 1e6:.1f} MB)", flush=True)
    raise SystemExit(1)

print("\nALL DONE", flush=True)
for path in sorted(OUT.glob("*")):
    if path.is_file():
        print(f"  {path.name} ({path.stat().st_size / 1e6:.1f} MB)", flush=True)
