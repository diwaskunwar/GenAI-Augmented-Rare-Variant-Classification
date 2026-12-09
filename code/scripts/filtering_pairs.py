"""Count what plausibility filtering does to each arm, across every scale and ratio.

C3 predicted that filtering would turn a harmful arm into a helpful one somewhere. The
test is a census rather than a single comparison: every arm that was run both filtered
and unfiltered, at every encoder scale, ratio, policy and tier, is one pair, scored by
the paired per-gene change against the shared baseline. This script reads those pairs
from the significance tables and counts them, so the numbers quoted for C3 come from a
file rather than from reading a table by eye.

Outputs (results/tables/):
    filtering_pairs.csv -- one row per pair
    filtering_pairs.md  -- the counts
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

# One table per scale, each holding every arm run at that scale.
SOURCES = {
    "ESM2-8M": "significance.csv",
    "ESM2-150M": "significance_150m_ratio_curve.csv",
    "ESM2-650M": "significance_esm650m_all_arms.csv",
}
FACET = re.compile(r"(neighbour|threshold)_(\d+)x_(filtered|unfiltered)$")


def pairs() -> pd.DataFrame:
    rows = []
    for scale, name in SOURCES.items():
        df = pd.read_csv(TABLES / name)
        df = df[df["arm"] != "baseline"]
        for (arm, tier), r in df.set_index(["arm", "tier"]).iterrows():
            m = FACET.search(arm)
            if not m or m.group(3) != "unfiltered":
                continue
            twin = arm[: m.start(3)] + "filtered"
            if (twin, tier) not in df.set_index(["arm", "tier"]).index:
                continue
            f = df[(df["arm"] == twin) & (df["tier"] == tier)].iloc[0]
            rows.append({"scale": scale, "policy": m.group(1), "ratio": int(m.group(2)),
                         "tier": tier, "unfiltered": r["paired_delta"],
                         "filtered": f["paired_delta"]})
    return pd.DataFrame(rows)


def main() -> None:
    t = pairs()
    helped = t["unfiltered"] > 0
    hurt = t["unfiltered"] < 0
    counts = {
        "pairs": len(t),
        "augmentation helped": int(helped.sum()),
        "augmentation hurt": int(hurt.sum()),
        "helped, filtering reduced the benefit": int((helped & (t["filtered"] < t["unfiltered"])).sum()),
        "helped, filtering turned it negative": int((helped & (t["filtered"] < 0)).sum()),
        "hurt, filtering made it positive": int((hurt & (t["filtered"] > 0)).sum()),
        "hurt, filtering made it worse": int((hurt & (t["filtered"] < t["unfiltered"])).sum()),
    }
    t.to_csv(TABLES / "filtering_pairs.csv", index=False)
    by_scale = t.groupby("scale").size().to_dict()
    lines = ["# What filtering does to each arm", "",
             "One pair per arm run both filtered and unfiltered, at each encoder scale, "
             "ratio, policy and tier, scored by the paired per-gene change against the "
             "shared baseline. Pairs per scale: "
             + ", ".join(f"{k} {v}" for k, v in by_scale.items()) + ".", "",
             "| count | value |", "|---|---:|"]
    lines += [f"| {k} | {v} |" for k, v in counts.items()]
    (TABLES / "filtering_pairs.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
