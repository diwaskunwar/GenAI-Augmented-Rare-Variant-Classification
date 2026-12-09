#!/usr/bin/env python3
"""Check the manuscript against the submission requirements before it is sent.

A FAIL is a rule from a journal's own guidance -- the 350-word abstract, the Declarations
subheadings, the section order, resolvable citations and cross-references. A warn is a
convention worth knowing about. The distinction matters: a norm is not a reason to cut
content that earns its place, and this script was briefly used to argue for exactly that.

Every rule here was taken from a journal's own guidance, not from habit: the 350-word
abstract ceiling and the Declarations subheadings are Springer/BMC requirements, the
structured abstract headings and section order are the BMC research-article shape, and
the AI-disclosure rule is OUP's. A failure here is a desk-reject risk, not a style note.

    python3 paper/validate.py
"""
from __future__ import annotations

import glob
import re
import sys
from pathlib import Path

RAW = Path(__file__).resolve().parent / "raw"
ok, bad, warn = [], [], []

def strip(tex: str) -> str:
    tex = re.sub(r"(?m)^\s*%.*$", "", tex)
    tex = re.sub(r"\\[a-zA-Z]+\*?(\[[^\]]*\])?(\{[^{}]*\})?", " ", tex)
    return re.sub(r"[{}$\\%]", " ", tex)

def words(tex: str) -> int:
    return len([w for w in strip(tex).split() if any(c.isalnum() for c in w)])

main = (RAW / "main.tex").read_text()

# --- abstract -------------------------------------------------------------------
m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", main, re.S)
if not m:
    bad.append("no abstract found")
else:
    n = words(m.group(1))
    (ok if n <= 350 else bad).append(f"abstract {n} words (limit 350)")
    for head in ("Background", "Results", "Conclusions"):
        (ok if head in m.group(1) else bad).append(f"abstract has {head}")

# --- keywords -------------------------------------------------------------------
k = re.search(r"Keywords:(.*?)\\vspace", main, re.S)
nk = len(k.group(1).split(r"$\cdot$")) if k else 0
(ok if 3 <= nk <= 10 else bad).append(f"{nk} keywords (3-10)")

# --- section order --------------------------------------------------------------
# The annexure is supplementary material in its own file (sub_annexure.tex), so the
# manuscript stops at the declarations and the annexure must be found there instead.
want = ["01_background", "02_methods", "03_results", "04_discussion",
        "05_conclusions", "06_abbreviations", "07_declarations"]
got = re.findall(r"\\input\{sections/(\w+)\}", main)
annex = (RAW / "sub_annexure.tex").read_text()
(ok if "\\input{sections/08_annexure}" in annex else bad).append(
    "annexure is built as its own supplementary file")
(ok if got == want else bad).append(f"section order {'correct' if got == want else got}")

# --- declarations ---------------------------------------------------------------
dec = (RAW / "sections/07_declarations.tex").read_text()
for need in ("Ethics approval", "Consent for publication", "Availability of data",
             "Competing interests", "Funding", "Authors' contributions",
             "Acknowledgements"):
    (ok if need in dec else bad).append(f"declaration: {need}")

# --- citations resolve ----------------------------------------------------------
keys = set(re.findall(r"(?m)^@\w+\{([^,]+),", (RAW / "references.bib").read_text()))
cited: set[str] = set()
for f in [*glob.glob(str(RAW / "sections/*.tex")), str(RAW / "main.tex")]:
    for grp in re.findall(r"cite[a-z]*\{([^}]*)\}", Path(f).read_text()):
        cited.update(x.strip() for x in grp.split(","))
(ok if not (cited - keys) else bad).append(f"citations missing from bib: {sorted(cited - keys) or 'none'}")
(ok if not (keys - cited) else warn).append(f"references never cited: {sorted(keys - cited) or 'none'}")
(ok if len(keys) >= 40 else warn).append(f"{len(keys)} references (Q1 norm 50-80)")

# --- cross-references resolve ---------------------------------------------------
labels, refs = set(), set()
for f in [*glob.glob(str(RAW / "sections/**/*.tex"), recursive=True), str(RAW / "main.tex")]:
    t = Path(f).read_text()
    labels |= set(re.findall(r"\\label\{([^}]*)\}", t))
    refs |= set(re.findall(r"\\ref\{([^}]*)\}", t))
(ok if not (refs - labels) else bad).append(f"dangling cross-references: {sorted(refs - labels) or 'none'}")

# --- placeholders ---------------------------------------------------------------
holes = []
for f in glob.glob(str(RAW / "*.tex")) + glob.glob(str(RAW / "sections/*.tex")):
    for i, line in enumerate(Path(f).read_text().splitlines(), 1):
        if line.lstrip().startswith("%"):
            continue
        if re.search(r"\[Journal name\]|\bTODO\b|XXXX|\\todo", line):
            holes.append(f"{Path(f).name}:{i}")
(ok if not holes else bad).append(f"visible placeholders: {holes or 'none'}")

# --- section lengths ------------------------------------------------------------
limits = {"01_background": (800, 1400), "02_methods": (1200, 2600),
          "03_results": (1500, 3600), "04_discussion": (1200, 2500),
          "05_conclusions": (200, 450)}
total = 0
for name, (lo, hi) in limits.items():
    n = words((RAW / f"sections/{name}.tex").read_text())
    total += n
    (ok if lo <= n <= hi else warn).append(f"{name} {n} words (target {lo}-{hi})")
# Springer Nature state that most of their journals "do not have restraints on the size
# of manuscripts unless otherwise required and specified in the Submission Guidelines",
# so this is a norm to be aware of, not a rule to cut good content for. Flagged only
# once it is far enough above the usual range to be worth a deliberate decision.
if total > 12000:
    warn.append(f"main text {total} words: long even by the standards of a methods-heavy paper")
else:
    ok.append(f"main text {total} words (typical range 5000-8000; no hard limit at Springer)")

# --- figures and tables ---------------------------------------------------------
body = "".join(Path(f).read_text() for f in glob.glob(str(RAW / "sections/0[1-5]*.tex")))
nfig = len(set(re.findall(r"\\label\{(fig:[^}]*)\}", body)))
ntab = body.count(r"\input{sections/generated")
(ok if nfig >= 4 else warn).append(f"{nfig} figures in main text (Q1 norm 4-8)")
(ok if ntab <= 6 else warn).append(f"{ntab} table files in main text")

# --- the word count printed on the title page -----------------------------------
# A stated word count is a claim like any other, and it goes stale the moment a section
# is edited. Journals count body text and not figure legends, so this strips float
# environments, which the section-length checks above deliberately do not.
def body_words(tex: str) -> int:
    tex = re.sub(r"(?m)^\s*%.*$", "", tex)
    tex = re.sub(r"\\begin\{(figure|table|tabular)\*?\}.*?\\end\{\1\*?\}", " ", tex, flags=re.S)
    return words(tex)

counted = sum(body_words((RAW / f"sections/{n}.tex").read_text())
              for n in ("01_background", "02_methods", "03_results",
                        "04_discussion", "05_conclusions"))
tp = (RAW / "sub_titlepage.tex").read_text()
m = re.search(r"\\textbf\{Word count\.\}.*?([\d]{1,3}(?:\{,\}|,)?\d{3})", tp, re.S)
if not m:
    bad.append("title page states no word count")
else:
    stated = int(m.group(1).replace("{,}", "").replace(",", ""))
    off = abs(stated - counted) / counted
    msg = f"title page word count {stated:,} vs counted {counted:,}"
    (ok if off <= 0.02 else bad).append(msg + (" (within 2%)" if off <= 0.02 else " -- restate it"))

for line in ok:
    print(f"  pass  {line}")
for line in warn:
    print(f"  warn  {line}")
for line in bad:
    print(f"  FAIL  {line}")
print(f"\n{len(ok)} passed, {len(warn)} warnings, {len(bad)} failures")
sys.exit(1 if bad else 0)
