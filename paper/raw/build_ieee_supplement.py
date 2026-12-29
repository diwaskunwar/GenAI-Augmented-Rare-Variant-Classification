#!/usr/bin/env python3
"""Build the supplementary file for the IEEE submission:
    build/label-not-the-sequence-ieee-supplementary.pdf
= Supplementary Tables S1..Sn (moved out of the IEEE main text by make_ieee.py) followed by
the Annexure. The Annexure is the same source as the Springer one, recompiled so that its
references into the main text carry the IEEE numbering (Section III-D, Supplementary
Table S1, ...). Run after build_ieee.sh, which leaves the IEEE .aux in $TMPDIR/ieee_build."""
import os, re, shutil, subprocess, sys, tempfile
RAW = os.path.dirname(os.path.abspath(__file__)); os.chdir(RAW)
TMP = tempfile.gettempdir(); IEEE = os.path.join(TMP, 'ieee_build'); W = os.path.join(TMP, 'annex_ieee')
sys.path.insert(0, RAW)
from ieee_style import us_spelling
shutil.rmtree(W, ignore_errors=True); shutil.copytree('sections', W + '/sections')
shutil.copy(IEEE + '/main_ieee_journal.aux', W + '/ieeemain.aux')
# which main-text tables became supplementary tables, and their S-numbers
supp = open('supp_ieee_tables.tex', encoding='utf-8').read()
num = {l: i + 1 for i, l in enumerate(re.findall(r'\\label\{(tab:[^}]*)\}', supp))}
for d, _, fs in os.walk(W + '/sections'):
    for f in fs:
        p = os.path.join(d, f); s = open(p, encoding='utf-8').read()
        for l, n in num.items():
            s = s.replace('Table~\\ref{%s}' % l, 'Supplementary Table~S%d' % n).replace('\\ref{%s}' % l, 'S%d' % n)
            s = s.replace('Supplementary Table~S%d in the main text' % n, 'Supplementary Table~S%d' % n)
        open(p, 'w', encoding='utf-8').write(us_spelling(s))
tex = open('sub_annexure.tex', encoding='utf-8').read()
tex = tex.replace('\\externaldocument{.aux/main}', '\\externaldocument{ieeemain}')
tex = tex.replace('\\begin{document}', '\\graphicspath{{%s/}}\n\\begin{document}\n\\nolinenumbers'
                  % os.path.abspath('../../code/results/figures'), 1)
open(W + '/annexure_ieee.tex', 'w', encoding='utf-8').write(tex)
env = dict(os.environ, TEXINPUTS=f'{W}:{RAW}:', BIBINPUTS=f'{RAW}:', BSTINPUTS=f'{RAW}:')
for c in (['pdflatex', '-interaction=nonstopmode', 'annexure_ieee'], ['bibtex', 'annexure_ieee'],
          ['pdflatex', '-interaction=nonstopmode', 'annexure_ieee'], ['pdflatex', '-interaction=nonstopmode', 'annexure_ieee']):
    subprocess.run(c, cwd=W, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
log = open(W + '/annexure_ieee.log', errors='replace').read()
print('annexure:', re.search(r'Output written on .*?\((\d+ pages)', log, re.S).group(1),
      '| errors', len(re.findall(r'^! ', log, re.M)), '| undefined refs', len(re.findall(r'Reference .* undefined', log)),
      '| undefined cites', len(re.findall(r'Citation .* undefined', log)))
from pypdf import PdfWriter
w = PdfWriter()
for f in (IEEE + '/supp_ieee_tables.pdf', W + '/annexure_ieee.pdf'): w.append(f)
w.add_metadata({'/Title': 'Supplementary material: The Label, Not the Sequence', '/Author': 'Diwas Kunwar, Shashwot Rimal, Anil Bhusal'})
out = os.path.join(TMP, 'supp_merged.pdf'); w.write(out)
shutil.copyfile(out, 'build/label-not-the-sequence-ieee-supplementary.pdf')
print('supplementary file pages:', len(w.pages))
