#!/usr/bin/env python3
"""Package the IEEE build for Overleaf: build/label-not-the-sequence-overleaf.zip and a
single-file .tex, then compile the package on its own to prove it is self-contained.
Run after build_ieee.sh."""
import os, re, shutil, subprocess, tempfile, zipfile
R = os.path.dirname(os.path.abspath(__file__)); os.chdir(R)
O = os.path.join(tempfile.gettempdir(), 'ol_pkg')
shutil.rmtree(O, ignore_errors=True); os.makedirs(O + '/figures')
fix = lambda s: s.replace('sections_ieee/', 'sections/')
main = open('main_ieee_journal.tex', encoding='utf-8').read(); main = main[main.index('\\documentclass'):]
main = '% IEEE Transactions format (IEEEtran, journal mode). Compile with pdfLaTeX + BibTeX.\n' + fix(main)
main = main.replace('\\graphicspath{{figures/}{../../code/results/figures/}}', '\\graphicspath{{figures/}}')
open(O + '/main.tex', 'w', encoding='utf-8').write(main)
todo = re.findall(r'\\input\{(sections/[^}]+)\}', main); done = set()
while todo:
    f = todo.pop()
    if f in done: continue
    done.add(f); s = fix(open(f.replace('sections/', 'sections_ieee/', 1) + '.tex', encoding='utf-8').read())
    os.makedirs(os.path.dirname(O + '/' + f), exist_ok=True); open(O + '/' + f + '.tex', 'w', encoding='utf-8').write(s)
    todo += re.findall(r'\\input\{(sections/[^}]+)\}', s)
figs = set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}', ''.join(open(O + '/' + f + '.tex').read() for f in done)))
for g in figs: shutil.copy(f'../../code/results/figures/{g}.pdf', O + '/figures/')
for f in ['references_ieee.bib', 'ieee_ctl.bib', 'supp_ieee_tables.tex']: shutil.copy(f, O)
kp = lambda n: subprocess.run(['kpsewhich', n], capture_output=True, text=True).stdout.strip()
for n in ['IEEEtran.cls', 'IEEEtran.bst']: shutil.copy(kp(n), O)
def flat(path):
    return re.sub(r'\\input\{([^}]+)\}', lambda m: flat(O + '/' + m.group(1) + '.tex'), open(path, encoding='utf-8').read())
open('build/label-not-the-sequence-ieee-single-file.tex', 'w', encoding='utf-8').write(flat(O + '/main.tex'))
T = os.path.join(tempfile.gettempdir(), 'ol_test'); shutil.rmtree(T, ignore_errors=True); shutil.copytree(O, T)
env = dict(os.environ, TEXINPUTS='.:', BSTINPUTS='.:', BIBINPUTS='.:')
for c in (['pdflatex', '-interaction=nonstopmode', 'main'], ['bibtex', 'main'],
          ['pdflatex', '-interaction=nonstopmode', 'main'], ['pdflatex', '-interaction=nonstopmode', 'main']):
    subprocess.run(c, cwd=T, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
log = open(T + '/main.log', errors='replace').read()
print('package compiles alone:', re.search(r'Output written on .*?\((\d+ pages)', log, re.S).group(1),
      '| errors', len(re.findall(r'^! ', log, re.M)), '| warnings', log.count('Warning'),
      '| overfull', log.count('Overfull \\hbox'))
z = os.path.join(tempfile.gettempdir(), 'label-not-the-sequence-overleaf.zip')
with zipfile.ZipFile(z, 'w', zipfile.ZIP_DEFLATED) as zf:
    for d, _, fs in os.walk(O):
        for f in sorted(fs): zf.write(os.path.join(d, f), os.path.relpath(os.path.join(d, f), O))
shutil.copyfile(z, 'build/label-not-the-sequence-overleaf.zip')
