#!/usr/bin/env python3
"""Derive the IEEE Transactions sources (sections_ieee/) from the canonical sections/.

Never edit sections_ieee/ by hand: edit sections/ and re-run
    bash build_ieee.sh
The canonical sources were written for a single-column manuscript; everything here is a
mechanical adaptation to IEEEtran's standard two-column journal layout:

  * figures span both columns at a common scale; tables span both only when LaTeX measures
    them as wider than one column (a probe compile, so the decision is exact);
  * table captions move above the table, as IEEE sets them;
  * the supporting tables named in SUPP_TABLES move to supp_ieee_tables.tex, and the text
    refers to them as Supplementary Table S1, S2, ... (the journal's page limit counts
    everything in the main file);
  * description lists and run-in paragraph headings are set unnumbered;
  * \\citet is expanded by hand, since IEEEtran.bst gives natbib no author names;
  * the Springer "Statements and Declarations" becomes IEEE back matter.
"""
import glob, os, re, shutil, subprocess, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
CLASS = '\\documentclass[journal]{IEEEtran}'
# tab:scale-trend repeats values printed on the bars of the encoder-scale figure; the other
# three are full listings whose key numbers the text already states.
SUPP_TABLES = ['tab:scale-trend', 'tab:scale-replication', 'tab:ratio20-draws', 'tab:external']
MAIN = ['01_background', '02_methods', '03_results', '04_discussion', '05_conclusions']
TABLE_FONT = '\\footnotesize\\setlength{\\tabcolsep}{4pt}'
FIG_SCALE = 0.80             # 9 pt figure type lands at about 7.2 pt
FIG_DIRS = ['figures', os.path.join('..', '..', 'code', 'results', 'figures')]
TITLE = ('The Label, Not the Sequence: Locating the Failure Mode of Generative Data '
         'Augmentation for Rare-Variant Classification')

# IEEE reference style abbreviates periodical titles (ISO 4 forms). Applied to a generated
# copy, references_ieee.bib; references.bib keeps the full titles for the Springer build.
ABBREV = {
    'The American Journal of Human Genetics': 'Am. J. Hum. Genet.',
    'Proceedings of the National Academy of Sciences': 'Proc. Natl. Acad. Sci. USA',
    'Nucleic Acids Research': 'Nucleic Acids Res.',
    'Journal of Machine Learning Research': 'J. Mach. Learn. Res.',
    'IEEE Transactions on Neural Networks and Learning Systems': 'IEEE Trans. Neural Netw. Learn. Syst.',
    'IEEE Transactions on Pattern Analysis and Machine Intelligence': 'IEEE Trans. Pattern Anal. Mach. Intell.',
    'Genome Biology': 'Genome Biol.', 'Genetics in Medicine': 'Genet. Med.',
    'npj Genomic Medicine': 'npj Genomic Med.', 'New England Journal of Medicine': 'N. Engl. J. Med.',
    'Nature Protocols': 'Nat. Protoc.', 'Nature Methods': 'Nat. Methods',
    'Nature Genetics': 'Nat. Genet.', 'Nature Communications': 'Nat. Commun.',
    'Nature Biotechnology': 'Nat. Biotechnol.', 'Molecular Systems Biology': 'Mol. Syst. Biol.',
    'Molecular Biology and Evolution': 'Mol. Biol. Evol.', 'Machine Learning': 'Mach. Learn.',
    'Journal of the Royal Statistical Society: Series B (Methodological)': 'J. R. Stat. Soc. Ser. B (Methodol.)',
    'Journal of the American Statistical Association': 'J. Am. Stat. Assoc.',
    'Journal of Big Data': 'J. Big Data', 'Journal of Artificial Intelligence Research': 'J. Artif. Intell. Res.',
    'Human Mutation': 'Hum. Mutat.', 'Clinical Immunology': 'Clin. Immunol.',
    'Cell Systems': 'Cell Syst.', 'Biometrics Bulletin': 'Biometrics Bull.',
}
BOOK_ABBREV = [
    ('Advances in Neural Information Processing Systems', 'Adv. Neural Inf. Process. Syst.'),
    ('Proceedings of the International Joint Conference on Neural Networks', 'Proc. Int. Joint Conf. Neural Netw.'),
    ('Proceedings of the 39th International Conference on Machine Learning', 'Proc. 39th Int. Conf. Mach. Learn.'),
    ('Proceedings of Machine Learning and Systems', 'Proc. Mach. Learn. Syst.'),
    ('NeurIPS 2022 Workshop on Learning Meaningful Representations of Life',
     'NeurIPS 2022 Workshop Learn. Meaningful Represent. Life'),
]

def ieee_bib():
    bib = open('references.bib', encoding='utf-8').read()
    seen = set()
    def jr(m):
        name = ' '.join(m.group(2).split()); seen.add(name)
        return m.group(1) + '{' + ABBREV.get(name, name) + '}'
    bib = re.sub(r'(journal\s*=\s*)\{([^{}]*)\}', jr, bib)
    def bk(m):
        name = ' '.join(m.group(2).split())
        for a, b in BOOK_ABBREV: name = name.replace(a, b)
        return m.group(1) + '{' + name + '}'
    bib = re.sub(r'(booktitle\s*=\s*)\{([^{}]*)\}', bk, bib)
    # IEEE reference style ends an entry with its DOI; IEEEtran.bst has no doi field, so it
    # goes in as a note, linked to the publisher's page through doi.org.
    def doi(m):
        d = m.group(2).strip()
        return ('note = {doi: \\href{https://doi.org/' + d + '}{\\nolinkurl{' + d + '}}}' + m.group(3))
    bib = re.sub(r'(doi\s*=\s*)\{([^{}]+)\}(,?)', doi, bib)
    open('references_ieee.bib', 'w', encoding='utf-8').write(
        '% GENERATED BY make_ieee.py FROM references.bib -- DO NOT EDIT\n' + bib)
    return sorted(n for n in seen if n not in ABBREV and ' ' in n)

def match_brace(s, i):
    d = 0
    while i < len(s):
        if s[i] == '\\': i += 2; continue
        if s[i] == '{': d += 1
        elif s[i] == '}':
            d -= 1
            if d == 0: return i + 1
        i += 1
    return -1

def native_width(name):
    for d in FIG_DIRS:
        f = os.path.join(d, name + '.pdf')
        if os.path.exists(f):
            m = re.search(rb'/MediaBox\s*\[\s*[\d.]+\s+[\d.]+\s+([\d.]+)\s+[\d.]+', open(f, 'rb').read())
            return float(m.group(1)) if m else None
    return None

def bib_authors():
    bib = open('references.bib', encoding='utf-8').read()
    out = {}
    for m in re.finditer(r'@\w+\s*\{\s*([^,]+),', bib):
        end = bib.find('\n}', m.end())
        a = re.search(r'author\s*=\s*\{(.*?)\},?\s*\n', bib[m.end():end], re.S)
        if not a: continue
        names = [n.strip() for n in re.split(r'\s+and\s+', a.group(1))]
        fam = [n.split(',')[0].strip() if ',' in n else n.split()[-1] for n in names]
        out[m.group(1).strip()] = (fam[0] if len(fam) == 1 else
                                   fam[0] + ' and ' + fam[1] if len(fam) == 2 else
                                   fam[0] + ' \\emph{et al.}')
    return out
AUTH = bib_authors()
TABULAR = re.compile(r'\\begin\{tabular\}.*?\\end\{tabular\}', re.S)
TABLE = re.compile(r'\\begin\{table\}(\[[^\]]*\])?(.*?)\\end\{table\}', re.S)

def measure(tabulars):
    """Column width, text width and each tabular's natural width (pt), from a probe compile."""
    geo = {'col': 252.0, 'text': 516.0}
    if not shutil.which('pdflatex'): return geo, {}
    body = ''.join('\\setbox0\\hbox{%s %s}\\typeout{TW:%d:\\the\\wd0}\n' % (TABLE_FONT, t, i)
                   for i, t in enumerate(tabulars))
    tex = (CLASS + '\\usepackage{booktabs,amsmath,amssymb,textcomp}\\usepackage[numbers]{natbib}'
           '\\begin{document}\\typeout{GEO:\\the\\columnwidth:\\the\\textwidth}\n' + body + '\\end{document}\n')
    d = tempfile.mkdtemp()
    open(os.path.join(d, 'probe.tex'), 'w', encoding='utf-8').write(tex)
    subprocess.run(['pdflatex', '-interaction=nonstopmode', 'probe.tex'], cwd=d,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try: log = open(os.path.join(d, 'probe.log'), encoding='utf-8', errors='replace').read()
    except OSError: return geo, {}
    g = re.search(r'GEO:([0-9.]+)pt:([0-9.]+)pt', log)
    if g: geo = {'col': float(g.group(1)), 'text': float(g.group(2))}
    return geo, {int(i): float(w) for i, w in re.findall(r'TW:(\d+):([0-9.]+)pt', log)}

def one_table(body, narrow):
    env, lim = ('table', '\\columnwidth') if narrow else ('table*', '\\textwidth')
    body = body.replace(r'\begin{tabular}', TABLE_FONT + '\n\\adjustbox{max width=' + lim + '}{%\n\\begin{tabular}')
    body = body.replace(r'\end{tabular}', '\\end{tabular}}')
    ci = body.find(r'\caption{'); ti = body.find(TABLE_FONT)
    if ci != -1 and ti != -1 and ci > ti:       # IEEE sets table captions above the table
        cend = match_brace(body, ci + len(r'\caption'))
        lm = re.match(r'\s*\\label\{[^}]*\}', body[cend:])
        if lm: cend += lm.end()
        body = body[:ti] + body[ci:cend] + '\n' + body[ti:ci] + body[cend:]
    return '\\begin{' + env + '}[!t]' + body + '\\end{' + env + '}'

def floats(s, geo, widths, counter, supp):
    def gfx(m):
        w = native_width(m.group(2))
        width = '\\textwidth' if w is None else '%.1fpt' % min(geo['text'], FIG_SCALE * w)
        return '\\includegraphics[width=' + width + ']{' + m.group(2) + '}'
    s = re.sub(r'\\begin\{figure\}(\[[^\]]*\])?', lambda m: r'\begin{figure*}[!t]', s)
    s = s.replace(r'\end{figure}', r'\end{figure*}')
    s = re.sub(r'\\includegraphics\[width=[0-9.]*\\(textwidth|linewidth)\]\{([^}]*)\}', gfx, s)
    out, pos = [], 0
    for m in TABLE.finditer(s):
        body = m.group(2)
        ws = []
        for _ in TABULAR.finditer(body):
            ws.append(widths.get(counter[0])); counter[0] += 1
        lab = re.search(r'\\label\{([^}]*)\}', body)
        out.append(s[pos:m.start()]); pos = m.end()
        if lab and lab.group(1) in SUPP_TABLES:
            supp[lab.group(1)] = one_table(body, False).replace('table*', 'table')
            continue                                     # moved out of the main text
        narrow = bool(ws) and all(w is not None and w <= geo['col'] for w in ws)
        out.append(one_table(body, narrow))
    out.append(s[pos:])
    return ''.join(out)

from ieee_style import apply_copyedits, copyedit_regex, us_spelling

SMALL = {'a', 'an', 'the', 'and', 'but', 'or', 'nor', 'for', 'of', 'on', 'in', 'to', 'at', 'by', 'as'}
def title_case(t):
    """IEEE sets subsection headings in title case; the canonical sources use sentence case."""
    words = t.split(' ')
    def cap(w, edge):
        if '\\' in w or '$' in w or any(c.isupper() for c in w[1:]): return w   # commands, acronyms
        if '-' in w: return '-'.join(cap(x, True) for x in w.split('-'))
        core = w.strip(',:;.?!()')
        if not edge and core.lower() in SMALL: return w
        i = next((k for k, c in enumerate(w) if c.isalpha()), None)
        return w if i is None else w[:i] + w[i].upper() + w[i + 1:]
    out = []
    for k, w in enumerate(words):
        edge = k == 0 or k == len(words) - 1 or out[-1].endswith(':')
        out.append(cap(w, edge))
    return ' '.join(out)

def prose(s):
    s = re.sub(r'\\(subsection|subsubsection)\{([^{}]*)\}',
               lambda m: '\\' + m.group(1) + '{' + title_case(' '.join(m.group(2).split())) + '}', s)
    s = s.replace(r'\begin{description}', '').replace(r'\end{description}', '')
    s = re.sub(r'[ \t]*\\item\[([^\]]*)\]', lambda m: '\\par\\smallskip\\noindent\\textbf{' + m.group(1) + '}', s)
    s = re.sub(r'\\paragraph\{([^}]*)\}\s*', lambda m: '\\par\\textit{' + m.group(1) + '}\\hspace{0.5em}', s)
    def citet(m):
        k = m.group(1).strip()
        return (AUTH[k] + '~\\citep{' + k + '}') if k in AUTH else m.group(0)
    s = re.sub(r'\\citet\{([^},]+)\}', citet, s)
    # IEEE opens the first section with a drop capital
    def first(m):
        w = m.group(2)
        return ('\\section{Introduction}' + m.group(1).strip() + '\n'
                '\\DropCap ' + w)
    s = re.sub(r'\\section\{Background\}\s*((?:\\label\{[^}]*\})?)\s*(\w+)', first, s, count=1)
    s = s.replace(r'\section{Conclusions}', r'\section{Conclusion}')
    s = re.sub(r'\bFigures~\\ref', lambda m: r'Figs.~\ref', s)
    s = re.sub(r'\bFigure~\\ref', lambda m: r'Fig.~\ref', s)
    return s

def declarations(s, n_supp):
    parts = re.split(r'\\paragraph\{([^}]*)\}', s)
    d = {parts[i].strip().rstrip('.'): re.sub(r'(?m)^%.*\n', '', parts[i + 1]).strip()
         for i in range(1, len(parts) - 1, 2)}
    g = lambda k: d.get(k, '')
    tabs = (' and Supplementary Tables~S1 to~S%d' % n_supp) if n_supp else ''
    return '\n\n'.join([
        '% GENERATED BY make_ieee.py FROM sections/07_declarations.tex -- DO NOT EDIT',
        '\\section*{Data, Code, and Supplementary Material}\n' + g('Availability of data and materials')
        + '\n\n' + g('Code availability') + ' The Annexure cited throughout this article '
        '(Annexure~A.1 to A.12)' + tabs + ' are provided as supplementary material, together '
        'with the source data behind every table and figure.',
        '\\section*{Ethics Statement}\n' + g('Ethics approval and consent to participate'),
        '\\section*{Author Contributions}\n' + g("Authors' contributions"),
        '\\section*{Acknowledgment}\n' + g('Acknowledgements') + ' ' + g('Funding'),
    ]) + '\n'

srcs = sorted(glob.glob('sections/*.tex') + glob.glob('sections/generated/*.tex'))
texts = {p: open(p, encoding='utf-8').read() for p in srcs}
tabs = [t for p in srcs for t in TABULAR.findall(texts[p])]
geo, widths = measure(tabs)
counter, supp, out = [0], {}, {}
for src in srcs:
    s = texts[src]
    if not src.endswith('07_declarations.tex'):
        s = prose(floats(s, geo, widths, counter, supp))
    out[src] = s

edit_keys = [k for k in out if '08_annexure' not in k and '06_' not in k and '07_' not in k]
main_texts = {k: out[k] for k in edit_keys}
n_edits, missed = apply_copyedits(main_texts)
out.update(main_texts)
for k in list(out): out[k] = us_spelling(out[k])
supp = {k: us_spelling(v) for k, v in supp.items()}
# number the supplementary tables in the order the main text first cites them
flat = ''.join(out['sections/%s.tex' % n] for n in MAIN)
order = sorted([l for l in SUPP_TABLES if l in supp],
               key=lambda l: (flat.find('\\ref{%s}' % l) if '\\ref{%s}' % l in flat else 10**9))
num = {l: i + 1 for i, l in enumerate(order)}
decl = {'d': declarations(texts['sections/07_declarations.tex'], len(order))}
_rx = {m: copyedit_regex(*m.split('¦'))[0] for m in missed}
missed = [m for m in missed if not _rx[m].search(decl['d'])]
n_edits += apply_copyedits(decl)[0]
out['sections/07_declarations.tex'] = us_spelling(decl['d'])
narrow = wide = 0
for src, s in out.items():
    for l, n in num.items():
        s = s.replace('Table~\\ref{%s}' % l, 'Supplementary Table~S%d' % n)
        s = s.replace('\\ref{%s}' % l, 'S%d' % n)
    dst = src.replace('sections/', 'sections_ieee/', 1)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    s = s.replace('{sections/', '{sections_ieee/')
    narrow += s.count('\\begin{table}[!t]'); wide += s.count('\\begin{table*}[!t]')
    open(dst, 'w', encoding='utf-8').write(s)

with open('supp_ieee_tables.tex', 'w', encoding='utf-8') as f:
    f.write('% GENERATED BY make_ieee.py -- DO NOT EDIT\n'
            '\\documentclass[10pt,onecolumn]{article}\n\\usepackage[margin=1in]{geometry}\n'
            '\\usepackage{booktabs,adjustbox,amsmath,amssymb,textcomp,caption}\n'
            '\\captionsetup{labelsep=period,font=small}\n'
            '\\renewcommand{\\thetable}{S\\arabic{table}}\n\\begin{document}\n'
            '\\begin{center}{\\large\\bfseries Supplementary Tables}\\\\[0.6ex]\n' + TITLE + '\\end{center}\n\n')
    for l in order:
        f.write(supp[l].replace('[!t]', '[!ht]').replace('\\textwidth', '\\linewidth') + '\n\n')
    f.write('\\end{document}\n')
left = ieee_bib()
if left: print('make_ieee: multi-word journal titles left unabbreviated:', left)
print(f'make_ieee: {n_edits} copy-edits applied' + (f'; {len(missed)} NOT FOUND: ' + ' | '.join(missed) if missed else ''))
print(f'make_ieee: {len(srcs)} files; column {geo["col"]:.0f}pt, text {geo["text"]:.0f}pt; '
      f'{narrow} single-column and {wide} full-width tables in the main text; '
      f'{len(order)} moved to supp_ieee_tables.tex ({", ".join("S%d=%s" % (num[l], l) for l in order)})')
