"""Copy-editing for the IEEE build: located edits from IEEE's language check, American
spelling and plain thousands separators. Used by make_ieee.py and build_ieee_supplement.py."""
import re

# ---------------------------------------------------------------- IEEE copy-editing
# IEEE publishes in American English with the serial comma. The canonical sources are
# British; the three steps below adapt the derived copy only.
GAP = r'(?:\$[^$]*\$|\\[a-zA-Z]+|\\.|[^A-Za-z0-9$\\])*'
GLOBAL_EDITS = [('wild-type-marginal', 'wild-type marginal'), ('three quarters of', 'three-quarters of'),
                ('non-parametric', 'nonparametric'), ('non-significance', 'nonsignificance'),
                ('non-monotone', 'nonmonotone'), ('Turned round', 'Turned around'),
                ('for want of', 'for lack of'), ('at each encoder scales', 'at each encoder scale'),
                ('$p$-value', '\\textit{p}-value'),
                ('Over the full sets \\texttt{neighbour} labels', 'Over the full sets, \\texttt{neighbour} labels'),
                ('training-set size', 'training set size'),
                ('10.4\\% to 13.2\\%', '10.4\\%--13.2\\%')]

def load_copyedits(path='ieee_copyedits.txt'):
    out = []
    for line in open(path, encoding='utf-8'):
        if line.startswith('#') or '¦' not in line: continue
        out.append(line.rstrip('\n').split('¦'))
    return out

def copyedit_regex(before, old, new, after):
    tok = lambda t: re.findall(r'[A-Za-z0-9]+', t)
    b = tok(before); f = tok(after)
    if len(before) >= 25 and len(b) > 1: b = b[1:]          # first word may be cut mid-way
    if len(after) >= 21 and len(f) > 1: f = f[:-1]
    b, f = b[-3:], f[:2]
    B = (r'\b' + GAP.join(map(re.escape, b)) + r'[^\sA-Za-z0-9$\\]*') if b else r'(?:(?<=\s)|^)'
    A = ''.join(GAP + re.escape(t) for t in f) + r'\b'
    if new == ',' + old:                                    # add a comma
        return re.compile('(' + B + r')(?<!,)(\s+' + re.escape(old.strip()) + r'\b)(?=' + A + ')'), r'\1,\2'
    if old == ',' + new:                                    # drop a comma
        return re.compile('(' + B + r'),(\s+' + re.escape(new.strip()) + r'\b)(?=' + A + ')'), r'\1\2'
    o = r'[\s\-]+'.join(map(re.escape, tok(old)))
    lead = ' ' if new.startswith(' ') and not b else ''
    return re.compile('(' + B + r'\s*)' + o + r'\b(?=' + A + ')'), lambda m: m.group(1) + new.strip()

def apply_copyedits(texts):
    done, missed = 0, []
    for e in load_copyedits():
        rx, rep = copyedit_regex(*e)
        n = 0
        for k in texts:
            texts[k], c = rx.subn(rep, texts[k]); n += c
        done += n
        if n == 0: missed.append('¦'.join(e))
    for k in texts:
        for a_, b_ in GLOBAL_EDITS: texts[k] = texts[k].replace(a_, b_)
    return done, missed

PROTECT = re.compile(r'\\(?:label|ref|eqref|cite[a-z]*|input|includegraphics(?:\[[^\]]*\])?|texttt|url|href|nolinkurl)\{[^{}]*\}')
_IZE = ('summar|regular|character|featur|standard|general|optim|recogn|random|normal|penal|priorit|util|minim|'
        'maxim|organ|categor|visual|parameter|emphas|special|formal|local|stabil|initial|hypothes|synthes')
US = [(r'\b((?:un|re|mis)?l)abell(ed|ing)\b', r'\1abel\2'), (r'\b(' + _IZE + r')is(e|ed|es|ing|ation|ations|er|ers)\b', r'\1iz\2'),
      (r'\b(m)odell(ed|ing)\b', r'\1odel\2'), (r'\b(d)efence', r'\1efense'), (r'\b(a)rtefact', r'\1rtifact'),
      (r'\b(b)ehaviour', r'\1ehavior'), (r'\b(c)entre(s|d)?\b', r'\1enter\2'), (r'\b(a)nalys(e|ed|ing)\b', r'\1nalyz\2'),
      (r'\b(study) analyses\b', r'\1 analyzes'), (r'\b(l)icence', r'\1icense'), (r'\b(n)eighbours\b', r'\1eighbors'),
      (r'\b(f)avour', r'\1avor'), (r'\b(c)olour', r'\1olor'), (r'\b(r)igour', r'\1igor'), (r'\b(g)rey\b', r'\1ray'),
      (r'\b(j)udgement', r'\1udgment'), (r'\bwhilst\b', 'while'), (r'\bamongst\b', 'among'),
      (r'\b(p)rogramme', r'\1rogram'), (r'\b(c)atalogue', r'\1atalog'), (r'\b(s)ceptic', r'\1keptic'),
      (r'\b(s)ignall(ed|ing)\b', r'\1ignal\2'), (r'\b(t)umour', r'\1umor'), (r'\b(u)ltra-sparse\b', r'\1ltrasparse'), (r'\b(l)earnt\b', r'\1earned')]

def us_spelling(s):
    """British to American spelling, and plain thousands separators outside math. Labels,
    citation keys, file names and \texttt identifiers (ultra_sparse, neighbour, ...) are
    left exactly as they are; so is the policy name 'neighbour', which is a code name."""
    keep = []
    def stash(m): keep.append(m.group(0)); return '\x00%d\x00' % (len(keep) - 1)
    s = PROTECT.sub(stash, s)
    for a_, b_ in US: s = re.sub(a_, b_, s, flags=re.I)
    parts = s.split('$')
    for i in range(0, len(parts), 2):                        # text mode only
        parts[i] = re.sub(r'(?<=\d)\{,\}(?=\d)', ',', parts[i])
    s = '$'.join(parts)
    return re.sub('\x00(\\d+)\x00', lambda m: keep[int(m.group(1))], s)

