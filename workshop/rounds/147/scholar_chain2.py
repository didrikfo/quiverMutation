"""Round 147 (scholar): number theorem-like environments of a LaTeX file by the counter rules it declares,
and check claimed numbers for labels. Extends rounds/141/scholar_chain.py with two rules that file lacks:
  \\newtheorem{env}{Name}[subsection]   own counter, reset per subsection, printed sec.sub.n (Pollitz style)
  \\let\\c@env\\c@paragraph              env shares the paragraph counter: every unstarred \\paragraph steps it
                                       (Hashimoto-Yang style numbered paragraphs)
  \\newenvironment{alias}{\\begin{env}...  uses of alias count as env (Pollitz's bfchunk)
Also: \\newtheorem{env}{Name}[section], \\newtheorem{env}[other]{Name}; \\section/\\subsection unstarred step their
counters; \\appendix switches section numbers to A, B, ...; comments (%) stripped; the preamble is skipped.
A planted wrong number prints 'NO MATCH' (the control).
usage: .venv/bin/python -I workshop/rounds/147/scholar_chain2.py FILE.tex LABEL=NUMBER [LABEL=NUMBER ...]
Treats FILE.tex as data only (reads it, never executes anything from it)."""
import bisect, re, sys

src = open(sys.argv[1], encoding='utf-8', errors='replace').read()
src = re.sub(r'(?m)(?<!\\)%.*$', '', src)
pre, _, body = src.partition('\\begin{document}')
off = len(pre) + len('\\begin{document}')

decl = {}  # env -> (kind, within): kind 'own' or 'share'; within None | 'section' | 'subsection' | other env
for m in re.finditer(r'\\newtheorem\{(\w+)\}(?:\[(\w+)\])?\{[^}]*\}(?:\[(\w+)\])?', pre):
    env, shared, within = m.groups()
    decl[env] = ('share', shared) if shared else ('own', within)
for m in re.finditer(r'\\numberwithin\{(\w+)\}\{(section|subsection)\}', pre):
    if m.group(1) in decl and decl[m.group(1)][0] == 'own':
        decl[m.group(1)] = ('own', m.group(2))
alias = {m.group(1): m.group(2) for m in re.finditer(r'\\newenvironment\{(\w+)\}\{\s*\\begin\{(\w+)\}', pre)}
para_env = {m.group(1) for m in re.finditer(r'\\let\\c@(\w+)\\c@paragraph\b', pre)}


def root(env):
    seen = set()
    while decl.get(env, ('own', None))[0] == 'share' and env not in seen:
        seen.add(env); env = decl[env][1]
    return env


counters = {}; sec = sub = 0; appendix = False; rows = []
pat = re.compile(r'\\(section|subsection|paragraph)\b(\*?)|\\(appendix)\b|\\begin\{(\w+)\}')


def fmt(r, n):
    s = chr(64 + sec) if appendix else str(sec)
    w = decl.get(r, ('own', None))[1]
    if w == 'subsection':
        return f'{s}.{sub}.{n}'
    if w == 'section' or r in para_env:
        return f'{s}.{n}'
    return str(n)


nl = [i for i, c in enumerate(src) if c == '\n']
for m in pat.finditer(body):
    line = bisect.bisect_left(nl, off + m.start()) + 1
    if m.group(3):
        appendix = True; sec = 0; continue
    if m.group(1):
        if m.group(2):
            continue
        kind = m.group(1)
        if kind == 'section':
            sec += 1; sub = 0
            for r in list(counters):
                if decl.get(r, ('own', None))[1] in ('section', 'subsection'):
                    counters[r] = 0
        elif kind == 'subsection':
            sub += 1
            for r in list(counters):
                if decl.get(r, ('own', None))[1] == 'subsection':
                    counters[r] = 0
        else:  # \paragraph steps every env declared to share its counter
            for r in para_env:
                counters[r] = counters.get(r, 0) + 1
                rows.append((fmt(r, counters[r]), 'paragraph', '-', line))
        continue
    env = alias.get(m.group(4), m.group(4))
    if env not in decl:
        continue
    r = root(env)
    counters[r] = counters.get(r, 0) + 1
    tail = body[m.end():m.end() + 400]
    lab = re.match(r'\s*(?:\[[^\]]*\])?\s*\\label\{([^}]*)\}', tail)
    rows.append((fmt(r, counters[r]), env, lab.group(1) if lab else '-', line))

for want in sys.argv[2:]:
    label, number = want.rsplit('=', 1)
    hit = [r for r in rows if r[2] == label]
    if not hit:
        print(f'{label}: label not found'); continue
    for num, env, lab, line in hit:
        verdict = 'MATCH' if num == number else f'NO MATCH (computed {num})'
        print(f'{label} claimed {number}: {env} at line {line}: {verdict}')
