"""Round 141 (scholar): number theorem-like environments of a LaTeX file with the counter rules actually declared,
and print the rows whose label or number is asked for. Handles, per \\newtheorem declaration:
  \\newtheorem{env}{Name}            own counter (reset by \\numberwithin{env}{section} if declared)
  \\newtheorem{env}{Name}[section]   own counter, reset per section
  \\newtheorem{env}[other]{Name}     shares other's counter
  \\newtheorem{env}[subsection]{N}   shares the subsection counter (Keller-Yang style)
\\section / \\subsection unstarred step their counters; \\appendix switches section numbers to A, B, ...
Comments (%) are stripped. A planted wrong number prints a 'NO MATCH' row (the control).
usage: .venv/bin/python -I workshop/rounds/141/scholar_chain.py FILE.tex LABEL=NUMBER [LABEL=NUMBER ...]
Treats FILE.tex as data only (reads it, never executes anything from it)."""
import re, sys

src = open(sys.argv[1], encoding='utf-8', errors='replace').read()
src = re.sub(r'(?m)(?<!\\)%.*$', '', src)

decl = {}  # env -> ('own', resetBySection) | ('share', other) | ('subsection',)
for m in re.finditer(r'\\newtheorem\{(\w+)\}(?:\[(\w+)\])?\{[^}]*\}(?:\[(\w+)\])?', src):
    env, shared, within = m.group(1), m.group(2), m.group(3)
    if shared == 'subsection':
        decl[env] = ('subsection',)
    elif shared:
        decl[env] = ('share', shared)
    else:
        decl[env] = ('own', within == 'section')
for m in re.finditer(r'\\numberwithin\{(\w+)\}\{section\}', src):
    if m.group(1) in decl and decl[m.group(1)][0] == 'own':
        decl[m.group(1)] = ('own', True)


def root(env):
    seen = set()
    while decl.get(env, ('own',))[0] == 'share' and env not in seen:
        seen.add(env); env = decl[env][1]
    return env


counters = {}
sec = 0; sub = 0; appendix = False; rows = []
pat = re.compile(r'\\(section|subsection)(\*?)\{|\\(appendix)\b|\\begin\{(\w+)\}')
for m in pat.finditer(src):
    if m.group(3):
        appendix = True; sec = 0; continue
    if m.group(1):
        if m.group(2):
            continue
        if m.group(1) == 'section':
            sec += 1; sub = 0
            for r in list(counters):
                if decl.get(r, ('own', False))[0] == 'own' and decl[r][1]:
                    counters[r] = 0
        else:
            sub += 1
        continue
    env = m.group(4)
    if env not in decl:
        continue
    s = chr(64 + sec) if appendix else str(sec)
    if decl[env][0] == 'subsection':
        sub += 1; num = f'{s}.{sub}'
    else:
        r = root(env)
        counters[r] = counters.get(r, 0) + 1
        resets = decl.get(r, ('own', False))[0] == 'own' and decl[r][1]
        num = f'{s}.{counters[r]}' if resets else str(counters[r])
    tail = src[m.end():m.end() + 400]
    lab = re.match(r'\s*(?:\[[^\]]*\])?\s*\\label\{([^}]*)\}', tail)
    line = src.count('\n', 0, m.start()) + 1
    rows.append((num, env, lab.group(1) if lab else '-', line))

for want in sys.argv[2:]:
    label, number = want.split('=')
    hit = [r for r in rows if r[2] == label]
    if not hit:
        print(f'{label}: label not found'); continue
    for num, env, lab, line in hit:
        verdict = 'MATCH' if num == number else f'NO MATCH (computed {num})'
        print(f'{label} claimed {number}: {env} at line {line}: {verdict}')
