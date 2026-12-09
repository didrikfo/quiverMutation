"""Locate Keller math/0601185v5 thm:Rickard and print its number.

Usage (from repo root; the e-print is a single gzipped .tex):
  mkdir -p /tmp/keller && curl -sSL https://arxiv.org/e-print/math/0601185v5 | gunzip > /tmp/keller/k.tex
  .venv/bin/python -I workshop/rounds/149/theorist_keller.py /tmp/keller/k.tex
Counts numbered \\section (section counter) and the shared theorem counter
(\\newtheorem{X}[theorem] and theorem itself; starred envs excluded), which is
reset at each \\section by \\newtheorem{theorem}{Theorem}[section].
"""
import hashlib
import re
import sys

path = sys.argv[1]
raw = open(path, 'rb').read()
print('sha256', hashlib.sha256(raw).hexdigest())
lines = raw.decode('latin-1').splitlines()

shared = set()
for ln in lines:
    m = re.match(r'\s*\\newtheorem\{(\w+)\}\{', ln)
    if m and m.group(1) == 'theorem':
        shared.add('theorem')
    m = re.match(r'\s*\\newtheorem\{(\w+)\}\[theorem\]', ln)
    if m:
        shared.add(m.group(1))
print('shared counter envs:', sorted(shared))

sec, cnt, sec_line = 0, 0, None
envre = re.compile(r'\\begin\{(' + '|'.join(sorted(shared)) + r')\}')
for no, ln in enumerate(lines, 1):
    code = ln.split('%')[0]
    if re.search(r'\\section\{', code):
        sec, cnt, sec_line = sec + 1, 0, no
    for _ in envre.finditer(code):
        cnt += 1
    if 'label{thm:Rickard}' in code:
        print(f'thm:Rickard at l. {no}; section {sec} starts l. {sec_line}: '
              f'{lines[sec_line-1].strip()}')
        print(f'counter envs in section {sec} up to here: {cnt} -> Thm {sec}.{cnt}')
