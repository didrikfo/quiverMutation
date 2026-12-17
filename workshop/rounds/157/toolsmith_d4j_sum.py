"""Round 157 (toolsmith): sum the tally lines of toolsmith_d4j .out files.
usage: .venv/bin/python workshop/rounds/157/toolsmith_d4j_sum.py workshop/rounds/157/toolsmith_d4j_n10_*.out"""
import sys, re, ast, collections
tot = collections.Counter(); odd = []
for fn in sys.argv[1:]:
    for line in open(fn):
        m = re.match(r'\s+(\d+)\s+(\(.*\))\s*$', line)
        if m: tot[ast.literal_eval(m.group(2))] += int(m.group(1))
        elif line.startswith('  ') and ('FULL' in line or 'DIFF' in line or 'SNF change' in line): odd.append(line.rstrip())
for k, v in sorted(tot.items(), key=str): print('%9d  %s' % (v, k))
full = collections.Counter()
for k, v in tot.items():
    if k[0] != 'steps (walk)' and k[-1].startswith('FULL'): full[k[-1]] += v
    if k[0] != 'steps (walk)' and len(k) == 7: full[('J', k[3])] += v; full[('cert', k[2])] += v; full[('S', k[4])] += v; full[k[5]] += v
print('judged:', dict(full)); print('walk steps:', sum(v for k, v in tot.items() if k[0] == 'steps (walk)'))
print('%d printed odd lines' % len(odd)); [print(x) for x in odd[:40]]
