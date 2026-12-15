"""Sum the tallies of experimentalist_d4cert ball shards: python experimentalist_d4cert_sum.py FILES..."""
import sys, re, ast, collections
tot = collections.Counter(); notyes = 0; held = 0; t = 0
for f in sys.argv[1:]:
    for line in open(f):
        m = re.match(r'\s+(\d+)\s+(\(.*\))\s*$', line)
        if m: tot[ast.literal_eval(m.group(2))] += int(m.group(1))
        if 'NOT YES' in line: notyes += 1
        if 'held-out plant' in line: held += 1
        if line.startswith('certificate time'): t += int(line.split()[-2])
for k, v in sorted(tot.items(), key=str): print('%8d  %s' % (v, k))
print('NOT YES lines', notyes, '| children with a held-out plant', held, '| summed wall time %d s' % t)
