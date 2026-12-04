"""Round 145 maverick (response to referee): printed key for the N_17(6) nu runs.
Joins the K0 table (maverick_one_666666666660000.out: label [a-e], p0, eps, D's prediction) with each nu run
(maverick_tau_N176_*.out: '(a, e)' = uniserial [a-e], first return nu (k, q), tau^k ~ [q - k]; and the shift at k = m).
Prints one line per (p0, eps) class: count, D's prediction, observed first returns, observed shift at k = m.
Usage (repo root): .venv/bin/python workshop/rounds/145/maverick_key.py"""
import re
from collections import Counter, defaultdict
O = 'workshop/rounds/145/'
K = {}
for l in open(O + 'maverick_one_666666666660000.out').readlines()[1:]:
    a, e, p0, eps, d = re.search(r'\[(\d+)-(\d+)\] p0=(\d+) eps=([+-]1)\s+D:(\w)', l).groups()
    K[(int(a), int(e))] = (int(p0), eps, d)
print("key: label [a-e] in maverick_one = '(a, e)' in maverick_tau; nu (k, q) means tau^k X ~ X[q - k]")
for f in ['N176_36', 'N176_36_p2', 'N176_36_p65521', 'N176_72']:
    L = open(O + 'maverick_tau_%s.out' % f).read().splitlines()
    hdr = re.search(r'P (\d+) m (\d+)', L[0]).groups()
    R = {}
    for l in L:
        g = re.match(r'  returns \((\d+), (\d+)\) first \(p,q\) = \((\d+), (\d+)\).* at m: (\d+)', l)
        if g: R[(int(g[1]), int(g[2]))] = ((int(g[3]), int(g[4])), int(g[5]))
    print("run %s  (field GF(%s), k <= %s)" % (f, hdr[0], hdr[1]))
    C = defaultdict(list)
    for u, (p0, eps, d) in K.items(): C[(p0, eps, d)].append(R.get(u))
    for (p0, eps, d), obs in sorted(C.items()):
        r = 1 if eps == '-1' else 2
        pred = "returns, first nu (%d, %d)" % (p0, p0 + r) if d == 'Y' else "never"
        fr = Counter(o[0] if o else None for o in obs); sm = Counter(o[1] if o else None for o in obs)
        print("  p0 %2d eps %s  n %2d  D: %-27s observed first %s  nu-shift at k=m %s" % (
            p0, eps, len(obs), pred, dict(fr), dict(sm)))
