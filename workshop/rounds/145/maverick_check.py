"""Round 145 maverick: compare each nu run (maverick_tau_*.out) with reading D's per-uniserial prediction
(maverick_one_REL.out from maverick_k0scan.py one REL): returning set and first return nu (p, q), q = p + r,
r = 1 if eps = -1 else 2.  Usage (repo root): .venv/bin/python workshop/rounds/145/maverick_check.py"""
import re
O = 'workshop/rounds/145/'
RUNS = [('334504030', '334504030_42'), ('334504030', '334504030_42_p2'), ('334504030', '334504030_126'),
        ('506005000', '506005000_42'), ('3345040330', '3345040330_30'), ('0033440400', '0033440400_90'),
        ('777777700000', 'N147_63'), ('00334504030', '00334504030_40'), ('00334403330', '00334403330_35'),
        ('666666666660000', 'N176_36'), ('666666666660000', 'N176_36_p2'),
        ('666666666660000', 'N176_36_p65521'), ('666666666660000', 'N176_72')]
for rel, f in RUNS:
    D, S1 = {}, 0
    for l in open(O + 'maverick_one_%s.out' % rel).readlines()[1:]:
        a, e, p0, eps, d, o = re.search(r'\[(\d+)-(\d+)\] p0=(\d+) eps=([+-]1)\s+D:(\w) L2:\w O:(\w)', l).groups()
        if d == 'Y': D[(int(a), int(e))] = (int(p0), int(p0) + (1 if eps == '-1' else 2))
        elif o == 'Y': S1 += 1
    R = {}
    for l in open(O + 'maverick_tau_%s.out' % f):
        m = re.match(r'  returns \((\d+), (\d+)\) first \(p,q\) = \((\d+), (\d+)\)', l)
        if m: R[(int(m[1]), int(m[2]))] = (int(m[3]), int(m[4]))
    mism = sorted((k, D.get(k), R.get(k)) for k in set(D) | set(R) if D.get(k) != R.get(k))
    print("%-18s D-returns %2d  O-only (S1) %2d  returned %2d  set==D %s  first-return mismatches %d %s" % (
        f, len(D), S1, len(R), set(D) == set(R), len(mism), mism[:2]))
