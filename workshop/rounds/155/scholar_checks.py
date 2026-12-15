"""Round 155 (scholar), answers to the referee. Repo root:
  .venv/bin/python workshop/rounds/155/scholar_checks.py indep 12 14    # (d') independent Coxeter-polynomial check + swapped-arm control
  .venv/bin/python workshop/rounds/155/scholar_checks.py h0 8 15        # (c0) h = 0 key classes, head end, K >= 1
  .venv/bin/python workshop/rounds/155/scholar_checks.py h0cert 12      # n = 12 h = 0: certified non-p.h. among the extra rows

(d') does NOT use the library inverse for the image: per almost-separate row of a lone-3 star class, k_0 = first start of a
relation of length >= 3 (Cor 4.3), predicted image tree = head arm shortened, its chi computed directly (star_key),
compared with key(image row). Control: the swapped-arm prediction on the same rows.
"""
import sys, collections, importlib.util
sys.path.insert(0, '.')
_a = sys.argv; sys.argv = ['x', 'none']
spec = importlib.util.spec_from_file_location('s1', 'workshop/rounds/155/scholar_s1.py')
s1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s1)
sys.argv = _a
kp = s1.kp
from quivermutation import quipuForms as qf

def indep(n0, n1):
    for n in range(n0, n1 + 1):
        for hcls, (tab, keys, rowsd) in kp.ktable(n, 1, list(range(1, (n - 4) // 2 + 1)), keep=True).items():
            h = min(hcls); m = n - 4 - h; inv = {j: k for k, j in keys.items()}; c = collections.Counter()
            for row, K, j in rowsd:
                if qf.quipuForAlmostSeparateLNA(n, row) is None: continue
                k0 = next(i + 1 for i, x in enumerate(row) if x >= 3)
                tree = (2, h + 1, m + 2) if k0 == h + 1 else (2, h + 2, m + 1)
                swap = (2, h + 2, m + 1) if k0 == h + 1 else (2, h + 1, m + 2)
                c['rule ok' if inv[j] == s1.star_key(tree) else 'rule FAIL'] += 1
                c['swap ok' if inv[j] == s1.star_key(swap) else 'swap FAIL'] += 1
            print(' n=%d h=%d m=%d: %s' % (n, h, m, dict(sorted(c.items()))))

def h0(n0, n1):
    for n in range(n0, n1 + 1):
        for hs, (tab, keys, rowsd) in kp.ktable(n, 1, [0], keep=True).items():
            L = kp.key(n - 1, kp.lone(n - 1, 0)); inv = {j: k for k, j in keys.items()}
            per = collections.defaultdict(collections.Counter)
            for (K, j), c in tab.items(): per[K]['L' if inv[j] == L else 'OTHER'] += c
            out = sum(v['OTHER'] for v in per.values())
            print(' n=%d h=0: rows K>=1 %d; image keys %d; outside L %d; %s'
                  % (n, sum(tab.values()), len(keys), out, {K: dict(v) for K, v in sorted(per.items())}))

def h0cert(n):
    from quivermutation import piecewiseHereditary as ph
    (tab, keys, rowsd), = kp.ktable(n, 1, [0], keep=True).values()
    L = kp.key(n - 1, kp.lone(n - 1, 0)); inv = {j: k for k, j in keys.items()}; c = collections.Counter(); ex = []
    for r, K, j in rowsd:
        if inv[j] == L: continue
        nph = bool(ph.isNotPiecewiseHereditary(n, r)); c[(K, 'cert. not p.h.' if nph else 'undecided')] += 1
        if len(ex) < 3: ex.append((r, K))
    print(' n=%d h=0 rows outside L by (K, status): %s; e.g. %s' % (n, dict(sorted(c.items())), ex))

if __name__ == '__main__':
    {'indep': indep, 'h0': h0}.get(sys.argv[1], lambda a, b=None: h0cert(a))(*map(int, sys.argv[2:]))
