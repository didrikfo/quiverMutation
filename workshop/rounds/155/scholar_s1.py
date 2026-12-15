"""Round 155 (scholar): S-1 / H-026 -- is the even-n failure (E-307) the quipu theorem plus mirror symmetry?
Repo root:  .venv/bin/python workshop/rounds/155/scholar_s1.py stars NMAX      (a) + (b), seconds
            .venv/bin/python workshop/rounds/155/scholar_s1.py images N        (c), n = 10..14 under a minute each

(a) key(lone-3 at (h, m)) = chi(star T(2, h+2, m+2)) = key(lone-3 at (m, h)), h + m + 4 = n   (quipu theorem, r = 0)
    plus quipuForms.quipuForAlmostSeparateLNA names the same star.
(b) power: the two candidate image keys key(h-1, m), key(h, m-1) (= stars T(2,h+1,m+2), T(2,h+2,m+1)) differ for
    every h != m (NO) and coincide for h = m (the self-mirror central class at even n).
(c) whole key class: every image key of a head deletion with K >= 1 lies in {key(h-1,m), key(h,m-1)}
    (enumerator and key from rounds/117/experimentalist_kpower.py, imported unchanged).
"""
import sys, collections, importlib.util, time
import numpy as np

spec = importlib.util.spec_from_file_location('kp', 'workshop/rounds/117/experimentalist_kpower.py')
kp = importlib.util.module_from_spec(spec)
sys.argv, _argv = ['x', 'none'], sys.argv
spec.loader.exec_module(kp)
sys.argv = _argv

def star_key(arms):
    """Coxeter polynomial (as kp.key: np.poly of Phi) of the path algebra of a star, arms counted WITH the centre."""
    edges, nxt = [], 1
    for a in arms:
        prev = 0
        for _ in range(a - 1):
            edges.append((prev, nxt)); prev = nxt; nxt += 1     # orient towards the leaves (any orientation of a tree)
    N = nxt; A = np.zeros((N, N))
    for s, t in edges: A[t, s] = 1
    C = np.linalg.inv(np.eye(N) - A)            # C[t, s] = number of paths s ~> t  (same indexing as kp.cartan)
    Phi = -np.linalg.solve(C.T, C); p = np.poly(Phi); q = np.rint(p)
    assert np.max(np.abs(p - q)) < 1e-6
    return tuple(int(v) for v in q)

def lk(n, h): return kp.key(n, kp.lone(n, h))

def stars(nmax):
    from quivermutation import quipuForms as qf
    bad = 0; nchk = 0
    for n in range(5, nmax + 1):
        for h in range(0, n - 3):
            m = n - 4 - h; k = lk(n, h); nchk += 1
            s = star_key((2, h + 2, m + 2))
            if k != s or k != lk(n, m): bad += 1; print('MISMATCH (a)', n, h, m)
    print('(a) key(lone-3 (h,m)) = chi T(2,h+2,m+2) = key(lone-3 (m,h)): %d rows, %d mismatches (n = 5..%d)' % (nchk, bad, nmax))
    # quipu naming of the same rows, small n (the library function)
    names = collections.Counter()
    for n in range(6, min(nmax, 14) + 1):
        for h in range(0, n - 3):
            names[(n, h, str(qf.quipuForAlmostSeparateLNA(n, kp.lone(n, h))))] += 1
    sym = sum(1 for (n, h, nm) in names if (n, n - 4 - h) in {(a, b) for (a, b, x) in names if x == nm})
    print('    quipuForAlmostSeparateLNA: h and n-4-h get the same quipu name in %d of %d rows (n = 6..%d)'
          % (sym, len(names), min(nmax, 14)))
    for (n, h, nm) in sorted(names)[:6]: print('      e.g. n=%d h=%d -> %s' % (n, h, nm))
    # (b) power
    no = yes = wrong = 0
    for n in range(7, nmax + 1):
        for h in range(1, n - 4):
            m = n - 4 - h
            if m < 1: continue
            a, b = lk(n - 1, h - 1), lk(n - 1, h)          # head image (h-1, m), tail image (h, m-1)
            if h != m: no += (a != b); wrong += (a == b)
            else: yes += (a == b); wrong += (a != b)
    print('(b) candidate image keys differ at h != m: %d NO; coincide at h = m: %d YES; exceptions %d (n = 7..%d)'
          % (no, yes, wrong, nmax))

def images(n):
    t = time.time(); hs = list(range(1, (n - 4) // 2 + 1))
    out = kp.ktable(n, 1, hs, keep=True)
    for hcls, (tab, keys, rowsd) in out.items():
        h = min(hcls); m = n - 4 - h
        cand = {lk(n - 1, h - 1): 'key(h-1,m)', lk(n - 1, h): 'key(h,m-1)'}
        inv = {j: k for k, j in keys.items()}
        outside = collections.Counter(); per = collections.defaultdict(set)
        for (K, j), c in tab.items():
            per[K].add(cand.get(inv[j], 'OTHER'))
            if inv[j] not in cand: outside[K] += c
        print(' n=%d lone-3 class h in %s (m = %d): %d rows K>=1; image keys %d; outside candidates %d; %s'
              % (n, hcls, m, sum(tab.values()), len(keys), sum(outside.values()),
                 {K: sorted(v) for K, v in sorted(per.items())}))
    print(' %.0fs' % (time.time() - t))

def quipu(n):
    """(d) derived level on the almost-separate rows: quipu(row) and quipu(image) by Fosse thm:QuipuToAn
    (library inverse); prediction: image = star with the HEAD arm (length k_0 = first long start) shortened,
    so K >= h+1 forces k_0 = m+1 and image T(2,h+2,m+1)."""
    from quivermutation import quipuForms as qf
    t = time.time(); hs = list(range(1, (n - 4) // 2 + 1))
    out = kp.ktable(n, 1, hs, keep=True)
    for hcls, (tab, keys, rowsd) in out.items():
        h = min(hcls); m = n - 4 - h
        Q = lambda nn, hh: qf.quipuForAlmostSeparateLNA(nn, kp.lone(nn, hh))
        star, short, long_ = Q(n, h), Q(n - 1, h - 1), Q(n - 1, h)
        c = collections.Counter()
        for (row, K, j) in rowsd:
            q = qf.quipuForAlmostSeparateLNA(n, row)
            if q is None: c['not almost separate'] += 1; continue
            if q != star: c['almost sep., other quipu (key collision)'] += 1; continue
            qi = qf.quipuForAlmostSeparateLNA(n - 1, row[1:])
            k0 = next(i + 1 for i, x in enumerate(row) if x >= 3)
            pred = short if k0 == h + 1 and h != m else long_   # head arm k_0 in {h+1, m+1}; h = m: same tree
            tag = 'short' if qi == short and h != m else ('long' if qi == long_ else 'OTHER')
            c['in star class, K %s h, image %s, pred %s' % ('<=' if K <= h else '>', tag, 'ok' if qi == pred else 'FAIL')] += 1
        print(' n=%d h=%d m=%d: %s' % (n, h, m, dict(sorted(c.items()))))
    print(' %.0fs' % (time.time() - t))

if __name__ == '__main__':
    if sys.argv[1] == 'stars': stars(int(sys.argv[2]))
    elif sys.argv[1] == 'images': images(int(sys.argv[2]))
    elif sys.argv[1] == 'quipu': quipu(int(sys.argv[2]))
