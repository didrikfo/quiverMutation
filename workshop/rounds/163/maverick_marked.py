"""H-010 round 163: the marked-ends (relative) Coxeter invariant of an interior mutation sequence.
Row = relation lengths of an LNA on n vertices (r[i] arrows from vertex i+1; 0 = none), ends marked.
Q(row) = det(x C^T + C) mod P of the four padded algebras (p,q) in {0,1}^2 (p free vertices added at the source,
q at the sink), at several x.  chi_{p,q} = a + b x^p + c x^q + d x^(p+q), so the four values decide all (p,q).
If tilting mutations that never touch vertex 1, n (nor the free vertices beyond) join two rows, Q agrees.

  maverick_marked.py scan NMIN NMAX "s,l:s,l"   isolated/cell pattern at EVERY offset of n: rows of lower max overlap with equal Q
  maverick_marked.py cell "s,l:s,l" MARGIN      window = span + MARGIN each side + marked ends: all rows of lower overlap
  maverick_marked.py quipu "cell;cell;..." M0 M1   targets = almost separate rows without 2-arrow relations (they name every quipu;
        2-arrow relations do not change any chi_{p,q}); n = span + 2 + 2m, m = M0..M1.  "tree chi 0" = in no quipu class at all.
  maverick_marked.py form                       checks the a,b,c,d form, and the pair slide (b = c = 0)
"""
import sys, time, itertools
import numpy as np
P = 2147483629
XS = [1234577, 998244, 55555333]

def rows(n, cap=None, lmin=2):
    """All LNA rows on n vertices as an array (N, n-1) of relation lengths (last entry always 0);
    cap = max overlap allowed, lmin = shortest relation allowed."""
    out = []
    def rec(v, lastend, laststart, cur):
        if v == n: out.append(cur + [0] * (n - 1 - len(cur))); return
        rec(v + 1, lastend, laststart, cur + [0])
        for e in range(max(v + lmin, lastend + 1), n + 1):
            if cap is not None and laststart and lastend - v > cap: continue
            rec(v + 1, e, v, cur + [e - v])
    rec(1, 0, 0, [])
    return np.array(out, dtype=np.int64)

def overlap(r):
    rel = [(i + 1, i + 1 + l) for i, l in enumerate(r) if l]
    return max([0] + [a[1] - b[0] for a, b in zip(rel, rel[1:])])

def dets(R, p, q, x):
    """det(x C^T + C) mod P for each row of R padded by p, q; C[i,j] = 1 iff the path i -> j is nonzero."""
    N, m = R.shape
    R = np.concatenate([np.zeros((N, p), int), R, np.zeros((N, q), int)], axis=1); n = R.shape[1] + 1
    last = np.full((N, n), n - 1); cur = np.full(N, n - 1)
    for i in range(n - 2, -1, -1):
        e = np.where(R[:, i] > 0, i + R[:, i] - 1, n - 1); cur = np.minimum(cur, e); last[:, i] = cur
    J = np.arange(n)
    C = ((J[None, None, :] >= J[None, :, None]) & (J[None, None, :] <= last[:, :, None])).astype(np.int64)
    M = (C + x * C.transpose(0, 2, 1)) % P
    det = np.ones(N, dtype=np.int64)
    for k in range(n):
        piv = (M[:, k:, k] != 0).argmax(axis=1) + k; idx = np.arange(N)
        sw = piv != k
        if sw.any():
            t = M[idx[sw], k].copy(); M[idx[sw], k] = M[idx[sw], piv[sw]]; M[idx[sw], piv[sw]] = t
            det[sw] = (-det[sw]) % P
        d = M[:, k, k].copy(); det = det * d % P
        inv = np.ones(N, dtype=np.int64); b = d.copy(); e = P - 2
        while e:
            if e & 1: inv = inv * b % P
            b = b * b % P; e >>= 1
        if k + 1 < n:
            f = M[:, k + 1:, k] * inv[:, None] % P
            M[:, k + 1:, k + 1:] = (M[:, k + 1:, k + 1:] - f[:, :, None] * M[:, k, None, k + 1:] % P) % P
    return det

CACHE = {}
PADS = [(0, 0), (1, 0), (0, 1), (1, 1)]
def Q(R):
    R = np.atleast_2d(np.array(R, dtype=np.int64))
    return np.stack([dets(R, p, q, x) for x in XS for p, q in PADS], axis=1)

def matches(targets, src, chunk=40000):
    """Indices of targets with Q equal to Q(src): (unmarked (0,0) matches, all-four matches)."""
    q = Q([src])[0]; plain = []; full = []
    for s in range(0, len(targets), chunk):
        T = targets[s:s + chunk]
        k = np.nonzero(dets(T, 0, 0, XS[0]) == q[0])[0]
        if len(k):
            qq = Q(T[k]); k0 = (qq[:, ::4] == q[::4]).all(axis=1); k1 = (qq == q).all(axis=1)
            plain += list(s + k[k0]); full += list(s + k[k1])
    return plain, full

def parse(c): return [tuple(map(int, r.split(","))) for r in c.split(":")]
def place(pat, off, n):
    r = [0] * (n - 1)
    for s, l in pat: r[s + off - 1] = l
    return r
name = lambda r: "".join("%x" % v for v in r)

if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    if mode == "form":
        bad = 0; tot = 0; inv = pow
        for r in rows(7):
            x = XS[0]; g = {(p, q): int(dets(np.array([r]), p, q, x)[0]) for p in range(4) for q in range(4)}
            i = pow(x - 1, P - 2, P)
            # solve from the four, predict the rest
            f = g[0, 0]; bd = (g[1, 0] - f) * i; cd = (g[0, 1] - f) * i; d = (g[1, 1] - g[1, 0] - g[0, 1] + f) * i * i
            b, c = bd - d, cd - d; a = f - b - c - d
            for (p, q), v in g.items():
                tot += 1; bad += (a + b * pow(x, p, P) + c * pow(x, q, P) + d * pow(x, p + q, P) - v) % P != 0
        print("form a+bx^p+cx^q+dx^(p+q): checks", tot, "failures", bad)
    elif mode == "scan":
        n0, n1 = int(sys.argv[2]), int(sys.argv[3]); pat = parse(sys.argv[4])
        lo = min(s for s, l in pat); hi = max(s + l for s, l in pat); pat = [(s - lo + 1, l) for s, l in pat]; w = hi - lo + 1
        for n in range(max(n0, w), n1 + 1):
            base = overlap(place(pat, 0, n)); T = rows(n, base - 1)
            for off in range(0, n - w + 1):
                src = place(pat, off, n); pl, fu = matches(T, src)
                print(n, name(src), "base", base, "targets", len(T), "equal chi", len(pl), "equal marked", len(fu),
                      [name(T[i]) for i in fu[:6]], round(time.time() - t0, 1), flush=True)
    elif mode == "quipu":
        for c in sys.argv[2].split(";"):
            pat = parse(c); lo = min(s for s, l in pat); hi = max(s + l for s, l in pat)
            for m in range(int(sys.argv[3]), int(sys.argv[4]) + 1):
                n = hi - lo + 3 + 2 * m; src = place(pat, 2 + m - lo, n)
                if n not in CACHE: CACHE.clear(); CACHE[n] = rows(n, 1, 3)
                T = CACHE[n]; pl, fu = matches(T, src)
                print(c, "m", m, "n", n, "base", overlap(src), "targets", len(T), "tree chi", len(pl), "marked", len(fu),
                      [name(T[i]) for i in fu[:4]], round(time.time() - t0, 1), flush=True)
    elif mode == "cell":
        pat = parse(sys.argv[2]); m = int(sys.argv[3])
        lo = min(s for s, l in pat); hi = max(s + l for s, l in pat); n = hi - lo + 1 + 2 * m + 2
        src = place(pat, 2 + m - lo, n); base = overlap(src); T = rows(n, base - 1); pl, fu = matches(T, src)
        print(sys.argv[2], "margin", m, "n", n, name(src), "base", base, "targets", len(T), "equal chi", len(pl), "equal marked",
              len(fu), [name(T[i]) for i in fu[:8]], "secs", round(time.time() - t0, 1), flush=True)
