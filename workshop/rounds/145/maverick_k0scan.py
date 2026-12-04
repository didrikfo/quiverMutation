"""Round 145 maverick: K0-only scan for a uniserial that separates three readings of H-033 / E-364 (D).

Readings (pre-registered in workshop/rounds/145/maverick_prereg.md), for a uniserial X with +- K0 period p0:
  D  : returns iff p0 | d for some maximal (under divisibility) cyclotomic index d of chi
  L2 : returns iff p0 | d for one of the two largest cyclotomic indices of chi
  O  : returns iff p0 < ord(Phi)  (ord = true order, inf if chi not cyclotomic or Phi not semisimple)
Phi = -C C^{-T} (theorist_fuchsian 'CC-T' convention, C[i, j] = 1 iff the path i -> j is nonzero).
p0 is computed exactly over Z on the flagged cases (sympy) and mod two primes in the scan.

Usage (repo root):
  .venv/bin/python workshop/rounds/145/maverick_k0scan.py calib            # recorded algebras: readings vs E-355/E-362
  .venv/bin/python workshop/rounds/145/maverick_k0scan.py all N [--plan]   # every LNA with N vertices
  .venv/bin/python workshop/rounds/145/maverick_k0scan.py rad NMIN NMAX    # radical powers N_n(r)
  .venv/bin/python workshop/rounds/145/maverick_k0scan.py one REL          # one algebra, per-uniserial table
"""
import sys, time, math
from functools import reduce
import numpy as np

PR = (268435399, 268434989)   # primes < 2^28: int64 matmul of size <= 17 cannot overflow


def lcm(a, b): return a * b // math.gcd(a, b)


def cartan(n, rels):
    """rels: list of (s, e) zero relations, path s -> e (0-based vertices) is zero."""
    C = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        lim = n - 1
        for (s, e) in rels:
            if s >= i: lim = min(lim, e - 1)
        C[i, i:lim + 1] = 1
    return C


def rels_from_string(rel):
    return [(s, s + int(c)) for s, c in enumerate(rel) if c != '0']


def kupisch(n):
    """all minimal relation sets: intervals (s, e), e - s >= 2, starts and ends strictly increasing together."""
    out = []
    def rec(s, last_e, cur):
        if s > n - 3:
            out.append(tuple(cur)); return
        rec(s + 1, last_e, cur)
        for e in range(max(s + 2, last_e + 1), n):
            cur.append((s, e)); rec(s + 1, e, cur); cur.pop()
    rec(0, -1, [])
    return out


CYC = {}
def cyclo_ks(n):
    from math import gcd
    phi = lambda k: sum(1 for j in range(1, k + 1) if gcd(j, k) == 1)
    return [k for k in range(1, 400) if phi(k) <= n]


def coxeter_T(C):
    Ci = np.rint(np.linalg.inv(C.astype(float))).astype(np.int64)
    assert (C @ Ci == np.eye(len(C), dtype=np.int64)).all()
    return -C @ Ci.T


def matpow_mod(T, e, p):
    R = np.eye(len(T), dtype=np.int64); B = T % p
    while e:
        if e & 1: R = (R @ B) % p
        B = (B @ B) % p; e >>= 1
    return R


def analyse(n, rels, ks, roots):
    C = cartan(n, rels)
    T = coxeter_T(C)
    chi = np.rint(np.poly(T.astype(float))).astype(np.int64)
    # cyclotomic indices with multiplicity: chi^(j)(zeta_k) = 0 for j < mult
    I = {}
    P = np.poly1d(chi.astype(float))
    for k in ks:
        z = roots[k]; mlt = 0; Q = P
        while mlt < n and abs(Q(z)) < 1e-6 * max(1.0, float(np.abs(chi).sum())):
            mlt += 1; Q = Q.deriv()
        if mlt: I[k] = mlt
    if not I: return None
    deg_cyc = sum(I[k] * len([j for j in range(1, k + 1) if math.gcd(j, k) == 1]) for k in I)
    L = reduce(lcm, I, 1)
    semis = all((matpow_mod(T, L, p) == np.eye(n, dtype=np.int64)).all() for p in PR)
    ord_ = L if (deg_cyc == n and semis) else math.inf
    M = sorted(k for k in I if not any(j != k and j % k == 0 for j in I))
    L2 = sorted(I)[-2:]
    unis = [(a, e) for a in range(n) for e in range(a, n) if C[a, e]]
    V = np.zeros((n, len(unis)), dtype=np.int64)
    for j, (a, e) in enumerate(unis): V[a:e + 1, j] = 1
    divs = sorted(q for q in range(1, L + 1) if L % q == 0)
    p0 = [None] * len(unis)
    for q in divs:
        todo = [j for j in range(len(unis)) if p0[j] is None]
        if not todo: break
        W = [(matpow_mod(T, q, p) @ V[:, todo]) % p for p in PR]
        for t, j in enumerate(todo):
            v = V[:, j]
            if all((W[i][:, t] == v % PR[i]).all() for i in range(2)): p0[j] = (q, +1)
            elif all((W[i][:, t] == (-v) % PR[i]).all() for i in range(2)): p0[j] = (q, -1)
    rows = []
    for j, u in enumerate(unis):
        if p0[j] is None: rows.append((u, None, False, False, False)); continue
        q = p0[j][0]
        rows.append((u, p0[j], any(d % q == 0 for d in M), any(d % q == 0 for d in L2), q < ord_))
    return dict(chi=chi, I=I, M=M, L2=L2, ord=ord_, L=L, semis=semis, rows=rows)


def verdict(res):
    s1 = [r for r in res['rows'] if r[1] and r[4] and not r[2]]          # O yes, D no
    s1b = [r for r in res['rows'] if r[1] and r[2] and not r[4]]         # D yes, O no
    s2 = [r for r in res['rows'] if r[1] and r[2] != r[3]]               # D vs L2
    return s1, s1b, s2


def fmt_rel(n, rels):
    s = ['0'] * (n - 2)
    for a, e in rels: s[a] = str(e - a) if e - a < 10 else chr(ord('a') + e - a - 10)
    return ''.join(s)


def run(n, relsets, label):
    ks = cyclo_ks(n); roots = {k: np.exp(2j * np.pi / k) for k in ks}
    t0 = time.time(); cnt = {'alg': 0, 'cyc': 0, 'per': 0, 'S1': 0, 'S1b': 0, 'S2': 0}
    hits = []
    for rels in relsets:
        cnt['alg'] += 1
        res = analyse(n, list(rels), ks, roots)
        if res is None: continue
        cnt['cyc'] += 1
        if any(r[1] for r in res['rows']): cnt['per'] += 1
        s1, s1b, s2 = verdict(res)
        for k, v in (('S1', s1), ('S1b', s1b), ('S2', s2)):
            if v: cnt[k] += 1
        if s1 or s1b or s2: hits.append((fmt_rel(n, rels), res, s1, s1b, s2))
    print("%s n=%d: %s  (%.1f s)" % (label, n, cnt, time.time() - t0), flush=True)
    return hits


def show(rel, res, s1, s1b, s2, full=False):
    n = len(res['chi']) - 1
    nper = sum(1 for r in res['rows'] if r[1])
    print("  %s n=%d I=%s M=%s L2=%s ord=%s | uniserials %d, periodic %d | S1 %d S1b %d S2 %d" % (
        rel, n, res['I'], res['M'], res['L2'], res['ord'], len(res['rows']), nper, len(s1), len(s1b), len(s2)))
    if full:
        for (u, pe, d, l2, o) in res['rows']:
            if pe:
                print("    [%d-%d] p0=%d eps=%+d  D:%s L2:%s O:%s  predicted first return if returns: (%d,%d)" % (
                    u[0] + 1, u[1] + 1, pe[0], pe[1], 'Y' if d else 'n', 'Y' if l2 else 'n', 'Y' if o else 'n',
                    pe[0], 1 if pe[1] < 0 else 2))


def Nn(n, r): return str(r) * (n - r) + "0" * (r - 2)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'one':
        rel = a[1]; n = len(rel) + 2
        ks = cyclo_ks(n); roots = {k: np.exp(2j * np.pi / k) for k in ks}
        res = analyse(n, rels_from_string(rel), ks, roots)
        if res is None: print(rel, "no cyclotomic factor"); sys.exit()
        show(rel, res, *verdict(res), full=True)
    elif a[0] == 'all':
        n = int(a[1]); R = kupisch(n)
        print("n", n, "LNAs", len(R), flush=True)
        if '--plan' in a:
            t0 = time.time(); run(n, R[:2000], 'plan'); print("est. full: %.0f s" % ((time.time() - t0) / 2000 * len(R))); sys.exit()
        hits = run(n, R, 'all')
        if '--group' in a:   # separating algebras grouped by cyclotomic data (Phi_1 present = derived-tame suspects)
            G = {}
            for h in hits:
                res = h[1]; key = (str(res['I']), str(res['M']), str(res['L2']), str(res['ord']))
                g = G.setdefault(key, [0, 0, 0, 0, h[0]]); g[0] += 1
                for c in (2, 3, 4):
                    if h[c]: g[c - 1] += 1
            print("  I | M | L2 | ord : #alg  #S1 #S1b #S2  example")
            for k, g in sorted(G.items(), key=lambda kv: -kv[1][0]):
                print("  %s | %s | %s | %s : %d  %d %d %d  %s" % (k + tuple(g)))
        if '--only' in a:
            col = {'S1': 2, 'S1b': 3, 'S2': 4}[a[a.index('--only') + 1]]
            hits = [h for h in hits if h[col]]
        for h in hits[: int(a[a.index('--show') + 1]) if '--show' in a else 30]: show(*h)
    elif a[0] == 'rad':
        for n in range(int(a[1]), int(a[2]) + 1):
            for r in range(2, n):
                rels = [(s, s + r) for s in range(n - r)]
                rel = fmt_rel(n, rels)
                ks = cyclo_ks(n); roots = {k: np.exp(2j * np.pi / k) for k in ks}
                res = analyse(n, rels, ks, roots)
                if res is None: print("N_%d(%d)" % (n, r), "no cyclotomic factor"); continue
                s1, s1b, s2 = verdict(res)
                print("N_%d(%d)" % (n, r), end=''); show(rel, res, s1, s1b, s2)
    elif a[0] == 'calib':
        for rel in ["050404400", "040404000", "45050400", Nn(14, 4), Nn(14, 6), Nn(15, 3), Nn(15, 8), Nn(14, 5),
                    Nn(15, 7), Nn(14, 3), Nn(11, 4), Nn(16, 8)]:
            n = len(rel) + 2; ks = cyclo_ks(n); roots = {k: np.exp(2j * np.pi / k) for k in ks}
            res = analyse(n, rels_from_string(rel), ks, roots)
            if res is None: print(rel, "no cyclotomic factor"); continue
            hist = {}
            for (u, pe, d, l2, o) in res['rows']:
                key = (pe, d, l2, o) if pe else None
                hist[key] = hist.get(key, 0) + 1
            show(rel, res, *verdict(res))
            print("    (p0,eps),D,L2,O -> count:", {str(k): v for k, v in hist.items()})
