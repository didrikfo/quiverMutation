"""Round 162 scholar: columns T^{p,m} (m = 1 - s <= 0) of the Serre-Hochschild plane (arXiv:2609.20220v1 Def 2.2) for LNAs.
T^{p,1-s}(A) = D H_p(A (x)^L_{A^e} w^{(x)s}), w = DA, from the normalised cyclic bar complex relative to E = k^n with s copies of w.
Checks: d^2 = 0; Euler characteristic = tr((-Phi)^{-s}) (Phi = -C^{-T}C); column 0 = HH^*(LNA) = k; equal dims in each Coxeter-key group.
usage (repo root): timeout 9m .venv/bin/python workshop/rounds/162/scholar_plane.py NMAX S [--plant]   (--plant drops one face map)"""
import sys, itertools
from collections import defaultdict
import numpy as np
P = 32003
PLANT = "--plant" in sys.argv

def kupisch(n):
    """all LNAs: M[i] = last vertex reached by a nonzero path from i; connected (M[i] >= i+1)"""
    def rec(i, M):
        if i == n: yield tuple(M); return
        for m in range(max(i + 1 if i < n - 1 else i, M[-1] if M else 0), n): yield from rec(i + 1, M + [m])
    yield from rec(0, [])

def rank(cols, skip=()):
    """rank over F_P of a sparse matrix given as a list of {row: coeff}; returns (rank, set of pivot rows)"""
    piv = {}
    for j, c in enumerate(cols):
        if j in skip: continue                       # column j is a pivot row of the next differential, hence a boundary: reduces to 0
        c = dict(c)
        while c:
            l = max(c)
            if l not in piv: piv[l] = c; break
            q = piv[l]; f = c[l] * pow(q[l], P - 2, P) % P
            for r, x in q.items():
                y = (c.get(r, 0) - f * x) % P
                if y: c[r] = y
                else: c.pop(r, None)
    return len(piv), set(piv)

def column(M, s):
    n = len(M)
    chains = defaultdict(list)                       # strictly increasing chains with nonzero steps, by (start, end)
    def ext(c):
        chains[c[0], c[-1]].append(c)
        for y in range(c[-1] + 1, M[c[-1]] + 1): ext(c + (y,))
    for i in range(n): ext((i,))
    # word: chains c_1..c_s, with w-elements between: from end(c_t) to start(c_{t+1}) dual to a nonzero path start(c_{t+1}) -> end(c_t)
    ok = lambda i, j: i <= j <= M[i]
    words = []
    def build(ws):
        if len(ws) == s:
            if ok(ws[0][0], ws[-1][-1]): words.append(tuple(ws))
            return
        for (i, j), cs in chains.items():
            if not ws or ok(i, ws[-1][-1]):
                for c in cs: build(ws + [c])
    build([])
    deg = lambda w: sum(len(c) - 1 for c in w)
    B = defaultdict(dict)
    for w in words: B[deg(w)][w] = len(B[deg(w)])
    top = max(B); D = {}
    for p in range(1, top + 1):
        A = [None] * len(B[p])
        for w, col in B[p].items():
            pre = 0; e = {}
            for t, c in enumerate(w):
                L = len(c) - 1
                for f in range(L + 1):
                    if L == 0 or (PLANT and f == L and t == s - 1): continue
                    d = c[1:] if f == 0 else c[:-1] if f == L else c[:f] + c[f + 1:]
                    if 0 < f < L and not ok(c[f - 1], c[f + 1]): continue
                    v = w[:t] + (d,) + w[t + 1:]
                    if v in B[p - 1]: r = B[p - 1][v]; e[r] = (e.get(r, 0) + (-1) ** (pre + f)) % P
                pre += L
            A[col] = {r: x for r, x in e.items() if x}
        D[p] = A
    for p in range(2, top + 1):
        for c in D[p]:
            z = defaultdict(int)
            for r, x in c.items():
                for q, y in D[p - 1][r].items(): z[q] += x * y
            if any(x % P for x in z.values()): return "d^2 != 0"
    rk, skip = {}, ()
    for p in range(top, 0, -1): rk[p], skip = rank(D[p], skip)
    h = [len(B[p]) - rk.get(p, 0) - rk.get(p + 1, 0) for p in range(top + 1)]
    while h and h[-1] == 0: h.pop()
    return tuple(h)

nmax, S = int(sys.argv[1]), int(sys.argv[2])
for n in range(3, nmax + 1):
    for s in range(1, S + 1):
        groups, bad, tot, both, d2 = defaultdict(set), 0, 0, 0, 0
        for M in kupisch(n):
            C = np.array([[1 if i <= j <= M[i] else 0 for j in range(n)] for i in range(n)], dtype=object)
            Ci = np.array(np.rint(np.linalg.inv(C.astype(float))), dtype=np.int64); Ci0 = C.astype(np.int64)
            S1 = Ci.T @ Ci0; S1inv = np.rint(np.linalg.inv(S1.astype(float))).astype(np.int64)   # S1 = -Phi up to conjugation
            key = tuple(int(np.trace(np.linalg.matrix_power(S1, k))) for k in range(1, n + 1))
            h = column(M, s); tot += 1
            if isinstance(h, str): d2 += 1; continue
            groups[key].add(h)
            bad += sum((-1) ** p * x for p, x in enumerate(h)) != int(np.trace(np.linalg.matrix_power(S1inv, s)))
            both += any(h[0::2]) and any(h[1::2])
        split = sum(len(g) > 1 for g in groups.values())
        print("n=%d column m=%d: %d LNAs, d^2!=0 at %d, chi != tr at %d, key groups %d, split by dims %d, both parities nonzero %d, distinct columns %s"
              % (n, 1 - s, tot, d2, bad, len(groups), split, both, sorted(set().union(*groups.values()))[:9]), flush=True)
