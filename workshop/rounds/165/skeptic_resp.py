"""Round 165 skeptic, answers to the referee.
fp     item 1: all neighbours of the nine up to TWO digits: how many share (n, chi, number of uniserials); of those, how many share the counts
       of uniserial returns too.  Plus the opposite algebra of each of the nine.
map    items 2: zero map with the RIGHT pair at the six (K0 class of the cone unchanged; NO is true at a simple that does not itself return with the
       second slope, by Krull-Schmidt: the cone is S + W[1]); reasons per simple, T = terms differ, G = terms agree, no isomorphism.
order  257500400 in the order (8,10), (6,7), ->S at two primes, with dim of the space of chain maps W -> S.
why    the 24 slope plants: simples refused by T and by G, per run.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/skeptic_resp.py fp|map|order|why [i/m]"""
import os, sys
H = os.path.dirname(os.path.abspath(__file__)); argv = sys.argv[1:]; sys.argv = ['x', 'none']; sys.path.insert(0, H)
from itertools import combinations
import numpy as np
mode = argv[0]; a, m = map(int, argv[1].split('/')) if len(argv) > 1 else (0, 1)
if mode == 'fp':
    from skeptic_audit import *
    def chi(n, P):                                             # integer Faddeev-LeVerrier, exact (python ints)
        C = np.array([[int((i, j) in P) for j in range(1, n + 1)] for i in range(1, n + 1)], dtype=object); I = np.eye(n, dtype=int).astype(object)
        inv = I; N = I - C; Z = I                              # C unipotent upper triangular
        for _ in range(n): Z = Z.dot(N); inv = inv + Z
        F = -inv.T.dot(C); M = I * 0; c = 1; out = []
        for k in range(1, n + 1):
            M = F.dot(M) + c * I; t = sum(F.dot(M).diagonal()); assert t % k == 0; c = -t // k; out.append(c)
        return tuple(out)
    def opp(d):
        n = len(d) + 2; o = ['0'] * (n - 2)
        for s, t in rels(d): o[n - t] = str(t - s)
        return ''.join(o)
    T = [0, 0, 0]
    for name, (d, idx, nu, cn, some, ty) in REC.items():
        n = len(d) + 2; P0 = paths(n, rels(d)); e = chi(n, P0); dep = 2 * max(p + q for p, q in cn)
        poly = [int(c) for c in sp.Poly(cox(cart(n, P0)), x).all_coeffs()][1:]; assert list(e) == poly
        seen = {frozenset(P0)}; pas = []; tot = 0
        for k in (1, 2):
            for pos in combinations(range(len(d)), k):
                for cs in product('023456789', repeat=k):
                    if any(c != '0' and i + 1 + int(c) > n for i, c in zip(pos, cs)): continue
                    s = list(d)
                    for i, c in zip(pos, cs): s[i] = c
                    s = ''.join(s); P = frozenset(paths(n, rels(s)))
                    if P in seen: continue
                    seen.add(P); tot += 1
                    if len(P) == nu and chi(n, P) == e: pas.append(s)
        full = [s for s in pas if cnt(returns(s, dep)) == cn]; o = opp(d)
        T = [T[0] + tot, T[1] + len(pas), T[2] + len(full)]
        ro = returns(o, dep)
        print(f"{name:12} {d}: neighbours {tot}, same n, chi, uniserials {len(pas)} {pas}, same return counts too {len(full)} {full} | opposite {o}"
              + (' = itself' if o == d else f": three-part passes {len(paths(n, rels(o))) == nu and chi(n, paths(n, rels(o))) == e}, return counts pass {cnt(ro) == cn}, recorded intervals pass {all(ro.get(k) == v for k, v in some.items())}"), flush=True)
    print('total: neighbours, pass three-part, pass with return counts:', T)
else:
    from skeptic_no import *
    def terms(X): return {k: sorted(v) for k, v in X[0].items()}
    def tally(rel, f, g, back, tries, zero=False, base=0):
        """per simple: Y certified; T / G reason, a simple counts as G only if in some try the terms agree"""
        al = sk.A(rel); r = {}
        for i in range(1, al.n + 1):
            S = sk.simple(al, i); W = sk.shift(sk.pw(al, S, f[0]), -f[1]); r[i] = 'T'
            for s in range(tries):
                rng = random.Random(base + 1000 * s + i); X, Z = (S, W) if back else (W, S); h = sk.hom(al, X, Z, rng)
                if zero: h = {t: 0 * M for t, M in h.items()}
                C = sk.cone(al, X, Z, h)
                if not C[0]: r[i] = 'Y'; break
                Y = sk.shift(sk.pw(al, C, g[0]), -g[1])
                if sk.isiso(al, Y, C, rng): r[i] = 'Y'; break
                if terms(Y) == terms(C): r[i] = 'G'
        return al.n, ' '.join(f"{c}{sum(v == c for v in r.values())}" for c in 'YTG'), r
    if mode == 'map':
        for name, (d, f, g) in SIX.items():
            back = name == 'N_16(7)'; R = slopes(d, 2 * max(sum(f), sum(g)))
            for F, G in ((f, g), (g, f)):
                n, right, r1 = tally(d, F, G, back, 4)
                n, z, r0 = tally(d, F, G, back, 1, True); own = [i for i in range(1, n + 1) if (i, i) in R.get(G, [])]
                print(f"{name:12} {F}x{G} {'S->' if back else '->S'} n={n}: random map {right}; zero map {z}; certified {[i for i in r0 if r0[i] == 'Y']}, simples returning at {G}: {own}", flush=True)
    elif mode == 'order':
        for p in (32003, 1000003):
            sk.p = p; al = sk.A('257500400'); dims = []
            for i in range(1, al.n + 1):
                S = sk.simple(al, i); W = sk.shift(sk.pw(al, S, 8), -10); vs = []
                for s in range(12):
                    h = sk.hom(al, W, S, random.Random(s)); vs.append(np.concatenate([h[t].ravel() for t in sorted(h)] + [np.zeros(1, int)]))
                dims.append(len(sk.rref(np.array(vs))[1]))
            print('p', p, '257500400 (8,10)x(6,7) ->S, 6 tries:', tally('257500400', (8, 10), (6, 7), False, 6)[1], '| other order:', tally('257500400', (6, 7), (8, 10), False, 6)[1], '| dim chain maps W -> S per simple:', dims, flush=True)
    elif mode == 'why':
        j = -1
        for name, (d, f, g) in SIX.items():
            for F, G in (((f[0], f[1] - 2), g), ((f[0], f[1] + 2), g), (f, (g[0], g[1] - 2)), (f, (g[0], g[1] + 2))):
                j += 1
                if j % m != a: continue
                print(f"{name:12} {F}x{G} | " + ' | '.join(f"{l}{'S->' if b else '->S'} {tally(d, A, B, b, 2)[1]}" for l, A, B in (('f1', F, G), ('f2', G, F)) for b in (False, True)), flush=True)
