"""Round 167 experimentalist (H-032 / T10): two finer structures on the bigraded ring R = (+)_{a>=0} HH^*(A, S^-a), S = nu.
Uses the bimodule complexes of round 162 (experimentalist_twhh.py): E = X_1 = S^-1, X_a = minimal model of S^-a.

(1) PRODUCT RANKS.  R^{a,i} = Hom(1, S^-a[i]) = H^i Hom_{A^e}(P., X_a), P. = Bardzell resolution.  Diagonal D: P -> P (x)_A P is
    solved degree by degree (comparison theorem), f.g = pi (f (x) g) D with pi: X_a (x) X_b -> X_ab the projection onto a minimal
    model.  Reported per (a,i;b,j): [rank of R^{a,i} (x) R^{b,j} -> R^{a+b,i+j}, dim of the left kernel, dim of the right kernel].
    Asserted: P -> P(x)P lifts the identity, pi is a chain map, every product is a cocycle, dims = round 162's h.
(2) ROTATION.  HH^i(A, S^{1-m}) = H^i(A (x)_{A^e} E^{(x)m}) carries the cyclic shift s (order m, Koszul sign), exact on the chain
    level.  Reported per degree: multiplicity of each eigenvalue zeta^e of s, computed on the isotypic subcomplexes.
Both are derived invariants (an equivalence commutes with S; (2) is the trace functor of the bimodule S^-1).

usage (repo root):  timeout 10m .venv/bin/python workshop/rounds/167/experimentalist_prod.py MODE ...
  selftest               unit law, (a,b) = (b,a), planted errors in D / in the Koszul sign
  prod M NAME ...        product ranks, a + b <= M         rot M NAME ...    rotation characters, m <= M
  g47 M MR               all 47 members: M for products, MR for rotation
  f055 M MR              F-055's 19 cross pairs, their same-quipu controls, the 140 pair
  cand N M MR            key groups of length N with >= 2 Cartan-level classes (signature, SNF(S), q_S): one LNA per class
  sound N M MR CAP       census orbits (YES truth) and different-key pairs with equal h (NO truth)
  ties N                 the same NO control in short windows, where different keys do tie on h
"""
import sys, os, time, itertools, collections
os.environ.setdefault('TWP', '30661')                       # prime, = 1 mod 420: has all m-th roots of 1, m <= 7
sys.path[:0] = ['.', 'workshop/rounds/162', 'workshop/rounds/158']
import experimentalist_twhh as X
P = X.P

def add(v, k, c):
    c = (v.get(k, 0) + c) % P
    if c: v[k] = c
    else: v.pop(k, None)

class Ech:
    """echelon basis of sparse vectors; with tags, returns the relation of a dependent vector"""
    def __init__(s): s.piv = {}
    def reduce(s, v, tag=None):
        v = dict(v); tag = dict(tag or {}); out = {}
        while v:
            k = min(v)
            if k not in s.piv: out[k] = v.pop(k); continue
            f = v[k]; pv, pt = s.piv[k]
            for a, b in pv.items(): add(v, a, -f * b)
            for a, b in pt.items(): add(tag, a, -f * b)
        return out, tag
    def insert(s, v, tag=None):
        v, tag = s.reduce(v, tag)
        if v:
            k = min(v); iv = pow(v[k], -1, P)
            s.piv[k] = ({a: b * iv % P for a, b in v.items()}, {a: b * iv % P for a, b in tag.items()}); return None
        return tag

def minimise_pi(L, T, d):
    """round 162's minimise, also returning pi: old term -> {new term: c}"""
    A = L.A; d = [dict(m) for m in d]; back = [set() for _ in T]; n = len(T)
    for s, m in enumerate(d):
        for t in m: back[t].add(s)
    dead = [False] * n; sub = {}; order = []
    for s in range(n):
        if dead[s]: continue
        t0 = next((t for t in d[s] if T[t][1:] == T[s][1:]), None)
        if t0 is None: continue
        iv = pow(d[s][t0], -1, P); rs = [(t, c) for t, c in d[s].items() if t != t0]
        for u in list(back[t0]):
            if u == s: continue
            f = d[u][t0] * iv % P
            for t, c in rs:
                if A[T[u][1]][T[t][1]] and A[T[t][2]][T[u][2]]:
                    add(d[u], t, -f * c)
                    (back[t].add if t in d[u] else back[t].discard)(u)
        sub[s] = {}; sub[t0] = {t: -c * iv % P for t, c in rs}; order.append((s, t0))
        for z in (s, t0):
            for t in d[z]: back[t].discard(z)
            for u in back[z]: d[u].pop(z, None)
            d[z] = {}; back[z] = set(); dead[z] = True
    new = {}; TT = []
    for s in range(n):
        if not dead[s]: new[s] = len(TT); TT.append(T[s])
    full = {}
    for s, t0 in reversed(order):                            # rs of a step only holds terms alive then
        full[s] = {}; v = {}
        for t, c in sub[t0].items():
            for z, e in (full[t] if t in full else {new[t]: 1}).items():
                if A[T[t0][1]][TT[z][1]] and A[TT[z][2]][T[t0][2]]: add(v, z, c * e)
        full[t0] = v
    pi = [full[s] if s in full else {new[s]: 1} for s in range(n)]
    return (TT, [{new[t]: c for t, c in d[s].items()} for s in range(n) if not dead[s]]), pi

class Ring:
    def __init__(s, L, plant=None):
        s.L = L; A = L.A; s.PT, s.Pd = L.resolution(); s.XX = {0: ([(-j, x, y) for j, x, y in s.PT], s.Pd)}
        s.E = X.sinv(L); s.XX[1] = s.E; s.hh = {}
        s.D = s.diagonal()
        if plant == 'D':
            k = max(range(len(s.D)), key=lambda k: (len(s.D[k]), s.PT[k][0])); s.D[k].pop(min(s.D[k]))
    def hom(s, u, v): A = s.L.A; return A[u[1]][v[1]] and A[v[2]][u[2]]
    def X(s, a):
        if a not in s.XX: s.XX[a] = X.minimise(s.L, *X.tensor(s.L, s.E, s.X(a - 1))); assert X.check_d2(s.L, *s.XX[a])
        return s.XX[a]
    def diagonal(s):
        """D: P -> P (x) P as {p: {(p1,p2): c}}"""
        A = s.L.A; T, d = s.PT, s.Pd; Q = [(i, j) for i in range(len(T)) for j in range(len(T)) if A[T[i][2]][T[j][1]]]
        def dq(i, j):
            v = {}
            for t, c in d[i].items(): add(v, (t, j), c)
            for t, c in d[j].items(): add(v, (i, t), (-1) ** T[i][0] * c)
            return {q: c for q, c in v.items() if A[T[q[0]][2]][T[q[1]][1]]}
        D = []
        ends = lambda q: (0, T[q[0]][1], T[q[1]][2])
        for p, (g, x, y) in enumerate(T):
            if g == 0: D.append({(p, p): 1}); continue
            rhs = {}
            for t, c in d[p].items():
                for q, e in D[t].items():
                    if s.hom((0, x, y), ends(q)): add(rhs, q, c * e)
            ech = Ech()
            for q in Q:
                if T[q[0]][0] + T[q[1]][0] == g and s.hom((0, x, y), ends(q)):
                    ech.insert({r: c for r, c in dq(*q).items() if s.hom((0, x, y), ends(r))}, {q: 1})
            res, tag = ech.reduce(rhs); assert not res, ('no lift', s.L.rl, p)
            D.append({q: -c % P for q, c in tag.items()})
        return D
    def dHom(s, Y, v, deg):
        """d(f) = d f - (-1)^deg f d on Hom(P., Y), f = {(p, y): c}"""
        T, d = Y; out = {}
        for (p, y), c in v.items():
            for t, e in d[y].items():
                if s.hom(s.PT[p], T[t]): add(out, (p, t), c * e)
            for q in s.Pback[p]:
                if s.hom(s.PT[q], T[y]): add(out, (q, y), -(-1) ** (deg % 2) * c * s.Pd[q][p])
        return out
    def coh(s, Y):
        """{deg: (echelon of the coboundaries, cocycle representatives of a basis)}"""
        if not hasattr(s, 'Pback'):
            s.Pback = [[] for _ in s.PT]
            for q, m in enumerate(s.Pd):
                for t in m: s.Pback[t].append(q)
        T, _ = Y; by = collections.defaultdict(list)
        for p, u in enumerate(s.PT):
            for y, v in enumerate(T):
                if s.hom(u, v): by[u[0] + v[0]].append((p, y))
        B = collections.defaultdict(Ech); Z = {}
        for g in sorted(by):
            e = Ech(); Z[g] = []
            for b in by[g]:
                w = s.dHom(Y, {b: 1}, g); rel = e.insert(w, {b: 1}); B[g + 1].insert(w)
                if rel is not None: Z[g].append(rel)
        out = {}
        for g in Z:
            e = Ech(); e.piv = dict(B[g].piv); reps = []
            for z in Z[g]:
                if e.reduce(z)[0]: e.insert(z); reps.append(z)
            if reps: out[g] = (B[g], reps)
        return out
    def H(s, a):
        if a not in s.hh: s.hh[a] = s.coh(s.X(a))
        return s.hh[a]
    def products(s, a, b):
        L = s.L; Xa, Xb = s.X(a), s.X(b); TT = X.tensor(L, Xa, Xb); idx = {}
        for i, u in enumerate(Xa[0]):
            for j, v in enumerate(Xb[0]):
                if L.A[u[2]][v[1]]: idx[i, j] = len(idx)
        Y, pi = minimise_pi(L, *TT); assert X.check_d2(L, *Y); H = s.coh(Y); out = {}
        for i, (_, F) in s.H(a).items():
            for j, (_, G) in s.H(b).items():
                rows = {}
                FF = [s.rowed(f) for f in F]; GG = [s.rowed(g) for g in G]
                for (k, f), (l, g) in itertools.product(enumerate(FF), enumerate(GG)):
                    v = {}
                    for p, m in enumerate(s.D):
                        for (p1, p2), c in m.items():
                            if p1 in f and p2 in g:
                                sg = -1 if (j * s.PT[p1][0]) % 2 else 1
                                for x1, c1 in f[p1].items():
                                    for x2, c2 in g[p2].items():
                                        q = idx.get((x1, x2))
                                        if q is None or not s.hom(s.PT[p], TT[0][q]): continue
                                        for z, e in pi[q].items():
                                            if s.hom(s.PT[p], Y[0][z]): add(v, (p, z), sg * c * c1 % P * c2 % P * e)
                    assert not s.dHom(Y, v, i + j), ('product is not a cocycle', L.rl, a, b)
                    rows[k, l] = H[i + j][0].reduce(v)[0] if i + j in H else {}      # normal form mod coboundaries
                if i + j not in H: continue
                e = Ech()
                for v in rows.values(): e.insert(v)
                lk = X.rank([{(l,) + z: c for l in range(len(G)) for z, c in rows[k, l].items()} for k in range(len(F))])
                rk = X.rank([{(k,) + z: c for k in range(len(F)) for z, c in rows[k, l].items()} for l in range(len(G))])
                out[i, j] = (len(F), len(G), len(H[i + j][1]), len(e.piv), len(F) - lk, len(G) - rk)
        return out
    @staticmethod
    def rowed(f):
        r = {}
        for (p, x), c in f.items(): r.setdefault(p, {})[x] = c
        return r

def prod(L, M, plant=None):
    R = Ring(L, plant); out = {}
    for a in range(1, M):
        for b in range(a, M - a + 1):
            for (i, j), v in R.products(a, b).items(): out[a, i, b, j] = v
    return out

ROOT = next(z for g in range(2, 400) for z in [pow(g, (P - 1) // 420, P)] if (P - 1) % 420 == 0 and all(pow(z, 420 // q, P) != 1 for q in (2, 3, 5, 7))) if (P - 1) % 420 == 0 else None

def rot(L, m, plant=None):
    """{degree: multiplicities of zeta^e, e = 0..m-1}, zeta = ROOT^(420/m)"""
    T, d = X.sinv(L); A = L.A; N = len(T); nx = [[j for j in range(N) if A[T[i][2]][T[j][1]]] for i in range(N)]; nxs = [set(v) for v in nx]
    deg = [t[0] for t in T]; words = []
    def rec(w):
        if len(w) == m:
            if w[0] in nxs[w[-1]]: words.append(tuple(w))
            return
        for j in nx[w[-1]]:
            if j >= w[0]: rec(w + [j])
    for i in range(N): rec([i])
    def shift(w): return w[1:] + w[:1], (-1 if plant != 'sign' and deg[w[0]] * sum(deg[x] for x in w[1:]) % 2 else 1)
    canon = {}; reps = []; stab = {}
    for w in words:                                            # word = sign * s^j(rep)
        if w in canon: continue
        reps.append(w); v, sg = w, 1; j = 0
        while True:
            if v in canon and canon[v][0] == w: stab[w] = (j, sg); break
            canon[v] = (w, j, sg); v, e = shift(v); sg *= e; j += 1
    z = pow(ROOT, 420 // m, P); by = collections.defaultdict(list); out = collections.defaultdict(lambda: [0] * m)
    D = {}
    for w in reps:
        v = {}; e = 1
        for i, t in enumerate(w):
            for u, c in d[t].items():
                if u in nxs[w[i - 1]] and w[(i + 1) % m] in nxs[u] if m > 1 else u in nxs[u]:
                    q = canon.get(w[:i] + (u,) + w[i + 1:])
                    if q is None: raise AssertionError('word missing')
                    v.setdefault(q, 0); v[q] += e * c
            if deg[t] % 2: e = -e
        D[w] = v; by[sum(deg[t] for t in w)].append(w)
    for ch in range(m):                                        # on the zeta^ch part, s^j(rep) = zeta^(ch j) rep
        zc = pow(z, ch, P); ok = {w: (pow(zc, stab[w][0], P) - stab[w][1]) % P == 0 for w in reps}; rk = {}; dim = {}
        for g, ws in by.items():
            rows = []
            for w in ws:
                if not ok[w]: continue
                r = {}
                for (q, j, sg), c in D[w].items():
                    if ok[q]: add(r, q, c * sg * pow(zc, j, P))
                rows.append(r)
            dim[g] = len(rows); rk[g] = X.rank(rows)
        for g in by:
            h = dim[g] - rk[g] - rk.get(g - 1, 0)
            if h: out[g][ch] = h
    return {g: tuple(out[g]) for g in sorted(out)}

def rots(L, M): return {m: rot(L, m) for m in range(2, M + 1)}
def supertrace_ok(r):
    """for prime m: is the virtual character (even - odd) of the form  c * regular + (+-1) * trivial ?"""
    out = {}
    for m, h in r.items():
        v = [sum((-1) ** (g % 2) * x[e] for g, x in h.items()) for e in range(m)]
        out[m] = v
    return out
def fp(r): return tuple((k, tuple(v.items()) if isinstance(v, dict) else v) for k, v in sorted(r.items()))
def showp(p): return ' '.join(f"({a},{i})x({b},{j}):{v[0]}x{v[1]}->{v[2]} rk{v[3]} lk{v[4]} rk'{v[5]}" for (a, i, b, j), v in sorted(p.items()))
def showr(r): return ' '.join(f"m{m}:" + ','.join(f"{g}^{x}" for g, x in dict(h).items()).replace(' ', '') for m, h in r.items())
def both(L, M, MR): return prod(L, M), rots(L, MR)

def selftest():
    for w in ('2230', '3304000', '33033030', '0040033030', '3040500030'):
        t = time.time(); L = X.alg(w); R = Ring(L); h = X.dims(L, 5)
        u = all({j: v[3] for (i, j), v in R.products(0, b).items() if i == 0} == dict(h[-b]) for b in (1, 2, 3))
        dm = all(tuple((g, len(c[1])) for g, c in sorted(R.H(a).items())) == h[-a] for a in range(1, 5))
        sym = all(R.products(b, a).get((j, i), v)[3:] == (v[3], v[5], v[4]) for a, b in ((1, 2), (2, 1), (1, 3)) for (i, j), v in R.products(a, b).items())
        r = rots(L, 4); dr = all(tuple((g, sum(x)) for g, x in r[m].items()) == h[1 - m] for m in r)
        bad = []
        for pl in ('D',):
            try:
                Q = Ring(L, pl); ok = all({j: v[3] for (i, j), v in Q.products(0, b).items() if i == 0} == dict(h[-b]) for b in (1, 2, 3))
                bad.append('MISSED' if ok else 'caught')
            except AssertionError as e: bad.append('caught')
        try: rs = rot(L, 4, 'sign'); bad.append('caught' if tuple((g, sum(x)) for g, x in rs.items()) != h[-3] else 'MISSED')
        except Exception as e: bad.append('caught')
        print(w, 'unit', u, 'dims', dm, 'commutative', sym, 'rot dims', dr, 'virtual', supertrace_ok(r), 'plants D/sign', bad, '%.1fs' % (time.time() - t), flush=True)

def comps():
    c = {w + '033030': 'C1' for w in '0040 0240 0500 2040 2240 2500'.split()}
    c.update({w: 'C2' for w in '3033040000 3033040002 3033040020 3033040022 3033050000 3033050002'.split()})
    c.update({w: 'C3' for w in '3040500030 3050040030'.split()}); return c

def g47(M, MR):
    from quivermutation import coxeterTables as ct
    keys = ct.lnaKeys(12); mem = sorted(r for r, k in keys.items() if k == keys[(2, 2, 4, 0, 0, 3, 3, 0, 3, 0)]); c = comps(); assert len(mem) == 47
    cl = [collections.defaultdict(collections.Counter) for _ in range(2)]; t = time.time()
    for r in mem:
        for q, v in zip(cl, both(X.LNA(r, 12), M, MR)): q[fp(v)][c.get(X.dig(r), 'B33')] += 1
    for q, sh, nm in zip(cl, (showp, showr), ('PRODUCTS a+b<=%d' % M, 'ROTATION m<=%d' % MR)):
        print(nm, len(q), 'classes %.0fs' % (time.time() - t))
        for h, k in q.items(): print('  ', dict(k), sh(dict(h)))

def verdict(La, Lb, M, MR):
    (p, r), (q, s) = both(La, M, MR), both(Lb, M, MR); h = X.dims(La, 5) == X.dims(Lb, 5)
    nz = sum(v[3] > 0 for v in p.values()), sum(v[3] > 0 for v in q.values())
    return f"h(k>=-4) {'same' if h else 'DIFFER'} | products {'same' if p == q else 'DIFFER'} (nonzero cells {nz[0]},{nz[1]}) | rotation {'same' if r == s else 'DIFFER'} (several-degree m: {[m for m in r if len(r[m]) > 1]})"

def f055(M, MR):
    import experimentalist_zcong as z
    for N in (9, 10, 11, 12):
        for size, a, b, a2 in z.pairs(N):
            print(f"N={N} size={size} {X.dig(a)} {X.dig(b)} CROSS {verdict(X.LNA(a, N), X.LNA(b, N), M, MR)}", flush=True)
            if a2: print(f"      JOIN {X.dig(a2)} {verdict(X.LNA(a, N), X.LNA(a2, N), M, MR)}", flush=True)

def snf(M):
    M = [list(r) for r in M]; out = []
    while M and M[0]:
        nz = [(abs(v), i, j) for i, r in enumerate(M) for j, v in enumerate(r) if v]
        if not nz: return out + [0] * len(M)
        _, i, j = min(nz); p = M[i][j]; clean = True
        for k in range(len(M)):
            if k != i and M[k][j]: f = M[k][j] // p; M[k] = [x - f * y for x, y in zip(M[k], M[i])]; clean &= not M[k][j]
        for l in range(len(M[0])):
            if l != j and M[i][l]:
                f = M[i][l] // p
                for r in M: r[l] -= f * r[j]
                clean &= not M[i][l]
        if not clean: continue
        bad = next((k for k in range(len(M)) if k != i and any(v % p for v in M[k])), None)
        if bad is not None: M[i] = [x + y for x, y in zip(M[i], M[bad])]; continue
        out.append(abs(p)); M = [[v for l, v in enumerate(r) if l != j] for k, r in enumerate(M) if k != i]
    return out

def cand(N, M, MR):
    import experimentalist_zcong as z, numpy as np
    from quivermutation import coxeterTables as ct
    t = time.time(); G = collections.defaultdict(lambda: collections.defaultdict(list)); cache = {}
    for r, k in sorted(ct.lnaKeys(N).items()):
        C = np.array(ct.lnaCartanMatrix(N, r)); S = (C + C.T).tolist(); s = tuple(snf(S))
        pr = (z.signature(S), s)
        if 0 not in s: pr += (str(z.qS(S)),)
        G[k][pr].append(r)
    multi = {k: v for k, v in G.items() if len(v) > 1}
    print(f"N={N}: {len(G)} key groups, {len(multi)} with >= 2 Cartan-level classes {time.time() - t:.0f}s", flush=True)
    for k, v in sorted(multi.items(), key=lambda kv: sum(map(len, kv[1].values()))):
        reps = [m[0] for m in v.values()]
        for (c1, a), (c2, b) in itertools.combinations([(len(m), m[0]) for m in v.values()], 2):
            print(f"N={N} size={sum(map(len, v.values()))} [{c1}] {X.dig(a)} [{c2}] {X.dig(b)} NO-PAIR {verdict(X.LNA(a, N), X.LNA(b, N), M, MR)} {time.time() - t:.0f}s", flush=True)

def sound(N, M, MR, cap):
    """YES side: up to cap members (evenly spaced) of every census orbit (freeMoves.derivedOrbits, every edge a recorded derived
    equivalence) must agree.  NO side: orbits with different keys that share all dimensions h(k,i), 1 - M <= k, but not the finer data."""
    from quivermutation import coxeterTables as ct, freeMoves
    t = time.time(); keys = ct.lnaKeys(N); orb = freeMoves.derivedOrbits(N, free=True, edges=True, doubles=True)[1]
    bad = pairs = nz = 0; F = {}
    for o in orb.values():
        o = sorted(map(tuple, o)); st = max(1, -(-len(o) // cap)); fs = []
        for r in o[::st]:
            p, q = both(X.LNA(r, N), M, MR); fs.append((fp(p), fp(q)))
        pairs += len(fs) - 1; bad += sum(x != fs[0] for x in fs); nz += any(v[3] for _, v in fs[0][0])
        h = tuple(sorted(X.dims(X.LNA(o[0], N), M + 1).items())); F.setdefault(h, {}).setdefault((keys[o[0]], fs[0]), o[0])
    print(f"N={N} M={M} MR={MR}: {len(orb)} census orbits, {pairs} joined pairs compared, disagreements {bad}; orbits with a nonzero product {nz} {time.time() - t:.0f}s", flush=True)
    tie = 0; sp = [0, 0]
    for h, d in F.items():
        for ((k1, (p1, q1)), a), ((k2, (p2, q2)), b) in itertools.combinations(d.items(), 2):
            if k1 == k2: print('  SAME KEY, same h, finer data differ', X.dig(a), X.dig(b)); continue
            tie += 1; sp[0] += p1 != p2; sp[1] += q1 != q2
            if p1 != p2 or q1 != q2: print('  NO beyond h:', X.dig(a), X.dig(b), 'products', p1 != p2, 'rotation', q1 != q2)
    print(f"  different-key pairs with equal h in the window: {tie}; separated by products {sp[0]}, by rotation {sp[1]}", flush=True)

def ties(N):
    """NO power beyond dimensions: one LNA per census orbit, different keys (so not derived equivalent).  For a short window W, pairs
    with equal h(k), k >= -W, are compared on the finer data inside the same window (products a + b <= W, rotation m <= W + 1)."""
    from quivermutation import coxeterTables as ct, freeMoves
    keys = ct.lnaKeys(N); orb = freeMoves.derivedOrbits(N, free=True, edges=True, doubles=True)[1]; D = {}
    for o in orb.values():
        r = min(map(tuple, o)); D[r] = (X.dims(X.LNA(r, N), 5), prod(X.LNA(r, N), 4), rots(X.LNA(r, N), 5))
    for W in (2, 3, 4):
        w = {r: (tuple(h[-k] for k in range(1, W + 1)), {c: v for c, v in p.items() if c[0] + c[2] <= W}, {m: x for m, x in q.items() if m <= W + 1}) for r, (h, p, q) in D.items()}
        T = [(a, b) for a, b in itertools.combinations(sorted(D), 2) if keys[a] != keys[b] and w[a][0] == w[b][0]]
        s1 = [(X.dig(a), X.dig(b)) for a, b in T if w[a][1] != w[b][1]]; s2 = [(X.dig(a), X.dig(b)) for a, b in T if w[a][2] != w[b][2]]
        print(f"N={N} W={W}: {len(D)} orbits, {len(T)} different-key pairs tied on h; tied with a several-degree column "
              f"{sum(any(len(c) > 1 for c in w[a][0]) for a, b in T)}; separated by products {len(s1)} {s1[:3]}, by rotation {len(s2)} {s2[:3]}", flush=True)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'selftest': selftest()
    elif a[0] in ('prod', 'rot'):
        for w in a[2:]:
            t = time.time(); L = X.alg(w)
            print(w, showp(prod(L, int(a[1]))) if a[0] == 'prod' else showr(rots(L, int(a[1]))), '%.1fs' % (time.time() - t), flush=True)
    else: {'g47': g47, 'f055': f055, 'cand': cand, 'sound': sound, 'ties': ties}[a[0]](*map(int, a[1:]))
