"""Round 162 experimentalist (H-032 / T10): twisted Hochschild dimensions h(k,i) = dim HH^i(A, S^k) = dim Hom(1, S^k[i])
of LNAs, S = - (x)^L DA the Serre functor (nu), all k in [1-m, m], over F_p.

Method.  P[x,y] = Ae_x (x) e_yA; e_iAe_j is 0 or 1-dimensional, so Hom(P[x,y], P[x',y']) is a scalar (or 0) and a complex of
projective bimodules is a sparse scalar matrix.  Bardzell's resolution P. of A gives S^-1 = Hom_{A^e}(P., A^e); S^-m is the
tensor power, reduced to a minimal complex after each factor.  Then
    HH^*(A, S^m)     = H^* Hom_{A^e}(S^-m, A)          HH^*(A, S^(1-m)) = H^*(A (x)_{A^e} S^-m)      (1 = S^-1 (x) S).
Checks (asserted): d^2 = 0 (every minimal complex), P. resolves A (homology at every (a,b)), chi(HH^*(S^k)) from K0 = value
computed from the Cartan matrix alone (tr Phi^(k-1), sign as in `chi`), HH^*(A, S^0) = k in degree 0 (E-172), HH^*(A, S^1) = k^n.

usage (repo root):  timeout 10m .venv/bin/python workshop/rounds/162/experimentalist_twhh.py MODE ...
  selftest                fractionally CY controls, planted sign / missing-term errors
  g47 M                   the n = 12 group of 47: 14-class components, 33-class
  f055 M [N ...]          F-055's cross pairs and same-quipu controls (pairs() of round 158)
  sweep N M               every LNA of length N: does h split any Coxeter key group?
  shard N M i s           sweep, LNAs number i mod s; tallies to $TWOUT/N_M_i.json (scratch)     merge N M s   the split groups
  dims M NAME ...         print h of single LNAs
The field: TWP=2 (default 32003).
"""
import sys, os, time, json, collections
import numpy as np
sys.path.insert(0, '.')
P = int(os.environ.get('TWP', '32003'))          # the field F_p

class LNA:
    def __init__(self, rl, n):
        self.n = n; self.rl = tuple(rl)
        rel = sorted((s, s + l) for s, l in enumerate(rl) if l)
        self.rel = [r for r in rel if not any(q != r and r[0] <= q[0] and q[1] <= r[1] for q in rel)]
        self.A = [[x <= y and not any(x <= s and t <= y for s, t in self.rel) for y in range(n)] for x in range(n)]
    def chains(self):
        out = [[(x, x) for x in range(self.n)], [(x, x + 1) for x in range(self.n - 1)]]
        prev = {x: (x, x + 1) for x in range(self.n - 1)}          # x -> (e_{j-1}, e_j)
        while prev:
            nx = {}
            for x, (a, b) in prev.items():
                c = [t for s, t in self.rel if (s == x if b == x + 1 and a == x else a <= s < b)]
                if c: nx[x] = (b, min(c))
            if nx: out.append([(x, e[1]) for x, e in sorted(nx.items())])
            prev = nx
        return out
    def resolution(self):
        """terms (j,x,y), maps {src: {tgt: c}} for d: P_j -> P_{j-1}"""
        ch = self.chains(); T = []; idx = {}
        for j, c in enumerate(ch):
            for (x, y) in c: idx[(j, x, y)] = len(T); T.append((j, x, y))
        d = [dict() for _ in T]
        for (j, x, y), s in idx.items():
            if j == 0: continue
            sub = sorted((u, v) for (u, v) in ch[j - 1] if x <= u and v <= y)
            if j % 2: sub = [z for z in sub if z[0] == x or z[1] == y]; sg = {z: (1 if z[0] == x else -1) for z in sub}
            else: sg = {z: 1 for z in sub}
            for z in sub:
                if self.A[x][z[0]] and self.A[z[1]][y]: d[s][idx[(j - 1,) + z]] = sg[z]
        return T, d

def check_d2(L, T, d):
    A = L.A
    for s in range(len(T)):
        acc = collections.Counter()
        for t, c in d[s].items():
            for u, e in d[t].items(): acc[u] += c * e
        for u, v in acc.items():
            if v % P and A[T[s][1]][T[u][1]] and A[T[u][2]][T[s][2]]: return False
    return True

def rank(rows):
    piv = {}; r = 0
    for row in rows:
        row = {k: v % P for k, v in row.items() if v % P}
        while row:
            k = min(row)
            if k not in piv:
                iv = pow(row[k], -1, P); piv[k] = {a: b * iv % P for a, b in row.items()}; r += 1; break
            f = row[k]
            for a, b in piv[k].items():
                v = (row.get(a, 0) - f * b) % P
                if v: row[a] = v
                else: row.pop(a, None)
    return r

def homology(T, d, alive, step):
    """dims by degree of the 1-dim-per-term complex restricted to alive; d changes degree by step"""
    by = collections.defaultdict(list)
    for s, t in enumerate(T):
        if alive[s]: by[t[0]].append(s)
    rk = {g: rank([{t: c for t, c in d[s].items() if alive[t]} for s in by[g]]) for g in by}
    h = {g: len(by[g]) - rk[g] - rk.get(g - step, 0) for g in by}
    return {g: v for g, v in sorted(h.items()) if v}

def is_resolution(L, T, d):
    A = L.A; n = L.n
    for a in range(n):
        for b in range(n):
            h = homology(T, d, [A[a][t[1]] and A[t[2]][b] for t in T], -1)
            if h != ({0: 1} if A[a][b] else {}): return False
    return True

def minimise(L, T, d):
    A = L.A; back = [set() for _ in T]
    for s, m in enumerate(d):
        for t in m: back[t].add(s)
    dead = [False] * len(T)
    for s in range(len(T)):
        if dead[s]: continue
        t0 = next((t for t, c in d[s].items() if T[t][1:] == T[s][1:]), None)
        if t0 is None: continue
        iv = pow(d[s][t0], -1, P); rs = [(t, c) for t, c in d[s].items() if t != t0]
        for u in list(back[t0]):
            if u == s: continue
            f = d[u][t0] * iv % P; xu, yu = T[u][1:]
            for t, c in rs:
                if not (A[xu][T[t][1]] and A[T[t][2]][yu]): continue
                v = (d[u].get(t, 0) - f * c) % P
                if v: d[u][t] = v; back[t].add(u)
                elif t in d[u]: del d[u][t]; back[t].discard(u)
        for z in (s, t0):
            for t in d[z]: back[t].discard(z)
            for u in back[z]: d[u].pop(z, None)
            d[z] = {}; back[z] = set(); dead[z] = True
    new = {}; TT = []
    for s in range(len(T)):
        if not dead[s]: new[s] = len(TT); TT.append(T[s])
    return TT, [{new[t]: c for t, c in d[s].items()} for s in range(len(T)) if not dead[s]]

def tensor(L, X, Y):
    (T1, d1), (T2, d2) = X, Y; A = L.A; idx = {}; T = []
    for i, (g, a, b) in enumerate(T1):
        for j, (h, c, e) in enumerate(T2):
            if A[b][c]: idx[(i, j)] = len(T); T.append((g + h, a, e))
    d = [dict() for _ in T]
    for (i, j), s in idx.items():
        for i2, c in d1[i].items():
            t = idx.get((i2, j))
            if t is not None: d[s][t] = c % P
        sg = -1 if T1[i][0] % 2 else 1
        for j2, c in d2[j].items():
            t = idx.get((i, j2))
            if t is not None: d[s][t] = sg * c % P
    return T, d

def sinv(L, plant=None):
    T, d = L.resolution()
    if plant == 'sign': s = max(range(len(T)), key=lambda s: T[s][0]); t = min(d[s]); d[s][t] *= -1
    if plant == 'drop': s = max(range(len(T)), key=lambda s: T[s][0]); d[s].pop(min(d[s]))
    if plant is None: assert check_d2(L, T, d) and is_resolution(L, T, d), L.rl
    TT = [(j, y, x) for j, x, y in T]; e = [dict() for _ in T]
    for s, m in enumerate(d):
        for t, c in m.items(): e[t][s] = c
    return TT, e

def chi(L, m, side):
    """Euler characteristic from the Cartan matrix alone: tr of [S]^(k-1) on K0, k = m ('hom') or 1-m ('ten')"""
    C = np.array(L.A, dtype=object) * 1; n = L.n
    Ci = np.array(np.rint(np.linalg.inv(C.astype(float))), dtype=object).astype(int).astype(object)
    Sm = Ci.dot(C.T); Si = Ci.T.dot(C); M = np.eye(n, dtype=int).astype(object)
    for _ in range(m - 1 if side == 'hom' else m): M = M.dot(Sm if side == 'hom' else Si)
    return sum(M[i, i] for i in range(n))

def powers(L, M, cap=60000):
    E = sinv(L); X = E
    for m in range(1, M + 1):
        if m > 1:
            X = minimise(L, *tensor(L, E, X))
            if len(X[0]) > cap: return
        assert len(X[0]) > 4000 or check_d2(L, *X), (L.rl, m)
        yield m, X

def dims(L, M):
    """{k: ((i, dim), ...)}, k = 1-M .. M"""
    A = L.A; out = {}
    for m, (T, d) in powers(L, M):
        dr = [dict() for _ in T]
        for s, r in enumerate(d):
            for t, c in r.items(): dr[t][s] = c
        hom = homology([(-g, x, y) for g, x, y in T], dr, [A[x][y] for g, x, y in T], 1)
        ten = homology(T, d, [A[y][x] for g, x, y in T], 1)
        for h, side in ((hom, 'hom'), (ten, 'ten')):
            assert sum((-1) ** (g % 2) * v for g, v in h.items()) == chi(L, m, side), (L.rl, m, side, h, chi(L, m, side))
        out.setdefault(m, tuple(sorted(hom.items()))); 
        k = 1 - m; t = tuple(sorted(ten.items())); out[k] = t
    assert out[0] == ((0, 1),) and out[1] == ((0, L.n),), (L.rl, out[0], out[1])
    return out

def dig(r): return ''.join(map(str, r))
def alg(s, n=None): r = [int(c) for c in s]; return LNA(r, n or len(r) + 2)
def firstdiff(a, b): return sorted((k for k in a if k in b and a[k] != b[k]), key=abs)
def show(h): return ' '.join(f"{k}:" + ','.join(f"{i}^{v}" for i, v in h[k]) for k in sorted(h))

def selftest():
    for n in (3, 5, 7):                       # A_n: S^(n+1) = [n-1]
        h = dims(LNA([0] * (n - 2), n), 2 * n + 3)
        ok = all(tuple((i - (n - 1), v) for i, v in h[k + n + 1]) != () or not h[k] for k in h if k + n + 1 in h)
        per = all(tuple((i + (n - 1), v) for i, v in h[k + n + 1]) == h[k] for k in h if k + n + 1 in h)
        print('A_%d S^(n+1) = [n-1] seen in h:' % n, per, show({k: h[k] for k in h if abs(k) < 4}))
    for s in ('2230', '3304000', '33033030'):
        L = alg(s)
        for pl in ('sign', 'drop'):
            E = sinv(L, pl); d2 = check_d2(L, *E); r = 'd2 ok'
            try:
                X = E
                for m in range(2, 4): X = minimise(L, *tensor(L, E, X)); d2 = d2 and check_d2(L, *X)
            except Exception as e: r = repr(e)
            print('planted', pl, s, 'caught by d^2:', not d2)

def g47(M):
    from quivermutation import coxeterTables as ct
    keys = ct.lnaKeys(12); kk = keys[(2, 2, 4, 0, 0, 3, 3, 0, 3, 0)]; mem = sorted(r for r, k in keys.items() if k == kk)
    comp = {}
    for i, c in enumerate(('0040 0240 0500 2040 2240 2500', '', '3040500030 3050040030')):
        for w in c.split(): comp[w + ('033030' if len(w) == 4 else '')] = 'C%d' % (i + 1)
    for w in '3033040000 3033040002 3033040020 3033040022 3033050000 3033050002'.split(): comp[w] = 'C2'
    assert len(mem) == 47 and all(tuple(map(int, w)) in mem for w in comp) and len(comp) == 14
    H = {}; t = time.time()
    for r in mem: H[r] = dims(LNA(r, 12), M)
    cl = collections.defaultdict(collections.Counter)
    for r in mem: cl[tuple(sorted(H[r].items()))][comp.get(dig(r), 'B33')] += 1
    print('group 47, M =', M, ':', len(cl), 'distinct h-vectors', '%.0fs' % (time.time() - t))
    for h, c in cl.items(): print('  ', dict(c), show(dict(h)))

def f055(M, Ns):
    sys.path.insert(0, 'workshop/rounds/158'); import experimentalist_zcong as z
    for N in Ns:
        for size, a, b, a2 in z.pairs(N):
            t = time.time(); m = M
            ha, hb = dims(LNA(a, N), m), dims(LNA(b, N), m); hc = dims(LNA(a2, N), m) if a2 else None
            conc = all(len(v) <= 1 for k, v in ha.items())
            print(f"N={N} size={size} {dig(a)} {dig(b)} ctrl {dig(a2) if a2 else '-'} CROSS differ at k={firstdiff(ha, hb)} "
                  f"CTRL differ at k={firstdiff(ha, hc) if hc else '-'} one-degree={conc} kmax={max(ha)} {time.time() - t:.0f}s", flush=True)

def sweep(N, M):
    from quivermutation import coxeterTables as ct
    G = collections.defaultdict(list); t = time.time()
    for r, k in ct.lnaKeys(N).items(): G[k].append(r)
    split = 0; seen = collections.Counter(); pairs = 0
    for k, v in sorted(G.items(), key=lambda kv: len(kv[1])):
        c = collections.defaultdict(list)
        for r in v: c[tuple(sorted(dims(LNA(r, N), M).items()))].append(r)
        seen[len(c)] += 1
        if len(c) > 1:
            split += 1; hs = list(c); print('  SPLIT size', len(v), [(len(x), dig(x[0])) for x in c.values()], 'at k', firstdiff(dict(hs[0]), dict(hs[1])), flush=True)
    print(f"N={N} M={M}: {len(G)} key groups ({sum(len(v) > 1 for v in G.values())} with >= 2 members), {sum(map(len, G.values()))} LNAs, groups split by h: {split} {time.time() - t:.0f}s", flush=True)

def shard(N, M, i, s):
    from quivermutation import coxeterTables as ct
    out = {}
    for r, k in sorted(ct.lnaKeys(N).items())[i::s]:
        e = out.setdefault(repr(k) + '|' + show(dims(LNA(r, N), M)), [0, dig(r)]); e[0] += 1
    json.dump(out, open(f"{os.environ['TWOUT']}/{N}_{M}_{i}.json", 'w'))

def merge(N, M, s):
    G = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 'z']))
    for i in range(s):
        for key, (c, r) in json.load(open(f"{os.environ['TWOUT']}/{N}_{M}_{i}.json")).items():
            k, h = key.split('|'); e = G[k][h]; e[0] += c; e[1] = min(e[1], r)
    print(f"N={N} M={M} p={P}: {len(G)} key groups, {sum(e[0] for v in G.values() for e in v.values())} LNAs, groups split by h: {sum(len(v) > 1 for v in G.values())}")
    for k, v in sorted(G.items(), key=lambda kv: sum(e[0] for e in kv[1].values())):
        if len(v) > 1:
            print('SPLIT size', sum(e[0] for e in v.values()), 'key', k)
            for h, e in sorted(v.items(), key=lambda t: -t[1][0]): print('   ', e[0], 'LNAs, first', e[1], ' h:', h)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'selftest': selftest()
    elif a[0] == 'g47': g47(int(a[1]))
    elif a[0] == 'f055': f055(int(a[1]), [int(x) for x in a[2:]] or [9, 10, 11, 12])
    elif a[0] == 'sweep': sweep(int(a[1]), int(a[2]))
    elif a[0] == 'shard': shard(*map(int, a[1:]))
    elif a[0] == 'merge': merge(*map(int, a[1:]))
    elif a[0] == 'dims':
        for w in a[2:]: print(w, show(dims(alg(w), int(a[1]))))
