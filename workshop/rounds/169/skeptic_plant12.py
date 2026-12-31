"""Round 169 (skeptic), T10 / F-057: planted non-tilting steps at n = 12 through the library's Coxeter-key guard.

modes (repository root, .venv/bin/python -W ignore workshop/rounds/169/skeptic_plant12.py ...):
  census N SEED SECS [LEN [GROUP]]  random F/R walks of gate-admitted J = 0 steps (length <= LEN, default 14) from random LNAs of length N.
      At each node EVERY gate-admitted step (F, and R = F on the opposite algebra) with J != 0 is a plant: a parent inside the LNA's
      class, one non-tilting step.  J by own code (`jdim`, dimensions over F_P), not `isTiltingAtVertex`.  Each plant is handed to
      `search.mutationSearchDepthFirst(node, 1, baseKey = key of the starting LNA)` three times: defaults, coxeterGuard = False,
      refuseNonTilting = True; the verdict is whether the visitor sees the child.  About 1 in 20 of the J = 0 steps walked is judged too (the YES control);
      the same share of J values is compared with `isTiltingAtVertex`.
      Writes skeptic_census_N_SEED.jsonl (the key-kept plants, with parent).
      A sixth argument i starts in the i-th key group of `split` only (-1: any of them).
  split N   key groups split by SNF(C + C^T).
  known     the two recorded n = 12 exits (E-323: 0040033030 . F3 R9 F3, step F3; E-379: 4 recorded paths), same three walks.
  sum N     adds up the census files.  hom FILE...  round 129's Hom-complex test on every distinct key-kept plant in the files.
Own code: `cart` (dims of e_i A e_j by linear algebra mod P on u r v), `key` (Faddeev-LeVerrier on -C^-T C), `snf`,
`bat` = Smith forms of C + kC^T, k = 1..5, -1..-4 (all invariant under Z-congruence of C, hence derived invariants).
"""
import sys, json, copy, random, time, glob, collections, warnings, io, contextlib
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/129')
warnings.simplefilter('ignore')
from fractions import Fraction
from quivermutation import search, mutation, reduction, procedure, pathAlgebra, invariants, arrowPaths as ap, nakayama as nk
P = 1000003; KS = (1, 2, 3, 4, 5, -1, -2, -3, -4); HERE = 'workshop/rounds/169/'

# ---------- own linear algebra ----------
def rankp(rows):
    piv = {}
    for r in rows:
        r = {k: v % P for k, v in r.items() if v % P}
        while r:
            h = min(r)
            if h not in piv:
                i = pow(r[h], P - 2, P); piv[h] = {k: v * i % P for k, v in r.items()}; break
            f = r[h]
            for k, v in piv[h].items():
                w = (r.get(k, 0) - f * v) % P
                if w: r[k] = w
                else: r.pop(k, None)
    return len(piv)

class Alg:
    """paths and ideal of an acyclic quiver with relations, rebuilt from arrows and relations only."""
    def __init__(s, A):
        s.V = sorted(A.quiver.nodes); s.out = {v: [] for v in s.V}
        for e in A.quiver.edges(keys=True): s.out[e[0]].append(tuple(e))
        s.R = [{tuple(tuple(a) for a in p): int(Fraction(c).numerator) * pow(int(Fraction(c).denominator), P - 2, P) for p, c in r.items()}
               for r in procedure.relationsFrom(A)]
        s.paths = collections.defaultdict(list)
        for v in s.V: s._walk(v, v, ())
    def _walk(s, a, v, p):
        s.paths[a, v].append(p)
        for e in s.out[v]: s._walk(a, e[1], p + (e,))
    def ideal(s, i, j):
        g = []
        for r in s.R:
            q = next(iter(r)); a, b = q[0][0], q[-1][1]
            g += [{u + p + w: c for p, c in r.items()} for u in s.paths.get((i, a), ()) for w in s.paths.get((b, j), ())]
        return g
    def cart(s):
        return [[len(s.paths.get((i, j), ())) - rankp(s.ideal(i, j)) for j in s.V] for i in s.V]
    def jdim(s, v):
        """sum over i != v of dim ker(e_i A e_v -> prod_beta e_i A e_t): dim{x : x beta in I, all beta} - dim I(i, v)."""
        tot = 0
        if not hasattr(s, 'C'): s.C = s.cart()
        c = s.V.index(v)
        for n, i in enumerate(s.V):
            if s.C[n][c] < 2: continue          # dim <= 1 at a gate-admitted vertex has kernel 0 (E-338)
            ps = s.paths.get((i, v), ())
            if i == v or not ps: continue
            iv = rankp(s.ideal(i, v))
            if len(ps) == iv: continue
            rel = [{(b, p): c for p, c in g.items()} for b in s.out[v] for g in s.ideal(i, b[1])]
            mul = [{(b, p + (b,)): 1 for b in s.out[v]} for p in ps]
            r0 = rankp(rel); tot += len(ps) - (rankp(rel + mul) - r0) - iv
        return tot

def inv_int(M):
    n = len(M); A = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c]); A[c], A[p] = A[p], A[c]
        d = A[c][c]; A[c] = [x / d for x in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    R = [r[n:] for r in A]; assert all(x.denominator == 1 for r in R for x in r); return [[int(x) for x in r] for r in R]
def mm(A, B): return [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
def key(C):
    n = len(C); T = [list(r) for r in zip(*C)]; F = [[-x for x in r] for r in mm(inv_int(T), C)]
    M = [[int(i == j) for j in range(n)] for i in range(n)]; c = [1]
    for k in range(1, n + 1):
        N = mm(F, M); t = -sum(N[i][i] for i in range(n)); assert t % k == 0; t //= k; c.append(t)
        M = [[N[i][j] + (t if i == j else 0) for j in range(n)] for i in range(n)]
    return tuple(c)
def snf(M):
    M = [r[:] for r in M]; n = len(M); d = []
    for t in range(n):
        while True:
            e = [(abs(M[i][j]), i, j) for i in range(t, n) for j in range(t, n) if M[i][j]]
            if not e: return tuple(d + [0] * (n - t))
            a, i, j = min(e); M[t], M[i] = M[i], M[t]
            for r in M: r[t], r[j] = r[j], r[t]
            p = M[t][t]; ok = True
            for i in range(t + 1, n):
                q = M[i][t] // p
                if q: M[i] = [x - q * y for x, y in zip(M[i], M[t])]
                ok &= not M[i][t]
            for j in range(t + 1, n):
                q = M[t][j] // p
                if q:
                    for r in M: r[j] -= q * r[t]
                ok &= not M[t][j]
            if not ok: continue
            bad = next((i for i in range(t + 1, n) if any(x % p for x in M[i][t + 1:])), None)
            if bad is None: d.append(abs(p)); break
            M[t] = [x + y for x, y in zip(M[t], M[bad])]
    return tuple(d)
def bat(C):
    n = len(C); return [snf([[C[i][j] + k * C[j][i] for j in range(n)] for i in range(n)]) for k in KS]

# ---------- the library walk as the judge ----------
def seen(A, k, base, **kw):
    """does the library's depth-1 walk from A enter the child at vertex k?"""
    got = []
    with contextlib.redirect_stdout(io.StringIO()):
        search.mutationSearchDepthFirst(copy.deepcopy(A), 1, printOutput=False, baseKey=base,
                                        visitor=lambda B, p: got.append((tuple(p), copy.deepcopy(B))), **kw)
    return {p[0]: B for p, B in got if p}
def op(A): return pathAlgebra.dualPathAlgebra(A)
def ser(A):
    return dict(arrows=sorted([list(e) for e in A.quiver.edges(keys=True)]),
                rels=[[[list(map(list, p)), int(c)] for p, c in r.items()] for r in procedure.relationsFrom(A)])
def judge(node, v, base, J, tally, rec, lna, path):
    """node: parent (already opposite for an R step); one gate-admitted vertex v, own J given."""
    g, n, t = (seen(node, v, base, **kw) for kw in ({}, dict(coxeterGuard=False), dict(refuseNonTilting=True)))
    if v not in n: tally['%s: illegal child or cyclic start' % ('J=0' if not J else 'J!=0')] += 1; return None
    ch = n[v]; cyc = search.hasOrientedCycle(ch); lab = 'J!=0' if J else 'J=0'
    if cyc: tally[lab + ': cyclic child, guard ' + ('admits' if v in g else 'refuses')] += 1; return None
    C0, C1 = Alg(node).cart(), Alg(ch).cart(); moved = key(C0) != key(C1); cross = bat(C0) != bat(C1)
    assert key(C0)[:] == tuple(base[::-1]) or key(C0) == tuple(base), 'parent left the key'
    k = '%s: guard %s | own key %s | battery %s | refuseNonTilting %s' % (lab, 'ADMITS' if v in g else 'refuses',
        'moved' if moved else 'kept', 'changed' if cross else 'same', 'admits' if v in t else 'refuses')
    tally[k] += 1
    if v in g and J: rec.append(dict(lna=lna, path=path, v=v, J=J, cross=cross, s0=snf_t(C0), s1=snf_t(C1), key=list(base), parent=ser(node)))
    return ch
def snf_t(C): return list(bat(C)[0][-3:])

def child(A, v):
    raw = mutation.quiverMutationAtVertex(A, v)
    if any(ap.isIllegalRelation(raw.quiver, r) for r in procedure.relationsFrom(raw)): return None
    ch = reduction.reducePathAlgebra(raw); return None if search.hasOrientedCycle(ch) else ch

def split(N):
    """the key groups of LNAs of length N (digit strings) on which the battery is not constant -> skeptic_split_N.json"""
    G = collections.defaultdict(lambda: collections.defaultdict(list)); t0 = time.time()
    for x in nk.LinearNakayamaAlgebra.allOfLength(N):
        name = x.className()
        if len(name) != N - 2: continue
        end = [N + 1] * (N + 2)                                # end[i]: first j with path i ~> j zero
        for i, c in enumerate(name, 1):
            if c != '0': end[i] = i + int(c)
        for i in range(N, 0, -1): end[i] = min(end[i], end[i + 1])
        C = [[int(i <= j < end[i]) for j in range(1, N + 1)] for i in range(1, N + 1)]
        G[key(C)][repr(snf([[C[i][j] + C[j][i] for j in range(N)] for i in range(N)]))].append(name)
    S = sorted([sorted(g.items()) for g in G.values() if len(g) > 1], key=lambda g: -sum(len(m) for _, m in g))
    json.dump(S, open(HERE + 'skeptic_split_%d.json' % N, 'w'))
    print(N, 'LNAs', sum(len(m) for g in G.values() for m in g.values()), 'keys', len(G), 'split by SNF(C + C^T):', len(S), '%.0f s' % (time.time() - t0))
    for g in S: print('  ', sum(len(m) for _, m in g), [(t[-12:], len(m)) for t, m in g])

def census(N, seed, secs, L=14, only=None):
    """only = i: start in the i-th split key group (skeptic_split_N.json), all of them for i = -1"""
    rnd = random.Random(seed); t0 = time.time(); T = collections.Counter(); rec = []; nodes = set(); dist = set()
    allL = [x.className() if callable(getattr(x, 'className', None)) else x for x in nk.LinearNakayamaAlgebra.allOfLength(N)]
    if only is not None:
        S = json.load(open(HERE + 'skeptic_split_%d.json' % N)); allL = [m for g in (S if only < 0 else [S[only]]) for _, ms in g for m in ms]
    walks = 0; keys = set(); deep = collections.Counter()
    while time.time() - t0 < secs:
        name = rnd.choice(allL)
        while len(name) != N - 2: name = rnd.choice(allL)      # a relation of >= 10 arrows has no digit string: not sampled
        A = nk.LinearNakayamaAlgebra.fromClassName(name); base = invariants.coxeterKey(A); path = []; walks += 1
        for d in range(L + 1):
            if time.time() - t0 > secs: break
            sig = repr(ser(A)); fresh = sig not in nodes; nodes.add(sig); good = []
            for side, X in (('F', A), ('R', op(A))):
                a = Alg(X)
                for v in a.V:
                    if not a.out[v] or not mutation.mutationIsPossibleAtVertex(X, v): continue
                    J = a.jdim(v)
                    if J or rnd.random() < .05: T['own J compared with isTiltingAtVertex'] += 1
                    else: good.append((side, X, v)); continue
                    if (J == 0) != mutation.isTiltingAtVertex(X, v): T['DISAGREE own J vs isTiltingAtVertex'] += 1
                    if J == 0: good.append((side, X, v))
                    elif fresh:
                        m = len(rec); judge(X, v, base, J, T, rec, name, path + [side + str(v)]); dist.add((sig, side, v)); deep[d] += 1
            if not good or d == L: break
            side, X, v = rnd.choice(good); ch = judge(X, v, base, 0, T, rec, name, path + [side + str(v)]) if rnd.random() < .05 else child(X, v); T['J=0 steps walked'] += 1
            if ch is None: break
            keys.add(tuple(base)); path.append(side + str(v)); A = ch if side == 'F' else op(ch)
    out = dict(N=N, seed=seed, secs=round(time.time() - t0), walks=walks, nodes=len(nodes), plants=len(dist), keys=len(keys), tally=T, by_depth=deep)
    with open(HERE + 'skeptic_census_%d_%d.jsonl' % (N, seed), 'w') as f:
        f.write(json.dumps(out) + '\n'); [f.write(json.dumps(r) + '\n') for r in rec]
    show(out)
def show(o):
    print({k: o[k] for k in o if k not in ('tally',)}); [print('  %7d  %s' % (c, k)) for k, c in sorted(o['tally'].items())]

def known():
    J323 = [('0040033030', '', 'F3 R9 F3 F3')]
    paths = {(r['name'], r['side'], ' '.join(r['path'])) for r in map(json.loads, open('workshop/rounds/149/toolsmith_exit_paths.jsonl'))}
    for name, side, p in J323 + sorted(paths):
        A = nk.LinearNakayamaAlgebra.fromClassName(name); A = op(A) if side == 'dual' else A; base = invariants.coxeterKey(A); T = collections.Counter(); rec = []
        for i, s in enumerate(p.split()):
            v = int(s[1:]); X = A if s[0] == 'F' else op(A); assert mutation.mutationIsPossibleAtVertex(X, v)
            ch = judge(X, v, base, Alg(X).jdim(v), T, rec, name, p); A = ch if s[0] == 'F' else op(ch)
        print(name, side, p); show(dict(tally=T)); [print('    exit J = %d SNF tail %s -> %s' % (r['J'], r['s0'], r['s1'])) for r in rec]

def total(N):
    T = collections.Counter(); S = collections.Counter(); D = collections.Counter(); R = {}
    for f in sorted(glob.glob(HERE + 'skeptic_census_%d_*.jsonl' % N)):
        L = [json.loads(x) for x in open(f)]; T.update(L[0]['tally']); S.update({k: L[0][k] for k in ('walks', 'nodes', 'plants')}); D.update(L[0]['by_depth'])
        for r in L[1:]: R[json.dumps([r['parent'], r['v']])] = r
    print('sum over files', dict(S), 'plants by parent depth', dict(sorted(D.items(), key=lambda x: int(x[0])))); show(dict(tally=T))
    print('distinct key-kept plants %d, battery changed %d, on %d LNAs, %d keys' % (len(R), sum(r['cross'] for r in R.values()),
          len({r['lna'] for r in R.values()}), len({tuple(r['key']) for r in R.values()})))
    print(collections.Counter((tuple(r['s0']), tuple(r['s1']), r['J']) for r in R.values()))
    return R
def hom(N):
    import theorist_jsilt as TJ
    R = total(N); c = collections.Counter()
    for r in R.values():
        A = TJ.deser(r['parent']); res = TJ.test(A, r['v'], TJ.child_of(A, r['v'])); c[repr(res)[:400]] += 1
    [print(n, k) for k, n in c.most_common(12)]

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'census': census(int(a[1]), int(a[2]), float(a[3]), *(map(int, a[4:6])))
    elif a[0] == 'split': split(int(a[1]))
    elif a[0] == 'known': known()
    elif a[0] == 'sum': total(int(a[1]))
    elif a[0] == 'hom': hom(int(a[1]))
