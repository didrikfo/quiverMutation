"""Round 159 (theorist), F-056 non-author re-derivation: is every step T -> T' of every shortest E-287/E-289 path B_n -> A_n
(n = 5, 6, 7) an irreducible silting mutation in the sense of Aihara-Iyama 1009.3370v3 Def 2.30 / 2.34 *by construction*?

Constructive test (no Prop 2.36, no Thm 2.35, no completeness of the object list, no D^b(B_n) ~ D^b(kD_n)):
  T = D + U, T' = D + y.  LEFT step (T > T'): build a left add(D)-approximation f: U -> D' from explicit chain maps (a basis of
  Hom_K(U, D_j) modulo maps factoring through the other D_k, i.e. a minimal one), CHECK it is an approximation (precomposition
  Hom(D', D_j) -> Hom(U, D_j) onto, all j), form C = cone(f) and CHECK C ~ y: dim End_K(C) = 1 and maps phi: y -> C, psi: C -> y with
  psi o phi not null-homotopic (End y = k, so y is a summand of the indecomposable C).  Then T' = mu^+_U(T) by Def 2.30 (#ind = 1:
  irreducible, Def 2.34) and T' is silting by Thm 2.31.  RIGHT step (T' > T): dually, right approximation g: D' -> U, C = cone(g),
  CHECK C ~ y[1] (triangle y -> D' -> U -> y[1]), so T' = mu^-_U(T).
Controls (must say NO): (a) the planted composites T0 -> T2 (two same-slot same-direction depth-1 steps, as E-328's control 2);
  (b) every path step tested in the WRONG direction; (c) every path step with y replaced by y[2] (same K0 class).
Usage: theorist_mutcheck.py n      (repository root; n = 5, 6, 7)"""
import sys, json, os, time, itertools
sys.path.insert(0, '.')
from fractions import Fraction
G = {'__name__': 'tt'}
exec(open('workshop/rounds/107/toolsmith_tiltsearch.py').read().split("print('== algebra check on hits")[0], G)
import numpy as np
Bn, An, Alg, deser, shiftC, chainMaps, cone, minimize, dsq, homdim, klassC = (G[k] for k in
    'Bn An Alg deser shiftC chainMaps cone minimize dsq homdim klassC'.split())
homotopyImage, flat, compose, perm_canon_eq = G['homotopyImage'], G['flat'], G['compose'], G['perm_canon_eq']
from quivermutation import invariants

n = int(sys.argv[1]); W = 7; t0 = time.time()
A = Alg(Bn(n))
f = 'workshop/rounds/107/toolsmith_objs_%d.json' % n
if not os.path.exists(f): f = 'workshop/rounds/109/toolsmith_objs_%d.json' % n
objs = [deser(S) for S in json.load(open(f))]; N = len(objs); J = 14
h = [[{j: homdim(A, objs[r], shiftC(objs[s], j), 0) for j in range(-J, J + 1)} for s in range(N)] for r in range(N)]
cls = [np.array(klassC(X, n)) for X in objs]
def hom(x, y, m=0):
    (r, a), (s, b) = x, y; j = b - a + m
    return h[r][s][j] if -J <= j <= J else 0
NONZ = [m for m in range(-2 * W - 2, 2 * W + 3) if m != 0]
cpc = {}
def cp(x, y):
    if (x, y) not in cpc: cpc[(x, y)] = all(hom(x, y, m) == 0 and hom(y, x, m) == 0 for m in NONZ)
    return cpc[(x, y)]
selfok = lambda x: all(hom(x, x, m) == 0 for m in range(-8, 9) if m != 0) and hom(x, x, 0) == 1
klass = lambda x: ((-1) ** x[1]) * cls[x[0]]
unimod = lambda T: abs(round(np.linalg.det(np.array([klass(x) for x in T])))) == 1
geq = lambda S, T: all(hom(x, y, m) == 0 for x in S for y in T for m in range(1, 2 * W + 3))
cxof = lambda x: shiftC(objs[x[0]], x[1])

# ---------------- linear algebra on chain maps modulo homotopy
class Span:
    """incremental row echelon over Q on dict vectors."""
    def __init__(self): self.piv = {}
    def reduce(self, v):
        v = {k: Fraction(x) for k, x in v.items() if x}
        while v:
            k = min(v)
            if k not in self.piv: return v
            c = v[k]
            for u, x in self.piv[k].items(): v[u] = v.get(u, 0) - c * x
            v = {u: x for u, x in v.items() if x}
        return v
    def add(self, v):
        v = self.reduce(v)
        if not v: return False
        k = min(v); c = v[k]; self.piv[k] = {u: x / c for u, x in v.items()}; return True
def homotopies(X, Y):
    S = Span()
    for g in homotopyImage(A, X, Y): S.add(flat(g))
    return S
def homBasis(X, Y):
    """chain maps X -> Y representing a basis of Hom_K(X, Y)."""
    S = homotopies(X, Y); out = []
    for g in chainMaps(A, X, Y):
        if S.add(flat(g)): out.append(g)
    return out
def dsum(Xs):
    layers, d, offs = {}, {}, []
    for X in Xs:
        off = {k: len(layers.get(k, [])) for k in set(X[0]) | set(layers)}
        offs.append(off)
        for k, v in X[0].items(): layers.setdefault(k, []).extend(v)
        for k, m in X[1].items():
            for (a, b), c in m.items(): d.setdefault(k, {})[(off.get(k, 0) + a, off.get(k + 1, 0) + b)] = dict(c)
    return (layers, d), offs
def offset(offs, i, k): return offs[i].get(k, 0)

def approx(U, Ds, side):
    """minimal left (side='L': U -> D') or right ('R': D' -> U) add(Ds)-approximation; returns (list of (j, map)), ok-flag."""
    if side == 'L': H = [homBasis(U, Dj) for Dj in Ds]
    else: H = [homBasis(Dj, U) for Dj in Ds]
    chosen = []
    for j, Dj in enumerate(Ds):
        S = homotopies(U, Dj) if side == 'L' else homotopies(Dj, U)
        for k, Dk in enumerate(Ds):
            if k == j: continue
            if side == 'L':
                for hk in H[k]:
                    for g in homBasis(Dk, Dj): S.add(flat(compose(A, U, Dk, Dj, hk, g)))
            else:
                for hk in H[k]:
                    for g in homBasis(Dj, Dk): S.add(flat(compose(A, Dj, Dk, U, g, hk)))
        for hj in H[j]:
            if S.add(flat(hj)): chosen.append((j, hj))
    # approximation check: every map U -> D_j (resp. D_j -> U) factors through the chosen ones
    ok = True
    for j, Dj in enumerate(Ds):
        S = homotopies(U, Dj) if side == 'L' else homotopies(Dj, U)
        base = len(S.piv)
        for (k, fk) in chosen:
            Dk = Ds[k]
            gs = homBasis(Dk, Dj) if side == 'L' else homBasis(Dj, Dk)
            for g in gs:
                S.add(flat(compose(A, U, Dk, Dj, fk, g) if side == 'L' else compose(A, Dj, Dk, U, g, fk)))
        if len(S.piv) - base != len(H[j]): ok = False
    return chosen, ok

def build_map(U, Ds, chosen, side):
    Dp, offs = dsum([Ds[j] for j, _ in chosen]); F = {}
    for i, (j, g) in enumerate(chosen):
        for k, m in g.items():
            for (a, b), c in m.items():
                if side == 'L': F.setdefault(k, {})[(a, offset(offs, i, k) + b)] = dict(c)
                else: F.setdefault(k, {})[(offset(offs, i, k) + a, b)] = dict(c)
    return Dp, F

def iso(X, Y):
    """X ~ Y in K^b(proj), given End(Y) = k: End(X) 1-dim and psi o phi not null-homotopic for some phi: Y->X, psi: X->Y."""
    if homdim(A, X, X, 0) != 1: return False
    P, Q = homBasis(Y, X), homBasis(X, Y)
    if not P or not Q: return False
    S = homotopies(Y, Y)
    return any(S.reduce(flat(compose(A, Y, X, Y, p, q))) for p in P for q in Q)

def is_mutation(T, T2, side):
    """True iff T2 = mu^+_U(T) (side 'L') or mu^-_U(T) (side 'R') by explicit triangle; returns (bool, info)."""
    D = [x for x in T if x in T2]; U = [x for x in T if x not in T2][0]; y = [x for x in T2 if x not in T][0]
    Uc, Ds = cxof(U), [cxof(x) for x in D]
    chosen, ok = approx(Uc, Ds, side)
    if not ok: return False, 'not an approximation'
    Dp, F = build_map(Uc, Ds, chosen, side)
    C = cone(A, Uc, Dp, F) if side == 'L' else cone(A, Dp, Uc, F)
    if not dsq(A, C): return False, 'd^2 != 0'
    C = minimize(A, C)
    target = cxof(y) if side == 'L' else shiftC(cxof(y), 1)
    mult = {}
    for j, _ in chosen: mult[D[j]] = mult.get(D[j], 0) + 1
    return iso(C, target), 'D\'=' + '+'.join('%s^%d' % (x, m) for x, m in sorted(mult.items()))

# ---------------- shortest paths (own BFS, same exchange rule as E-287: n summands, pairwise compatible, unimodular)
P = {}
for r, X in enumerate(objs):
    if len(X[0]) == 1 and len(X[0][0]) == 1: P[X[0][0][0]] = (r, 0)
T0 = tuple(P[i] for i in range(1, n + 1))
allz = [(r, a) for r in range(N) for a in range(-W, W + 1)]
CA = np.array(invariants.cartanMatrix(An(n), exact=True).tolist(), dtype=int)
def isA(T):
    M = np.array([[hom(x, y) for y in T] for x in T])
    return perm_canon_eq(M, CA) or perm_canon_eq(M.T, CA)
def nbrs(T):
    out = []
    for i, U in enumerate(T):
        rest = [x for x in T if x != U]
        for y in allz:
            if y == U or y in rest or not selfok(y): continue
            if all(cp(y, x) for x in rest):
                T2 = T[:i] + (y,) + T[i + 1:]
                if unimod(T2): out.append((i, T2))
    return out
key = frozenset
layers = [{key(T0): T0}]; seen = {key(T0)}; parents = {key(T0): []}
for dpt in range(1, 7):
    new = {}
    for ks, T in layers[-1].items():
        for i, T2 in nbrs(T):
            k2 = key(T2)
            if k2 in seen: continue
            new.setdefault(k2, T2); parents.setdefault(k2, []).append((ks, T, T2))
    seen |= set(new); layers.append(new)
    hits = [k for k in new if isA(new[k])]
    if hits: break
def paths(k):
    if not parents[k]: return [[]]
    return [p + [(T, T2)] for pk, T, T2 in parents[k] for p in paths(pk)]
allp = [p for k in hits for p in paths(k)]
steps = {}
for p in allp:
    for T, T2 in p: steps[(key(T), key(T2))] = (T, T2)
print('n %d: %d objects; first A_n hits at depth %d: %d nodes, %d shortest paths, %d distinct steps [%.0fs]'
      % (n, N, dpt, len(hits), len(allp), len(steps), time.time() - t0)); sys.stdout.flush()

# ---------------- the test on every distinct step
res = {}
for (a, b), (T, T2) in sorted(steps.items(), key=lambda kv: (sorted(kv[0][0]), sorted(kv[0][1]))):
    l, r = geq(T, T2), geq(T2, T)
    side = 'L' if l and not r else ('R' if r and not l else None)
    U = [x for x in T if x not in T2][0]; y = [x for x in T2 if x not in T][0]
    ok, info = is_mutation(T, T2, side) if side else (False, 'incomparable')
    wrong, _ = is_mutation(T, T2, 'R' if side == 'L' else 'L')
    Tp = tuple(x if x != y else (y[0], y[1] + 2) for x in T2)
    planted, _ = is_mutation(T, Tp, side)
    res[(a, b)] = ok
    print('  %s -> %s  %s  mutation=%s (%s) | wrong side=%s | y->y[2] plant=%s' % (U, y, side, ok, info, wrong, planted))
    sys.stdout.flush()
print('certified mu^+/mu^- by explicit triangle: %d of %d distinct steps; paths all certified: %d of %d'
      % (sum(res.values()), len(res), sum(all(res[(key(T), key(T2))] for T, T2 in p) for p in allp), len(allp)))
# end node: Hom-tilting in all degrees on the window and End ~ A_n (Cartan); start node B_n silting (AI Ex 2.2(a))
print('end nodes Hom(T,T[m]) = 0 for 0 < |m| <= %d: %s' % (2 * W + 2, all(all(cp(x, y) for x, y in itertools.combinations(layers[-1][k], 2))
      and all(selfok(x) for x in layers[-1][k]) for k in hits)))
# ---------------- control (a): planted composites from T0
pl = caught = 0
d1 = nbrs(T0)
for i, T1 in d1:
    s1 = 'L' if geq(T0, T1) else 'R'
    if not is_mutation(T0, T1, s1)[0]: continue
    for j, T2 in nbrs(T1):
        if j != i or T2[i] == T0[i]: continue
        s2 = 'L' if geq(T1, T2) else 'R'
        if s2 != s1 or not geq(*((T1, T2) if s1 == 'L' else (T2, T1))) or not is_mutation(T1, T2, s2)[0]: continue
        pl += 1; c = not is_mutation(T0, T2, s1)[0]; caught += c
        print('  planted composite slot %d: %s -> %s -> %s (%s): direct step refused=%s' % (i, T0[i], T1[i], T2[i], s1, c))
print('depth-1 exchanges of B_%d certified: %d of %d' % (n, sum(is_mutation(T0, T1, 'L' if geq(T0, T1) else 'R')[0] for _, T1 in d1), len(d1)))
print('planted composites refused: %d of %d   [%.0fs]' % (caught, pl, time.time() - t0))
# ---------------- end node: End(T_d) ~ A_n as an algebra (E-287's check, toolsmith verifyAlgebraA, re-run on this BFS's hits)
G['objs'] = objs; G['CA'] = CA; G['H'] = lambda T: np.array([[hom(x, y) for y in sorted(T)] for x in sorted(T)])
for k in hits: print('End(T_d) ~ A_%d as algebra:' % n, G['verifyAlgebraA'](A, layers[-1][k], n))
