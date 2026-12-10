"""Experimentalist, round 150 (T5 / H-023, E-371/E-378 blocking check): NON-AUTHOR rebuild of round-146 cohom()/torsion().

Written from the spec only (what cohom()/torsion() compute), no code from skeptic_twist.py or skeptic_cohom2.py/skeptic_lines.py.
Input: the library child kQ/I (quiver + ch.arrowRels), produced here by my own walk driver straight from the library
(nakayama -> [dual] -> quiverMutationAtVertex -> reducePathAlgebra); no R143 / theorist_endt / toolsmith code.
Spec (child ~ End(T)^op; reversing orientation changes no count, rank or Smith factor):
  S  = triples (x, y, z) of distinct vertices with rad(x,y) rad(y,z) != 0 in e_x A e_z  <=>  some path x ~> y ~> z
       (y interior) is NOT in I  (products of path bases span the product space);
  C4 = 4-tuples (x, y, z, w) distinct with some path x ~> y ~> z ~> w not in I;
  d : C^2 (pairs occurring in S) -> C^3 (S), d psi(xyz) = psi(xy) + psi(yz) - psi(xz);   dimB = rank d
  delta : C^3 -> C^4, delta phi(xyzw) = phi(xyz) + phi(xzw) - phi(yzw) - phi(xyw);      dimZ = |S| - rank delta
  dimH_Q = dimZ - dimB (checked delta d = 0);  smith = nonzero Smith invariant factors of the integer matrix delta.
Ideal membership: own echelon form over Q (Fractions) of span{u r w} in e_x kQ e_z, cross-checked over GF(2^31-1).
Smith "all 1" test (not an elimination Smith form): d_r(M) = gcd of r x r minors divides g = gcd of a few nonzero
r x r minors (Bareiss, exact); all invariant factors are 1 iff rank_GF(q) M = r for every prime q | g.  For small
matrices (controls) the full factors come from determinantal divisors d_k (gcd of ALL k x k minors).
Controls: octahedral poset (truth dimH_Q = 1), a Smith matrix (truth [2, 6, 12]), planted wrong ideals at b5, a4, a5
(KILL a nonzero path / DROP a relation: numbers must DIFFER where they change S), and the skeptic's B' at a4.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/150/experimentalist_cohom3.py > workshop/rounds/150/experimentalist_cohom3.out
"""
import sys, ast, itertools, random, time
from fractions import Fraction
from math import gcd
sys.path.insert(0, '.')
from quivermutation import nakayama as nk, pathAlgebra, mutation, reduction

P1 = 2 ** 31 - 1
WALKS = {'b': ('303305000', True, 'F6 F11 F7 F11 F7 F7 F3 F3 F4 F7'),
         'a': ('303500030', False, 'F1 F1 F4 F3 F1 F8')}

def children(w):
    root, dual, moves = WALKS[w]
    X = nk.LinearNakayamaAlgebra.fromClassName(root)
    if dual: X = pathAlgebra.dualPathAlgebra(X)
    for d, mv in enumerate(moves.split(), 1):
        X = reduction.reducePathAlgebra(mutation.quiverMutationAtVertex(X, int(mv[1:])))
        yield '%s%d' % (w, d), mv, X

def present(X):
    nodes = sorted(X.quiver.nodes); arrows = sorted(X.quiver.edges(keys=True))
    rels = [{tuple(p): c for p, c in dict(r).items()} for r in X.arrowRels]
    return nodes, arrows, rels

# ---------------- path algebra kQ/I, own code ----------------
class Quot:
    def __init__(s, nodes, arrows, rels):
        s.nodes = nodes; out = {v: [a for a in arrows if a[0] == v] for v in nodes}
        s.paths = {}                      # (x, z) -> list of paths (tuples of arrows), trivial path () at (x, x)
        for x in nodes:
            stack = [(x, ())]
            while stack:
                v, p = stack.pop()
                s.paths.setdefault((x, v), []).append(p)
                assert len(p) <= len(arrows), 'cycle?'
                for a in out[v]: stack.append((a[1], p + (a,)))
        s.ends = []
        for r in rels:
            e = {(p[0][0], p[-1][1]) for p in r}; assert len(e) == 1, r; s.ends.append(e.pop())
        s.rels = rels; s.ech = {}; s.ech_p = {}
    def ideal(s, x, z):
        if (x, z) in s.ech: return s.ech[(x, z)]
        P = s.paths.get((x, z), []); ix = {p: i for i, p in enumerate(P)}; gens = []
        for r, (a, b) in zip(s.rels, s.ends):
            for u in s.paths.get((x, a), []):
                for w in s.paths.get((b, z), []):
                    v = [Fraction(0)] * len(P)
                    for p, c in r.items(): v[ix[u + p + w]] += Fraction(c)
                    gens.append(v)
        s.ech[(x, z)] = (ix, echelon(gens, len(P), None)); s.ech_p[(x, z)] = echelon([[int(c) % P1 for c in g] for g in gens], len(P), P1)
        return s.ech[(x, z)]
    def nonzero(s, p):
        """is the path p (length >= 1) nonzero in kQ/I?  exact over Q, cross-checked over GF(P1)."""
        x, z = p[0][0], p[-1][1]; ix, E = s.ideal(x, z); Ep = s.ech_p[(x, z)]
        v = [Fraction(0)] * len(ix); v[ix[p]] = Fraction(1)
        a = any(reduce(v, E, None)); b = any(reduce([int(c) for c in v], Ep, P1))
        assert a == b, ('Q vs GF(p) disagree', p)
        return a
    def dim(s, x, z):
        ix, E = s.ideal(x, z); return len(ix) - len(E)

def echelon(rows, n, p):
    """reduced echelon basis as {pivot: row}; p None = over Q, else GF(p)."""
    E = {}
    for r in rows:
        r = reduce(list(r), E, p)
        if not any(r): continue
        piv = next(i for i in range(n) if r[i]); inv = (Fraction(1) / r[piv]) if p is None else pow(r[piv], p - 2, p)
        r = [(c * inv) if p is None else (c * inv) % p for c in r]
        for k in E:
            f = E[k][piv]
            if f: E[k] = [(a - f * b) if p is None else (a - f * b) % p for a, b in zip(E[k], r)]
        E[piv] = r
    return E

def reduce(v, E, p):
    for piv, r in E.items():
        f = v[piv]
        if f: v = [(a - f * b) if p is None else (a - f * b) % p for a, b in zip(v, r)]
    return v

# ---------------- cochains ----------------
def through(Q, seq):
    """some path visiting seq in order (consecutive pieces of length >= 1) nonzero?"""
    pieces = [Q.paths.get((a, b), []) for a, b in zip(seq, seq[1:])]
    if any(len(pc) == 0 or pc == [()] for pc in pieces): return False
    for combo in itertools.product(*pieces):
        if any(len(c) == 0 for c in combo): continue
        if Q.nonzero(sum(combo, ())): return True
    return False

def rank(rows, n, p=None):
    if p is None: return len(echelon([[Fraction(c) for c in r] for r in rows], n, None))
    return len(echelon([[c % p for c in r] for r in rows], n, p))

def complex_of(Q):
    V = Q.nodes
    S = [t for t in itertools.permutations(V, 3) if through(Q, t)]
    ix = {t: i for i, t in enumerate(S)}
    C4 = [q for q in itertools.permutations(V, 4) if through(Q, q)]
    for x, y, z, w in C4: assert (x, y, z) in ix and (x, z, w) in ix and (y, z, w) in ix and (x, y, w) in ix
    D = []                                        # delta rows
    for x, y, z, w in C4:
        r = [0] * len(S)
        for t, sg in (((x, y, z), 1), ((x, z, w), 1), ((y, z, w), -1), ((x, y, w), -1)): r[ix[t]] += sg
        D.append(r)
    pairs = sorted({pr for x, y, z in S for pr in ((x, y), (y, z), (x, z))})
    dcols = []                                    # d as |S| x |pairs|; build as rows indexed by pair
    for pr in pairs:
        dcols.append([(1 if (x, y) == pr else 0) + (1 if (y, z) == pr else 0) - (1 if (x, z) == pr else 0) for x, y, z in S])
    for r in D:                                    # delta d = 0
        for c in dcols: assert sum(a * b for a, b in zip(r, c)) == 0
    rD = rank(D, len(S)) if D else 0; rB = rank(dcols, len(S)) if dcols else 0
    assert rD == (rank(D, len(S), P1) if D else 0)
    return S, C4, D, len(S) - rD, rB, rD

# ---------------- Smith: "all invariant factors 1?" via minors + prime ranks; full factors for small matrices ----------------
def bareiss(M):
    M = [r[:] for r in M]; n = len(M); prev = 1; sign = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k]), None)
            if sw is None: return 0
            M[k], M[sw] = M[sw], M[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n): M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[-1][-1]

def pivots(M, ncol, order_r, order_c):
    """indices of r independent rows and r independent columns (over Q), scanning in the given orders."""
    rows = []; E = {}
    for i in order_r:
        v = reduce([Fraction(M[i][j]) for j in order_c], E, None)
        if any(v):
            rows.append(i); piv = next(k for k in range(ncol) if v[k]); v = [c / v[piv] for c in v]
            for k in E:
                f = E[k][piv]
                if f: E[k] = [a - f * b for a, b in zip(E[k], v)]
            E[piv] = v
    cols = sorted(order_c[k] for k in E)
    return rows, cols

def all_ones(M, ncol, tries=6, seed=150):
    """returns (r, g, bad_primes): invariant factors all 1 iff bad_primes == []."""
    from sympy import factorint
    if not M: return 0, 1, []
    rng = random.Random(seed); r = rank(M, ncol); g = 0
    for t in range(tries):
        orr = list(range(len(M))); oc = list(range(ncol))
        if t: rng.shuffle(orr); rng.shuffle(oc)
        rows, cols = pivots(M, ncol, orr, oc); assert len(rows) == r == len(cols)
        det = bareiss([[M[i][j] for j in cols] for i in rows]); assert det != 0
        g = gcd(g, abs(det))
        if g == 1: break
    bad = [q for q in factorint(g) if rank(M, ncol, q) < r]
    return r, g, sorted(bad)

def det_divisors(M, ncol):
    """full Smith factors of a small matrix: s_k = d_k / d_{k-1}, d_k = gcd of all k x k minors."""
    r = rank(M, ncol); d = [1]; out = []
    for k in range(1, r + 1):
        g = 0
        for R in itertools.combinations(range(len(M)), k):
            for C in itertools.combinations(range(ncol), k): g = gcd(g, abs(bareiss([[M[i][j] for j in C] for i in R])))
        d.append(g); out.append(g // d[k - 1])
    return out

def numbers(nodes, arrows, rels):
    Q = Quot(nodes, arrows, rels)
    S, C4, D, dZ, dB, rD = complex_of(Q)
    r, g, bad = all_ones(D, len(S))
    sm = ([1] if not bad else ['>1 at %s' % bad]) if D else []
    return dict(support=len(S), chains4=len(C4), dimZ=dZ, dimB=dB, dimH_Q=dZ - dB, smith=sm), Q, g

# ---------------- controls ----------------
def octahedron():
    A = ['a1', 'a2']; B = ['b1', 'b2']; C = ['c1', 'c2']; nodes = A + B + C
    arrows = [(x, y, 0) for x in A for y in B] + [(y, z, 0) for y in B for z in C]
    rels = [{((x, 'b1', 0), ('b1', z, 0)): 1, ((x, 'b2', 0), ('b2', z, 0)): -1} for x in A for z in C]
    return nodes, arrows, rels

def plants(nodes, arrows, rels, Q, rng, m=3):
    """KILL: add a monomial relation = one nonzero path of length >= 2 (support or chains can change);
       DROP: remove one generator."""
    out = []
    long = [p for (x, z), P in sorted(Q.paths.items()) for p in P if len(p) >= 2 and Q.nonzero(p)]
    for p in rng.sample(long, min(m, len(long))):
        out.append(('KILL ' + '-'.join(str(a[0]) for a in p) + '-' + str(p[-1][1]), rels + [{p: 1}]))
    for i in rng.sample(range(len(rels)), min(m, len(rels))):
        r = rels[i]; t = sorted(r)[0]
        out.append(('DROP ' + '-'.join(str(a[0]) for a in t) + '-' + str(t[-1][1]) + ('(+%d)' % (len(r) - 1) if len(r) > 1 else ''),
                    rels[:i] + rels[i + 1:]))
    return out

if __name__ == '__main__':
    t00 = time.time()
    sk = {}
    for line in open('workshop/rounds/149/skeptic_cohom2.out'):
        if ' NEW ' in line:
            tag = line.split()[0]; sk[tag] = ast.literal_eval(line.split(' NEW ')[1].split(' | ')[0])
    r146 = {}
    for line in open('workshop/rounds/146/skeptic_twist.out'):
        if line.startswith('{'):
            d = ast.literal_eval(line); r146[d['step'].split()[0]] = d
    keys = ['support', 'chains4', 'dimZ', 'dimB', 'dimH_Q', 'smith']
    agree = 0; total = 0; kids = {}
    print('== 16 rows: rebuild vs skeptic_cohom2.out (r149) and skeptic_twist.out (r146) ==')
    for w in ('b', 'a'):
        for tag, mv, X in children(w):
            if tag not in sk: continue
            nodes, arrows, rels = present(X); kids[tag] = (nodes, arrows, rels)
            new, Q, g = numbers(nodes, arrows, rels)
            s149 = {k: sk[tag][k] for k in keys}; s146 = {k: r146[tag][k] for k in keys}
            ok = new == s149 == s146; agree += ok; total += 1
            verdict = 'H_2(Z)=0' if new['dimH_Q'] == 0 and new['smith'] in ([1], []) else 'H_2 != 0'
            print(tag, mv, new, '| minors-gcd', g, '|', verdict, '|', 'agree' if ok else 'DIFFER r149=%s r146=%s' % (s149, s146), flush=True)
    print('rows agreeing with both: %d of %d' % (agree, total))
    print('== controls with known truth ==')
    oc, _, _ = numbers(*octahedron()); print('octahedron', oc, '(truth: support 8, chains 0, dimH_Q 1)')
    M = [[2, 4, 4], [-6, 6, 12], [10, -4, -16]]
    print('smith matrix: all_ones ->', all_ones(M, 3), '; det divisors ->', det_divisors(M, 3), '(truth [2, 6, 12])')
    I3 = [[1, 0, 0], [0, 1, 0], [1, 1, 0]]; print('saturated control: all_ones ->', all_ones(I3, 3), '(truth: no bad prime)')
    print('== planted wrong ideals at b5, a4, a5 (compared against skeptic_cohom2.out; DIFFER = the rebuild says NO) ==')
    rng = random.Random(150); tally = {}
    for tag in ('b5', 'a4', 'a5'):
        nodes, arrows, rels = kids[tag]; Q = Quot(nodes, arrows, rels)
        cart = {(x, z): Q.dim(x, z) for x in nodes for z in nodes if (x, z) in Q.paths}
        for name, prels in plants(nodes, arrows, rels, Q, rng):
            new, Qp, _ = numbers(nodes, arrows, prels)
            cp = {(x, z): Qp.dim(x, z) for x in nodes for z in nodes if (x, z) in Qp.paths}
            same = {k: new[k] for k in keys} == {k: sk[tag][k] for k in keys}
            res = 'same' if same else 'DIFFER'; tally[(name.split()[0], res)] = tally.get((name.split()[0], res), 0) + 1
            print(tag, name, new, '| Cartan', 'same' if cp == cart else 'changed', '|', res, flush=True)
    print('plant tally (kind, result):', tally)
    print('== same-Cartan plants: one binomial p + l q replaced by the monomial p (kept only if the Cartan matrix is unchanged) ==')
    for tag in ('b5', 'a4', 'a5'):
        nodes, arrows, rels = kids[tag]; Q = Quot(nodes, arrows, rels)
        cart = {(x, z): Q.dim(x, z) for (x, z) in Q.paths}
        for i, r in enumerate(rels):
            if len(r) < 2: continue
            for p in sorted(r):
                prels = rels[:i] + [{p: 1}] + rels[i + 1:]; Qp = Quot(nodes, arrows, prels)
                if any(Qp.dim(x, z) != cart[(x, z)] for (x, z) in Q.paths): print(tag, 'KILL-term', p, 'Cartan changed, skipped'); continue
                new, _, _ = numbers(nodes, arrows, prels)
                same = {k: new[k] for k in keys} == {k: sk[tag][k] for k in keys}
                print(tag, 'KILL-term', '-'.join(str(a[0]) for a in p) + '-' + str(p[-1][1]), new, '| Cartan same |', 'same' if same else 'DIFFER', flush=True)
    print("== a4: the skeptic's B' (same Cartan + profile, not isomorphic to the child; E-378) ==")
    nodes, arrows, rels = kids['a4']
    A = {(a[0], a[1]): a for a in arrows}
    def pth(*vs): return tuple(A[(u, v)] for u, v in zip(vs, vs[1:]))
    Bp = [{pth(1, 3, 6): 1}, {pth(2, 5, 3): 1}, {pth(5, 3, 6): 1}, {pth(3, 6, 7, 8, 9): 1}, {pth(8, 9, 10, 11): 1},
          {pth(1, 3, 4, 6, 7, 8, 9): 1}]
    Qc = Quot(nodes, arrows, rels); Qb = Quot(nodes, arrows, Bp)
    same_cart = all(Qc.dim(x, z) == Qb.dim(x, z) for (x, z) in Qc.paths)
    nb, _, _ = numbers(nodes, arrows, Bp)
    print("B'", nb, '| Cartan same as child:', same_cart, '| vs skeptic a4:', 'same' if {k: nb[k] for k in keys} == {k: sk['a4'][k] for k in keys} else 'DIFFER')
    print("== a4: same-Cartan plant at the excluded point [d]: child relation 1-3-6 replaced by 1-3-4-6 (profile differs) ==")
    Pd = [{pth(1, 3, 4, 6): 1}] + [r for r in rels if r != {pth(1, 3, 6): 1}]
    Qd = Quot(nodes, arrows, Pd); same_cart = all(Qc.dim(x, z) == Qd.dim(x, z) for (x, z) in Qc.paths)
    nd, _, _ = numbers(nodes, arrows, Pd)
    print("[d]-plant", nd, '| Cartan same as child:', same_cart, '| vs skeptic a4:', 'same' if {k: nd[k] for k in keys} == {k: sk['a4'][k] for k in keys} else 'DIFFER')
    print('time %.0f s' % (time.time() - t00))
