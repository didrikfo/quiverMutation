"""Skeptic, round 149 (T5 / H-023, blocking check for E-371): rigidity of b5, a4, a5 rebuilt from the CHILD's
presentation with own linear algebra (no EndT table, no cohom()/torsion(), no library ideal code), plus a planted
alternative algebra where the rebuild says rigidity fails.

Setting (checked by assertion, not assumed): on these three steps every slot e_x kQ e_y of the child quiver has at
most 2 paths, and every 2-path slot (x, y) is u.D.w with D = e_s kQ e_t the unique minimal 2-path slot ("diamond"),
u, w the unique paths x -> s, t -> y.  So an admissible ideal I' with the child's Cartan matrix is: the child's thin
slots unchanged (0 or all, forced by Cartan), and per 2-path slot a subspace W_xy of D of dim 2 - Cartan(x, y).
Ideal closure: W_xy <= W_x'y' when (x', y') extends (x, y); L_m (paths of D through middle vertex m) <= W_xy when the
thin slot (x, m) or (m, y) lies in I'.  Profile (rank of rad(x,m) rad(m,y) in B_xy) adds W_xy != L_m or = L_m.
Line slots (dim W = 1) are glued by the closure into classes; a class containing no L_m is a FREE point of P(D).
Isomorphisms fixing vertices act on P(D) by: the torus (both paths of D have the same length; fixes every L_m) or
the affine group fixing the longer path's point (arrow c -> a c + g d; D = {c, d}, d of length >= 2).
Rigid  <=>  the free classes form one orbit of configurations under that group with the profile's exclusions.
For each step the script prints the classes, and then (plant) builds every configuration with each free class put on
a point of P^1(Q) from a short list, keeps those with the child's Cartan matrix AND profile, and runs the round-134
iso (Cartan, irr, Groebner) of each against the child's own-engine End(T) (E-368): truth (invariant: which free
classes coincide) is decided by the configuration, not by the test.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/149/skeptic_lines.py [b5 a4 a5] > skeptic_lines.out
"""
import sys, itertools, collections
from fractions import Fraction
sys.path.insert(0, 'workshop/rounds/145')

def paths(arrows, x, y):
    out = []
    def go(v, p):
        if v == y: out.append(tuple(p)); return
        for a in arrows:
            if a[0] == v: go(a[1], p + [a])
    if x == y: return [()]
    go(x, []); return out

def rank(rows):
    M = [list(r) for r in rows]; r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r

class Alg:
    """kQ/(rels), Q acyclic; ideal slot spans = all u r w (exact Fractions)."""
    def __init__(s, nodes, arrows, rels):
        s.nodes, s.arrows = nodes, arrows; s.P = {(x, y): paths(arrows, x, y) for x in nodes for y in nodes}
        s.I = {}
        for x in nodes:
            for y in nodes:
                B = s.P[(x, y)]; ix = {p: i for i, p in enumerate(B)}; rows = []
                for r in rels:
                    p0 = next(iter(r)); a, b = p0[0][0], p0[-1][1]
                    for u in s.P[(x, a)]:
                        for w in s.P[(b, y)]:
                            v = [Fraction(0)] * len(B)
                            for p, c in r.items(): v[ix[u + p + w]] += Fraction(c)
                            rows.append(v)
                s.I[(x, y)] = rows
    def dim(s, x, y): return len(s.P[(x, y)]) - (rank(s.I[(x, y)]) if s.I[(x, y)] else 0)
    def cartan(s): return {(x, y): s.dim(x, y) for x in s.nodes for y in s.nodes}
    def profile(s):
        out = {}
        for x, m, y in itertools.permutations(s.nodes, 3):
            B = s.P[(x, y)]
            if not B or not s.P[(x, m)] or not s.P[(m, y)]: continue
            ix = {p: i for i, p in enumerate(B)}; prods = []
            for p in s.P[(x, m)]:
                for q in s.P[(m, y)]:
                    v = [Fraction(0)] * len(B); v[ix[p + q]] = Fraction(1); prods.append(v)
            r0 = rank(s.I[(x, y)]) if s.I[(x, y)] else 0
            r = rank(s.I[(x, y)] + prods) - r0
            if r: out[(x, m, y)] = r
        return out

def analyse(nodes, arrows, rels):
    A = Alg(nodes, arrows, rels); C = A.cartan()
    two = [(x, y) for x in nodes for y in nodes if len(A.P[(x, y)]) == 2]
    assert all(len(A.P[k]) <= 2 for k in A.P), 'a slot with > 2 paths'
    up = lambda a, b: bool(A.P[(a, b)])           # a ~> b (a == b allowed)
    mins = [k for k in two if not any(k2 != k and up(k[0], k2[0]) and up(k2[1], k[1]) for k2 in two)]
    assert len(mins) == 1, mins
    s, t = mins[0]; D = A.P[(s, t)]
    def coords(x, y, vec):   # vector on the 2 paths x -> y  ->  vector on D
        u = A.P[(x, s)][0]; w = A.P[(t, y)][0]; assert len(A.P[(x, s)]) == 1 and len(A.P[(t, y)]) == 1
        B = A.P[(x, y)]; assert sorted(B) == sorted(u + d + w for d in D)
        return [vec[B.index(u + d + w)] for d in D]
    W = {}
    for x, y in two:
        rows = [coords(x, y, v) for v in A.I[(x, y)]]; r = rank(rows) if rows else 0
        # reduced basis of W_xy in D-coordinates
        basis = []
        for v in rows:
            if rank(basis + [v]) > len(basis): basis.append(v)
        W[(x, y)] = basis
    mids = sorted({a[1] for d in D for a in d[:-1]})
    L = {m: [[Fraction(int(m in [a[1] for a in d[:-1]])) for d in D]] for m in mids}
    lines = [k for k in two if len(W[k]) == 1]
    # classes of line slots: glue (x,y) <= (x',y'); compare with marked lines
    par = {k: k for k in lines}
    def f(k):
        while par[k] != k: k = par[k]
        return k
    for k1, k2 in itertools.permutations(lines, 2):
        if up(k2[0], k1[0]) and up(k1[1], k2[1]): par[f(k1)] = f(k2)
    cls = collections.defaultdict(list)
    for k in lines: cls[f(k)].append(k)
    lens = sorted(len(d) for d in D)
    group = 'torus' if lens[0] == lens[1] else 'affine fixing the length-%d path' % lens[1]
    info = []
    for r, ks in cls.items():
        pt = W[ks[0]][0]; assert all(rank([pt, W[k][0]]) == 1 for k in ks)
        marked = [m for m in mids if rank([pt, L[m][0]]) == 1]
        info.append(dict(slots=sorted(ks), point=[str(c) for c in pt], marked=marked))
    return A, C, (s, t), D, mids, W, info, group

def build(nodes, arrows, A, W, choice, D, st):
    """ideal: child's thin-slot ideal + per 2-path slot the subspace choice(x, y) (list of D-vectors)."""
    s, t = st; rels = []
    for (x, y), B in A.P.items():
        if not B or x == y: continue
        if len(B) == 1:
            if A.dim(x, y) == 0: rels.append({B[0]: 1})
            continue
        u = A.P[(x, s)][0]; w = A.P[(t, y)][0]
        for v in choice[(x, y)]:
            rels.append({u + d + w: c for d, c in zip(D, v) if c != 0})
    return [r for r in rels if r]

if __name__ == '__main__':
    import toolsmith_ownendt as T
    from toolsmith_ownendt import E, R143, OwnEndT
    want = sys.argv[1:] or ['b5', 'a4', 'a5']
    PTS = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)], [Fraction(1), Fraction(1)], [Fraction(1), Fraction(-1)],
           [Fraction(1), Fraction(2)], [Fraction(2), Fraction(-1)]]
    tally = collections.Counter()
    for w in sorted({x[0] for x in want}):
        for d, mv, Apar, k, ch in R143.steps(w):
            tag = '%s%d' % (w, d)
            if tag not in want: continue
            nodes, arrows, rels = E.child_data(ch)
            A, C, st, D, mids, W, info, group = analyse(nodes, arrows, rels)
            with T.nolib(): Eo = OwnEndT(Apar, k).table().rad()
            PE = R143.profile_E(Eo); PA = A.profile()
            cE = Eo.cartan()
            print('=== %s %s  diamond %s  D=%s  middles %s  group: %s' % (tag, mv, st, [[a[:2] for a in p] for p in D], mids, group))
            print('own Cartan == End(T) Cartan:', C == cE, '| own profile == End(T) profile:', PA == PE)
            print('2-path slots: %d; dim W: %s' % (len(W), dict(collections.Counter(len(v) for v in W.values()))))
            for c in info: print('  line class', c)
            free = [c for c in info if not c['marked']]
            print('  free classes: %d' % len(free))
            # plant: every assignment of the line classes to points of PTS (marked classes stay put)
            lines = {k: ci for ci, c in enumerate(info) for k in c['slots']}
            n_ok = 0; seen = set()
            truepatt = tuple(sorted(collections.Counter(tuple(c['point']) for c in free).values()))
            for asg in itertools.product(range(len(PTS)), repeat=len(info)):
                if any(c['marked'] and asg[i] != 0 for i, c in enumerate(info)): continue
                choice = {}
                for k, v in W.items():
                    if len(v) != 1: choice[k] = v
                    else:
                        ci = lines[k]; choice[k] = v if info[ci]['marked'] else [PTS[asg[ci]]]
                # 2-path slots of dim W = 2 stay D, dim 0 stay 0
                rel2 = build(nodes, arrows, A, W, choice, D, st)
                B = Alg(nodes, arrows, rel2)
                if B.cartan() != C: tally[(tag, 'cartan differs')] += 1; continue
                if B.profile() != PA: tally[(tag, 'profile differs')] += 1; continue
                pts = tuple(tuple(PTS[asg[i]]) if not c['marked'] else ('m',) for i, c in enumerate(info))
                # invariant: the coincidence pattern of the free points and which of them is an L_m (marked) point
                patt = tuple(sorted(collections.Counter(p for p in pts if p != ('m',)).values()))
                onL = tuple(any(rank([list(p), L0]) == 1 for L0 in [[Fraction(int(m in [a[1] for a in dd[:-1]])) for dd in D] for m in mids]) for p in pts if p != ('m',))
                key = (patt, onL); n_ok += 1
                truth = 'ISO' if patt == truepatt else 'NO'    # orbit argument in the docstring
                with T.nolib(): v = E.iso(Eo, nodes, arrows, rel2, 90)
                if key not in seen or v.split(':')[0] != truth:
                    print('  config %s  free points %s  same Cartan+profile  truth %s  iso(Eo, B) = %s' % (key, [tuple(str(c) for c in p) for p in pts if p != ('m',)], truth, v), flush=True)
                seen.add(key); tally[(tag, 'truth ' + truth, v)] += 1
            print('  same-Cartan+profile configurations tested: %d (first of each type printed)' % n_ok)
    for k, v in sorted(tally.items(), key=str): print(k, v)
