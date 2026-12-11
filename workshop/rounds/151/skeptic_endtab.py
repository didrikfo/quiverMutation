"""Round 151 (skeptic), T5 / H-023: NON-AUTHOR rebuild of the End(T) table of round-149 `certify()` (E-377 Steps 3-4).

Own code (no import from workshop/rounds/ for the rebuild): from the PARENT's quiver and relation generators
(procedure.relationsFrom, the library's record of the presentation) build
  * the path category e_x (kQ/I) e_y: all paths x ~> y modulo span{u r v}, own Fraction elimination with pivots on the
    SHORTEST, repr-smallest path (round-145 OwnCat pivots on the longest: a different normal form);
  * T = T^+_k = [P_k -> (+)_{b: k -> t} P_t] (degrees -1, 0) (+) P_i (i != k), composition = concatenation ("f then g");
  * Hom_K(T_X, T_Y) = chain maps / homotopies (own kernel and quotient), the multiplication table M[X,Y,Z][a][b];
  * basis-free invariants: Hom dims, unit, own associativity count, rank of every composition map
    Hom(X,Y) x Hom(Y,Z) -> Hom(X,Z), dims of rad^2 and rad^3 per slot, the child's Cartan from the child's presentation.
Comparison with toolsmith's `certify(A, k)` output (its table Et is the object under test, so it is CALLED, not used):
  INV : the invariants above, computed by my code on toolsmith's table, against mine;
  TRAN: toolsmith's basis chain maps (path combinations) re-expressed in MY quotient coordinates -> Phi per slot; NO
        unless every Phi is invertible and Phi(a).Phi(b) (my table) == sum_c M_ts[a][b][c] Phi(c) for all a, b.
Plants on toolsmith's table (Hom dims kept): ASSOC (one structure constant of a product of radical elements changed,
first choice that breaks associativity), COMP (a product a.b in the top slot set to 0 although nothing composes
further: associativity kept), SCALE (whole slot rescaled consistently = an isomorphic table, truth ISO; TRAN must say
NO because the basis no longer carries it, INV must say SAME).
usage:  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/skeptic_endtab.py [b|a|all|pdrop]
"""
import sys, time, copy, itertools, collections, warnings
from fractions import Fraction
sys.path.insert(0, '.')
warnings.simplefilter('ignore')
import networkx as nx
from quivermutation import nakayama as nk, pathAlgebra, mutation, procedure, reduction

# ------------------------------------------------------------------ own linear algebra (sparse dict vectors)
def elim(rows, key):
    """reduced echelon basis {pivot: row}; pivot = min under key."""
    piv = {}
    for r in rows:
        r = {p: Fraction(c) for p, c in r.items() if c}
        # reduce until no pivot left
        while any(h in piv for h in r):
            h = next(h for h in r if h in piv); f = r[h]
            for p, c in piv[h].items(): r[p] = r.get(p, 0) - f * c
            r = {p: c for p, c in r.items() if c}
        if not r: continue
        h = min(r, key=key); f = r[h]; r = {p: c / f for p, c in r.items()}
        for h2 in piv:
            if h in piv[h2]:
                g = piv[h2][h]; q = dict(piv[h2])
                for p, c in r.items(): q[p] = q.get(p, 0) - g * c
                piv[h2] = {p: c for p, c in q.items() if c}
        piv[h] = r
    return piv

def reduce(r, piv):
    r = {p: Fraction(c) for p, c in r.items() if c}
    for h, row in piv.items():
        if h in r:
            f = r[h]
            for p, c in row.items(): r[p] = r.get(p, 0) - f * c
            r = {p: c for p, c in r.items() if c}
    return r

def rank(rows): return len(elim(rows, repr))

def kernel(cols, nvar):
    """null space of the linear map var n -> cols[n] (dict vector); returns list of dict vectors over range(nvar)."""
    # augmented elimination: row n = (image | e_n)
    rows = [dict([(('i', p), c) for p, c in cols[n].items()] + [(('v', n), 1)]) for n in range(nvar)]
    piv = elim(rows, lambda t: (0 if t[0] == 'i' else 1, repr(t[1])))
    return [{t[1]: c for t, c in r.items()} for h, r in piv.items() if h[0] == 'v' and all(t[0] == 'v' for t in r)]

# ------------------------------------------------------------------ own path category
class PathCat:
    def __init__(s, quiver, rels):
        s.Q = quiver; assert nx.is_directed_acyclic_graph(quiver)
        s.V = sorted(quiver.nodes); s.E = sorted(quiver.edges(keys=True), key=repr)
        s.P = collections.defaultdict(list)
        for v in s.V: s.P[(v, v)].append(())
        fr = [(e,) for e in s.E]
        while fr:
            nf = []
            for p in fr:
                s.P[(p[0][0], p[-1][1])].append(p); nf += [p + (e,) for e in s.E if e[0] == p[-1][1]]
            fr = nf
        I = collections.defaultdict(list)
        for r in rels:
            terms = [(tuple(tuple(a) for a in p), Fraction(c)) for p, c in r.items() if c]
            a, = {p[0][0] for p, _ in terms}; b, = {p[-1][1] for p, _ in terms}
            for i in s.V:
                for u in s.P[(i, a)]:
                    for j in s.V:
                        for v in s.P[(b, j)]:
                            vec = collections.Counter()
                            for w, c in terms: vec[u + w + v] += c
                            I[(i, j)].append(dict(vec))
        key = lambda p: (len(p), repr(p))          # pivot = SHORTEST path (differs from OwnCat)
        s.piv = {xy: elim(I[xy], key) for xy in list(s.P)}
        s.B = {xy: [p for p in ps if p not in s.piv[xy]] for xy, ps in s.P.items()}
    def dim(s, x, y): return len(s.B.get((x, y), []))
    def nf(s, comb, x, y): return reduce(comb, s.piv.get((x, y), {}))
    def mul(s, f, g, x, y, z):
        out = collections.Counter()
        for p, a in f.items():
            for q, b in g.items(): out[p + q] += a * b
        return s.nf(dict(out), x, z)

# ------------------------------------------------------------------ own End(T)
class NotChain(Exception): pass

class EndTab:
    def __init__(s, A, k, rels=None):
        s.C = C = PathCat(A.quiver, procedure.relationsFrom(A) if rels is None else rels); s.k = k
        outs = sorted(A.quiver.out_edges(k, keys=True))
        Y = ({-1: [k], 0: [b[1] for b in outs]}, {(0, j): {(b,): 1} for j, b in enumerate(outs)})
        s.T = [Y] + [({0: [i]}, {}) for i in sorted(A.quiver.nodes) if i != k]
        s.lab = [k] + [i for i in sorted(A.quiver.nodes) if i != k]
        n = len(s.T); s.var = {}; s.Bnd = {}; s.bas = {}; s.Zpiv = {}
        for X in range(n):
            for Yy in range(n): s._hom(X, Yy)
    def _hom(s, X, Yy):
        C = s.C; (Xc, dX), (Yc, dY) = s.T[X], s.T[Yy]
        var = [(d, i, j, p) for d in Xc for i, x in enumerate(Xc[d]) for j, y in enumerate(Yc.get(d, [])) for p in C.B.get((x, y), [])]
        vix = {v: n for n, v in enumerate(var)}
        # cycle condition, only (d=-1 -> 0) square: f^{-1} dY - dX f^0 = 0 as maps X^{-1}_i -> Y^0_l
        cols = []
        for (d, i, j, p) in var:
            img = collections.Counter()
            if d == -1:
                for (j0, l), c in dY.items():
                    if j0 == j:
                        for q, a in C.mul({p: 1}, c, Xc[-1][i], Yc[-1][j], Yc[0][l]).items(): img[(i, l, q)] += a
            else:
                for (i0, i1), c in dX.items():
                    if i1 == i:
                        for q, a in C.mul(c, {p: 1}, Xc[-1][i0], Xc[0][i], Yc[0][j]).items(): img[(i0, j, q)] -= a
            cols.append({kk: v for kk, v in img.items() if v})
        Z = kernel(cols, len(var))
        # homotopies h: X^0_i -> Y^{-1}_j : (dX h, h dY)
        bnd = []
        for i, x in enumerate(Xc.get(0, [])):
            for j, y in enumerate(Yc.get(-1, [])):
                for p in C.B.get((x, y), []):
                    v = collections.Counter()
                    for (j0, l), c in dY.items():
                        if j0 == j:
                            for q, a in C.mul({p: 1}, c, x, y, Yc[0][l]).items(): v[vix[(0, i, l, q)]] += a
                    for (i0, i1), c in dX.items():
                        if i1 == i:
                            for q, a in C.mul(c, {p: 1}, Xc[-1][i0], x, y).items(): v[vix[(-1, i0, j, q)]] += a
                    bnd.append({kk: c for kk, c in v.items() if c})
        Bp = elim(bnd, lambda t: t)
        cur = dict(Bp); basis = []
        for z in Z:
            r = reduce(z, cur)
            if r:
                basis.append(z); cur = elim(list(cur.values()) + [r], lambda t: t)
        s.var[(X, Yy)] = (var, vix); s.Bnd[(X, Yy)] = list(Bp.values()); s.bas[(X, Yy)] = basis
        # coordinate solver: elimination of [basis | B] with tags
        rows = [dict(list(b.items()) + [(('c', a), 1)]) for a, b in enumerate(basis)] + \
               [dict(list(b.items()) + [(('h', a), 1)]) for a, b in enumerate(s.Bnd[(X, Yy)])]
        s.Zpiv[(X, Yy)] = elim(rows, lambda t: (1, repr(t)) if isinstance(t, tuple) else (0, repr(t)))
    def coords(s, X, Yy, vec):
        """vec (dict over var index) -> coordinates in bas[(X,Yy)] mod homotopy."""
        r = reduce(vec, s.Zpiv[(X, Yy)])
        if not all(isinstance(t, tuple) and t[0] in ('c', 'h') for t in r): raise NotChain('not in Z (not a chain map)')
        d = len(s.bas[(X, Yy)])
        return [-r.get(('c', a), 0) for a in range(d)]
    def compose(s, X, Yy, Z, f, g):
        C = s.C; Xc, Yc, Zc = s.T[X][0], s.T[Yy][0], s.T[Z][0]
        vXY, _ = s.var[(X, Yy)]; vYZ, _ = s.var[(Yy, Z)]; _, iXZ = s.var[(X, Z)]
        gi = collections.defaultdict(list)
        for n, c in g.items():
            d, j, l, q = vYZ[n]; gi[(d, j)].append((l, q, c))
        out = collections.Counter()
        for n, a in f.items():
            d, i, j, p = vXY[n]
            for l, q, b in gi[(d, j)]:
                for r, c in C.mul({p: 1}, {q: 1}, Xc[d][i], Yc[d][j], Zc[d][l]).items(): out[iXZ[(d, i, l, r)]] += a * b * c
        return {kk: v for kk, v in out.items() if v}
    def table(s):
        n = len(s.T); s.M = {}
        for X, Yy, Z in itertools.product(range(n), repeat=3):
            s.M[(X, Yy, Z)] = [[s.coords(X, Z, s.compose(X, Yy, Z, f, g)) for g in s.bas[(Yy, Z)]] for f in s.bas[(X, Yy)]]
        s.one = {}
        for X in range(n):
            var, vix = s.var[(X, X)]
            s.one[X] = s.coords(X, X, {vix[v]: 1 for v in var if v[3] == () and v[1] == v[2]})
        return s
    def vec_of(s, X, Yy, comb):
        """a chain map given as {(d, i, j, path): coef} with arbitrary (non-normal) paths -> my coordinates."""
        var, vix = s.var[(X, Yy)]; Xc, Yc = s.T[X][0], s.T[Yy][0]
        out = collections.Counter(); grp = collections.defaultdict(dict)
        for (d, i, j, p), c in comb.items(): grp[(d, i, j)][p] = grp[(d, i, j)].get(p, 0) + c
        for (d, i, j), cm in grp.items():
            for q, a in s.C.nf(cm, Xc[d][i], Yc[d][j]).items(): out[vix[(d, i, j, q)]] += a
        return s.coords(X, Yy, {kk: v for kk, v in out.items() if v})

# ------------------------------------------------------------------ basis-free invariants of a table (dims, M, one)
def invariants(dims, M, one, n, diagrad):
    """dims[(X,Y)], M[(X,Y,Z)][a][b] = coords, one[X] coords, diagrad[X] = list of radical vectors of End(X) (coords)."""
    def mulv(X, Y, Z, u, w):
        out = [Fraction(0)] * dims[(X, Z)]
        for a, ua in enumerate(u):
            if ua:
                for b, wb in enumerate(w):
                    if wb:
                        for c, m in enumerate(M[(X, Y, Z)][a][b]): out[c] += ua * wb * m
        return out
    E = lambda d: [[Fraction(int(i == j)) for i in range(d)] for j in range(d)]
    inv = {}
    # unit
    unit = all(mulv(X, X, Y, one[X], e) == e and mulv(X, Y, Y, e, one[Y]) == e
               for X in range(n) for Y in range(n) for e in E(dims[(X, Y)]))
    inv['unit'] = unit
    # associativity on basis triples
    bad = 0
    for X, Y, Z, W in itertools.product(range(n), repeat=4):
        if not (dims[(X, Y)] and dims[(Y, Z)] and dims[(Z, W)]): continue
        for a in E(dims[(X, Y)]):
            for b in E(dims[(Y, Z)]):
                ab = mulv(X, Y, Z, a, b)
                for c in E(dims[(Z, W)]):
                    if mulv(X, Z, W, ab, c) != mulv(X, Y, W, a, mulv(Y, Z, W, b, c)): bad += 1
    inv['nonassoc'] = bad
    # composition ranks of the full Hom spaces and of the radical
    R = {(X, Y): (E(dims[(X, Y)]) if X != Y else diagrad[X]) for X in range(n) for Y in range(n)}
    inv['comprank'] = tuple(rank([dict(enumerate(mulv(X, Y, Z, u, w))) for u in R[(X, Y)] for w in R[(Y, Z)]])
                            for X, Y, Z in itertools.product(range(n), repeat=3))
    R2 = {}
    for X, Z in itertools.product(range(n), repeat=2):
        R2[(X, Z)] = [dict(enumerate(mulv(X, Y, Z, u, w))) for Y in range(n) for u in R[(X, Y)] for w in R[(Y, Z)]]
    r2 = {xz: [ [v.get(i, 0) for i in range(dims[xz])] for v in elim(R2[xz], repr).values()] for xz in R2}
    R3 = {(X, Z): [dict(enumerate(mulv(X, Y, Z, u, w))) for Y in range(n) for u in r2[(X, Y)] for w in R[(Y, Z)]]
          for X, Z in itertools.product(range(n), repeat=2)}
    inv['rad2'] = tuple(len(r2[xz]) for xz in sorted(r2)); inv['rad3'] = tuple(rank(R3[xz]) for xz in sorted(R3))
    inv['dims'] = tuple(dims[xz] for xz in sorted(dims))
    return inv

def my_inv(Et):
    n = len(Et.T); dims = {xy: len(b) for xy, b in Et.bas.items()}
    diagrad = {}
    for X in range(n):
        # rad End(T_X) = chain maps whose identity-path coefficient on diagonal entries vanishes (homotopy-invariant)
        var, vix = Et.var[(X, X)]
        f = [sum(b.get(vix[v], 0) for v in var if v[3] == () and v[1] == v[2] and v[0] == min(Et.T[X][0])) for b in Et.bas[(X, X)]]
        diagrad[X] = [[Fraction(c) for c in v] for v in _null(f, dims[(X, X)])]
    return invariants(dims, Et.M, Et.one, n, diagrad)

def _null(f, d):
    ks = kernel([{0: c} if c else {} for c in f], d)
    return [[k.get(i, 0) for i in range(d)] for k in ks]

def ts_inv(Et, M=None, perm=None):
    """the same invariants on toolsmith's table (own code; reads Et.basis, Et.M, Et.one, Et.R)."""
    n = len(Et.T); M = M or Et.M
    dims = {(X, Y): len(Et.basis[(X, Y)]) for X in range(n) for Y in range(n)}
    diagrad = {X: [list(map(Fraction, v)) for v in Et.R[(X, X)]] for X in range(n)}
    return invariants(dims, M, Et.one, n, diagrad)

# ------------------------------------------------------------------ transport check
def transport(mine, Et, M=None, combs=None):
    """NO unless toolsmith's basis chain maps, in my coordinates, give invertible Phi and carry M_ts to my table.
    combs (controls only): {(X,Y): [comb]} replacing toolsmith's basis vectors of those slots, comb = {(d,i,j,path): c}.
    A basis vector that is not a chain map gives 'NO:chain(X,Y)' (round-151 review item 1; it used to abort)."""
    M = M or Et.M; n = len(Et.T); combs = combs or {}
    assert [mine.lab[X] for X in range(n)] == list(Et.lab), (mine.lab, Et.lab)
    Phi = {}
    for X, Y in itertools.product(range(n), repeat=2):
        var = Et.V[(X, Y)][0]
        cs = combs.get((X, Y)) or [{var[i]: c for i, c in enumerate(b) if c} for b in Et.basis[(X, Y)]]
        try: rows = [mine.vec_of(X, Y, cm) for cm in cs]
        except NotChain: return 'NO:chain(%d,%d)' % (X, Y)
        if len(rows) != len(mine.bas[(X, Y)]) or rank([dict(enumerate(r)) for r in rows]) != len(rows): return 'NO:Phi(%d,%d)' % (X, Y)
        Phi[(X, Y)] = rows
    bad = 0
    for X, Y, Z in itertools.product(range(n), repeat=3):
        for a, pa in enumerate(Phi[(X, Y)]):
            for b, pb in enumerate(Phi[(Y, Z)]):
                d = len(mine.bas[(X, Z)]); lhs = [Fraction(0)] * d
                for i, u in enumerate(pa):
                    if u:
                        for j, w in enumerate(pb):
                            if w:
                                for c, m in enumerate(mine.M[(X, Y, Z)][i][j]): lhs[c] += u * w * m
                rhs = [sum(M[(X, Y, Z)][a][b][c] * Phi[(X, Z)][c][o] for c in range(len(Phi[(X, Z)]))) for o in range(d)]
                if lhs != rhs: bad += 1
    return 'SAME' if bad == 0 else 'NO:%d products' % bad

# ------------------------------------------------------------------ plants on toolsmith's table
def plants(Et):
    n = len(Et.T); out = {}
    rad = lambda X, Y: Et.R[(X, Y)]
    # ASSOC: first single-constant change on a product of basis elements (X != Y != Z) that breaks associativity
    def assoc_of(M): return ts_inv(Et, M)['nonassoc']
    for X, Y, Z in itertools.product(range(n), repeat=3):
        if len({X, Y, Z}) < 3 or not (Et.basis[(X, Y)] and Et.basis[(Y, Z)] and Et.basis[(X, Z)]): continue
        M = copy.deepcopy(Et.M); M[(X, Y, Z)][0][0][0] += 1
        if assoc_of(M):
            out['ASSOC'] = (M, (Et.lab[X], Et.lab[Y], Et.lab[Z])); break
    # COMP: a nonzero product a.b (X,Y,Z distinct) set to 0 with associativity kept
    for X, Y, Z in itertools.product(range(n), repeat=3):
        if len({X, Y, Z}) < 3: continue
        hit = False
        for a in range(len(Et.basis[(X, Y)])):
            for b in range(len(Et.basis[(Y, Z)])):
                if any(Et.M[(X, Y, Z)][a][b]):
                    M = copy.deepcopy(Et.M); M[(X, Y, Z)][a][b] = [Fraction(0)] * len(M[(X, Y, Z)][a][b])
                    if assoc_of(M) == 0:
                        out['COMP'] = (M, (Et.lab[X], Et.lab[Y], Et.lab[Z])); hit = True; break
            if hit: break
        if hit: break
    # SCALE: basis element 0 of one off-diagonal slot (X0,Y0) replaced by 2x consistently (isomorphic table)
    for X0, Y0 in itertools.product(range(n), repeat=2):
        if X0 != Y0 and Et.basis[(X0, Y0)] and any(any(Et.M[(X0, Y0, Z)][0][b]) for Z in range(n) if Z not in (X0, Y0) for b in range(len(Et.basis[(Y0, Z)]))):
            break
    M = copy.deepcopy(Et.M); t = Fraction(2)
    for (X, Y, Z), T in M.items():
        for a in range(len(T)):
            for b in range(len(T[a])):
                v = list(T[a][b])
                if (X, Y) == (X0, Y0) and a == 0: v = [t * c for c in v]
                if (Y, Z) == (X0, Y0) and b == 0: v = [t * c for c in v]
                if (X, Z) == (X0, Y0): v[0] = v[0] / t
                T[a][b] = v
    out['SCALE'] = (M, (Et.lab[X0], Et.lab[Y0]))
    return out

# ------------------------------------------------------------------ the E-357 steps, regenerated from library calls
WALKS = {'b': ('303305000', True, 'F6 F11 F7 F11 F7 F7 F3 F3 F4 F7'), 'a': ('303500030', False, 'F1 F1 F4 F3 F1 F8')}
def steps(w):
    root, dual, moves = WALKS[w]
    X = nk.LinearNakayamaAlgebra.fromClassName(root)
    if dual: X = pathAlgebra.dualPathAlgebra(X)
    for d, mv in enumerate(moves.split(), 1):
        k = int(mv[1:]); assert mutation.mutationIsPossibleAtVertex(X, k)
        ch = reduction.reducePathAlgebra(mutation.quiverMutationAtVertex(X, k))
        yield d, mv, X, k, ch
        X = ch

def child_cartan(ch):
    C = PathCat(ch.quiver, procedure.relationsFrom(ch)); return {(x, y): C.dim(x, y) for x in C.V for y in C.V}

def main(which):
    sys.path.insert(0, 'workshop/rounds/149')
    import toolsmith_si as TS                                  # the object under test
    tally = collections.Counter()
    for w in which:
        for d, mv, A, k, ch in steps(w):
            t0 = time.time()
            mine = EndTab(A, k).table()
            r = TS.certify(A, k, ch); Et = r['table']
            myc = {(mine.lab[X], mine.lab[Y]): len(mine.bas[(X, Y)]) for X in range(len(mine.T)) for Y in range(len(mine.T))}
            cc = child_cartan(ch)
            dims_eq = myc == r['cartanEnd']
            ch_rel = 'C' if all(myc[(x, y)] == cc[(x, y)] for x, y in cc) else ('C^T' if all(myc[(y, x)] == cc[(x, y)] for x, y in cc) else 'neither')
            im, it = my_inv(mine), ts_inv(Et)
            inv_eq = im == it
            tr = transport(mine, Et)
            P = plants(Et); pl = []
            for name in ('ASSOC', 'COMP', 'SCALE'):
                if name not in P: pl.append('%s:none' % name); continue
                M, where = P[name]; ip = ts_inv(Et, M)
                verdict_inv = 'SAME' if ip == im else 'NO(' + ','.join(kk for kk in im if im[kk] != ip[kk]) + ')'
                pl.append('%s%s inv %s tran %s' % (name, where, verdict_inv, transport(mine, Et, M).split(' ')[0]))
                tally[(name, verdict_inv.split('(')[0], transport(mine, Et, M).split(':')[0])] += 1
            tally[('real', dims_eq, inv_eq, tr)] += 1
            print('%s%d %-4s k=%d | dims %s (sum %d) childCartan=%s | mine: unit %s nonassoc %d | ts: nonassoc %d iso %s cert %s'
                  ' | INV %s | TRAN %s | %s (%.1f s)' % (
                      w, d, mv, k, 'EQ' if dims_eq else 'DIFF', sum(myc.values()), ch_rel, im['unit'], im['nonassoc'],
                      r['nonassoc'], r['iso'], r['certified'], 'SAME' if inv_eq else 'DIFF', tr, ' ; '.join(pl), time.time() - t0),
                  flush=True)
    print('tally:', dict(tally))

def pdrop(which):
    """control for the Hom-dimension comparison: MY End(T) built on the parent with one relation generator dropped,
    against toolsmith's certify() dims on the true parent.  Truth: DIFF unless the dropped generator is redundant
    (parent Cartan unchanged, own PathCat); counted separately."""
    sys.path.insert(0, 'workshop/rounds/149')
    import toolsmith_si as TS
    tally = collections.Counter()
    for w in which:
        for d, mv, A, k, ch in steps(w):
            ts = TS.certify(A, k, ch)['cartanEnd']; R = procedure.relationsFrom(A)
            C0 = PathCat(A.quiver, R); c0 = {xy: C0.dim(*xy) for xy in C0.P}
            for i in range(len(R)):
                R2 = R[:i] + R[i + 1:]; C1 = PathCat(A.quiver, R2)
                red = all(C1.dim(*xy) == c0[xy] for xy in c0)
                m = EndTab(A, k, R2)
                myc = {(m.lab[X], m.lab[Y]): len(m.bas[(X, Y)]) for X in range(len(m.T)) for Y in range(len(m.T))}
                tally[('redundant' if red else 'parent changed', 'dims EQ' if myc == ts else 'dims DIFF')] += 1
    print('PDROP tally:', dict(tally))

if __name__ == '__main__':
    m = sys.argv[1] if len(sys.argv) > 1 else 'all'; t0 = time.time()
    if m == 'pdrop': pdrop(['b', 'a'])
    else: main(['b', 'a'] if m == 'all' else [m])
    print('time %.0f s' % (time.time() - t0))
