"""Round 157 (skeptic), T5 / H-023, F-059 non-author replication at depth 4: OWN isomorphism certificate
"library child (reducePathAlgebra o quiverMutationAtVertex) ~ End(T)" on the 22 depth-4 hit steps of E-390 / E-392.

Independent of the toolsmith's Lemma-H certificate (E-389/E-392) and of the library's Groebner `iso`:
  * End(T): my round-151 EndTab (workshop/rounds/151/skeptic_endtab.py, my code): T = T^+_k (+) P_i, Hom in K^b(proj)
    of the PARENT = chain maps / homotopies, composition "f then g".  No Lemma H, no library ideal code.
  * the map: unknown arrow images x_a in Hom(T_x, T_y) (all coordinates), torus-normalised on a spanning forest of the
    arrows whose Hom slot is 1-dimensional (those coefficients are forced nonzero); child relations evaluated in MY table
    give polynomial equations, solved by sympy (a third-party solver; it only PROPOSES a point).
  * the certificate (exact Fractions, my code): (REL) every child relation is 0 in my table at the point,
    (SPAN) per slot x != y the arrow images and rad^2 span Hom(T_x, T_y), (DIM) dim child = dim End(T) slotwise
    (child Cartan by my own PathCat).  REL+SPAN: kQ/I -> End(T) surjective; DIM: bijective.  YES needs all three.
  NO = no certified point found (not a proof of non-isomorphism).
Controls (truth known independently of this test):
  * truth NO: flat degenerations of the child's ideal (round-154 skeptic_degen.degenerations, my code) with
    delta = dim Der_E different from the child's (E-387's derE): not isomorphic to the child; since the child gets an
    exact YES here, they are not isomorphic to End(T).  Same-profile ones (B'-type, E-390) are the hard ones.
  * truth YES: the child's relations pushed through a random automorphism of kQ (a -> c_a a + lam q, q a path of length >= 2
    parallel to a, torus c_a; parallel ARROWS are not mixed, so the map is invertible) -- an isomorphic presentation, so a NO would be a completeness failure of the solver.
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_iso.py [--plants K] [--degen T] [--only ROOT] [--broken span|binom|rand]
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/skeptic_iso.py e357 [--plants K]   (F-059's 16 rows)
"""
import sys, time, random, itertools, collections, warnings
from fractions import Fraction
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/151')
warnings.simplefilter('ignore')
import sympy as sp
import skeptic_endtab as ET                    # my round-151 End(T) (own path category, own chain maps)
from quivermutation import nakayama as nk, mutation, reduction, procedure

HITS = [('303500030', 'F1F1F4F3', 'a4 (diamond, calibration)'), ('303500030', 'F1F1F3F4', 'diamond'),
        ('303500030', 'F1F3F4F1', 'diamond'), ('303500030', 'F4F8F9F4', 'diamond'), ('303500030', 'F4F4F8F9', 'other'),
        ('303500030', 'F4F4F9F8', 'other'), ('10:505', 'F3F3F5F6', 'other'), ('10:505', 'F3F5F6F3', 'other'),
        ('10:1664', 'F2F2F4F5', 'diamond'), ('10:1664', 'F2F2F5F4', 'diamond'), ('10:1664', 'F2F4F5F2', 'diamond'),
        ('10:2154', 'F1F1F3F4', 'diamond'), ('10:2154', 'F1F1F4F3', 'diamond'), ('10:2154', 'F1F3F4F1', 'diamond'),
        ('10:3173', 'F1F1F5F6', 'other'), ('10:3173', 'F1F1F6F5', 'other'), ('10:3984', 'F3F3F6F7', 'other'),
        ('10:3984', 'F3F3F7F6', 'other'), ('11:6656', 'F2F2F6F7', 'other'), ('11:6656', 'F2F2F7F6', 'other'),
        ('11:12694', 'F4F4F7F8', 'other'), ('11:12694', 'F4F4F8F7', 'other')]

def root(name):
    if ':' in name:
        n, i = map(int, name.split(':')); return nk.LinearNakayamaAlgebra.allOfLength(n)[i]
    return nk.LinearNakayamaAlgebra.fromClassName(name)

def step(name, word):
    ks = [int(x) for x in word.split('F')[1:]]; A = root(name)
    for j, k in enumerate(ks):
        assert mutation.mutationIsPossibleAtVertex(A, k), 'gate refuses'
        ch = reduction.reducePathAlgebra(mutation.quiverMutationAtVertex(A, k))
        if j == len(ks) - 1: return A, k, ch
        A = ch

# ------------------------------------------------------------------ table arithmetic (works for Fraction or sympy)
class Tab:
    def __init__(s, Et):
        s.Et = Et; n = len(Et.T); s.ix = {Et.lab[X]: X for X in range(n)}
        s.dim = {(Et.lab[X], Et.lab[Y]): len(Et.bas[(X, Y)]) for X in range(n) for Y in range(n)}
        s.V = list(Et.lab)
        for x in s.V: assert s.dim[(x, x)] == 1, 'End(T_x) != k'
        # rad^2 per slot (x != y): products through a third object (End(T_z) = k, acyclic: rad = off-diagonal Hom)
        s.R2 = {}
        for x, y in itertools.product(s.V, repeat=2):
            if x == y or not s.dim[(x, y)]: continue
            rows = []
            for z in s.V:
                if z in (x, y) or not s.dim[(x, z)] or not s.dim[(z, y)]: continue
                for a in range(s.dim[(x, z)]):
                    for b in range(s.dim[(z, y)]):
                        rows.append(s.mul(x, z, y, s.e(x, z, a), s.e(z, y, b)))
            s.R2[(x, y)] = rows
    def e(s, x, y, a): return [Fraction(int(i == a)) for i in range(s.dim[(x, y)])]
    def mul(s, x, y, z, u, w, zero=Fraction(0)):
        M = s.Et.M[(s.ix[x], s.ix[y], s.ix[z])]; out = [zero] * s.dim[(x, z)]
        for a, ua in enumerate(u):
            if ua == 0: continue
            for b, wb in enumerate(w):
                if wb == 0: continue
                for c, m in enumerate(M[a][b]):
                    if m: out[c] = out[c] + ua * wb * m
        return out

def evalpath(tab, X, p, zero):
    v = X[p[0]]; x = p[0][0]
    for a in p[1:]:
        v = tab.mul(x, a[0], a[1], v, X[a], zero)
    return v, p[0][0], p[-1][1]

def evalrel(tab, X, r, zero):
    tot = None
    for p, c in r.items():
        v, x, y = evalpath(tab, X, p, zero)
        v = [c * t for t in v]
        tot = v if tot is None else [a + b for a, b in zip(tot, v)]
    return tot

BROKEN = [None]   # planted bugs (controls): 'span' = skip SPAN; 'binom' = binomial relations ignored (solve and check);
                  # 'rand' = solver output ignored (random point), so only the exact REL leg can reject
def certify(tab, arrows, rels, X):
    """exact check of a proposed point X (arrow -> Fraction coords). returns '' if YES else the failing leg."""
    for r in rels:
        if BROKEN[0] == 'binom' and len(r) > 1: continue
        if any(t != 0 for t in evalrel(tab, X, {p: Fraction(c) for p, c in r.items()}, Fraction(0))): return 'REL'
    for (x, y), R2 in tab.R2.items():
        if BROKEN[0] == 'span': break
        rows = [dict(enumerate(v)) for v in R2] + [dict(enumerate(X[a])) for a in arrows if (a[0], a[1]) == (x, y)]
        if ET.rank(rows) != tab.dim[(x, y)]: return 'SPAN'
    return ''

def child_dims(nodes, arrows, rels):
    import networkx as nx
    Q = nx.MultiDiGraph(); Q.add_nodes_from(nodes)
    for a in arrows: Q.add_edge(a[0], a[1], key=a[2])
    C = ET.PathCat(Q, rels); return {(x, y): C.dim(x, y) for x in C.V for y in C.V}

def find_iso(tab, nodes, arrows, rels, rng, draws=6):
    """YES (exact certificate) / NO:<why>."""
    cd = child_dims(nodes, arrows, rels)
    if any(cd[xy] != tab.dim.get(xy, 0) for xy in cd) or sum(cd.values()) != sum(tab.dim.values()): return 'NO:DIM'
    for a in arrows:
        if not tab.dim[(a[0], a[1])]: return 'NO:DIM'
    # unknowns, torus normalisation on a spanning forest of 1-dim arrow slots
    par = {v: v for v in nodes}
    def find(v):
        while par[v] != v: v = par[v]
        return v
    syms = []; X = {}
    for a in sorted(arrows, key=lambda a: (tab.dim[(a[0], a[1])], repr(a))):
        d = tab.dim[(a[0], a[1])]
        if d == 1 and find(a[0]) != find(a[1]):
            par[find(a[0])] = find(a[1]); X[a] = [sp.Integer(1)]; continue
        vs = [sp.Symbol('t%d' % (len(syms) + j)) for j in range(d)]; syms += vs; X[a] = vs
    eqs = []
    if BROKEN[0] == 'binom': rels = [r for r in rels if len(r) == 1]
    for r in rels:
        v = evalrel(tab, X, {p: sp.Rational(c.numerator, c.denominator) if isinstance(c, Fraction) else sp.Integer(c)
                             for p, c in r.items()}, sp.Integer(0))
        eqs += [sp.expand(t) for t in v if sp.expand(t) != 0]
    eqs = list(dict.fromkeys(eqs))
    if not eqs or BROKEN[0] == 'rand': sols = [{}]
    else:
        try: sols = sp.solve(eqs, syms, dict=True)
        except Exception as ex: return 'NO:solver(%s)' % type(ex).__name__
    if not sols: return 'NO:nosolution'
    why = collections.Counter()
    for sol in sols:
        for _ in range(draws):
            free = {s: sp.Integer(rng.choice((1, 2, 3, -1, -2, 5, 7))) for s in syms if s not in sol}
            pt = {}
            ok = True
            for a, vs in X.items():
                row = []
                for t in vs:
                    val = sp.nsimplify(sp.sympify(t).subs(sol).subs(free)) if not isinstance(t, sp.Integer) else t
                    if not val.is_Rational: ok = False; break
                    row.append(Fraction(int(val.p), int(val.q)))
                if not ok: break
                pt[a] = row
            if not ok: why['nonrational'] += 1; continue
            f = certify(tab, arrows, rels, pt)
            if not f: return 'YES'
            why[f] += 1
    return 'NO:' + ','.join('%s%d' % kv for kv in sorted(why.items()))

# ------------------------------------------------------------------ truth-YES plants: automorphism of kQ
def auto_plant(nodes, arrows, rels, rng):
    from collections import defaultdict
    import networkx as nx
    Q = nx.MultiDiGraph(); Q.add_nodes_from(nodes)
    for a in arrows: Q.add_edge(a[0], a[1], key=a[2])
    C = ET.PathCat(Q, [])
    img = {}
    for a in arrows:
        c = Fraction(rng.choice((1, 2, 3, -1, -2, 1, 1)))
        img[a] = {(a,): c}
        par_ = [q for q in C.P[(a[0], a[1])] if len(q) >= 2]   # q in rad^2: unitriangular, so an automorphism
        if par_ and rng.random() < 0.8:
            q = rng.choice(par_); img[a][q] = img[a].get(q, 0) + Fraction(rng.choice((1, -1, 2, 3)))
    out = []
    for r in rels:
        tot = defaultdict(Fraction)
        for p, c in r.items():
            terms = {(): Fraction(c)}
            for b in p:
                nt = defaultdict(Fraction)
                for pre, cc in terms.items():
                    for s, d in img[b].items(): nt[pre + s] += cc * d
                terms = nt
            for pp, cc in terms.items(): tot[pp] += cc
        out.append({p: c for p, c in tot.items() if c})
    return out

def main():
    a = sys.argv[1:]
    K = int(a[a.index('--plants') + 1]) if '--plants' in a else 3
    TD = int(a[a.index('--degen') + 1]) if '--degen' in a else 0
    only = a[a.index('--only') + 1] if '--only' in a else None
    if '--broken' in a: BROKEN[0] = a[a.index('--broken') + 1]; print('PLANTED VERIFIER BUG:', BROKEN[0])
    if TD:
        sys.path.insert(0, 'workshop/rounds/154'); sys.path.insert(0, 'workshop/rounds/153')
        import skeptic_degen as D; import experimentalist_bprime as BP; from experimentalist_bprime import R143
        D.SPARSE[0] = True
    tally = collections.Counter(); T0 = time.time()
    if a and a[0] == 'e357':   # F-059's own scope: the 16 rows of E-357 (14 J = 0 steps + b6, a6 J != 0), round-151 steps()
        for w in ('b', 'a'):
            for d, mv, A, k, ch in ET.steps(w):
                rng = random.Random(157); nodes = sorted(ch.quiver.nodes); arrows = sorted(ch.quiver.edges(keys=True))
                rels = [dict(r) for r in procedure.relationsFrom(ch)]; tab = Tab(ET.EndTab(A, k).table())
                v = find_iso(tab, nodes, arrows, rels, rng)
                pv = collections.Counter(find_iso(tab, nodes, arrows, auto_plant(nodes, arrows, rels, rng), rng).split('(')[0] for _ in range(K))
                tally[('e357 row', 'J!=0 row' if (w, d) in (('b', 6), ('a', 6)) else 'J=0 row', v.split('(')[0])] += 1
                for kk, c in pv.items(): tally[('auto plant (truth YES)', kk)] += c
                print('%s%-2d %-4s k=%-2d dimE %3d  child: %-4s  auto-plants %s' % (w, d, mv, k, sum(tab.dim.values()), v, dict(pv)), flush=True)
        HITS_ = []
    else: HITS_ = HITS
    for name, word, cls in HITS_:
        if only and name != only: continue
        t0 = time.time(); rng = random.Random(157)
        A, k, ch = step(name, word)
        nodes = sorted(ch.quiver.nodes); arrows = sorted(ch.quiver.edges(keys=True)); rels = [dict(r) for r in procedure.relationsFrom(ch)]
        tab = Tab(ET.EndTab(A, k).table())
        v = find_iso(tab, nodes, arrows, rels, rng); tally[('child', cls.split()[0], v.split('(')[0])] += 1
        pv = collections.Counter(find_iso(tab, nodes, arrows, auto_plant(nodes, arrows, rels, rng), rng).split('(')[0] for _ in range(K))
        for kk, c in pv.items(): tally[('auto plant (truth YES)', kk)] += c
        line = '%-10s %-9s %-26s k=%-2d dimE %3d  child: %-4s  auto-plants %s' % (name, word, cls, k, sum(tab.dim.values()), v, dict(pv))
        if TD:
            d0 = BP.derE(nodes, arrows, rels); P0 = R143.profile_alg(nodes, arrows, rels); dv = collections.Counter()
            for how, R2 in D.degenerations(nodes, arrows, rels, TD, random.Random(154)):
                d = BP.derE(nodes, arrows, R2)
                if d == d0: dv['delta equal (truth open)', find_iso(tab, nodes, arrows, R2, rng).split(':')[0]] += 1; continue
                sp_ = 'same profile' if R143.profile_alg(nodes, arrows, R2) == P0 else 'profile differs'
                vv = find_iso(tab, nodes, arrows, R2, rng)
                dv[('delta differs (truth NO)', sp_, vv.split('(')[0])] += 1
            for kk, c in dv.items(): tally[('degeneration',) + tuple(kk)] += c
            line += '  degenerations %s' % dict(dv)
        print(line + '  [%.1f s]' % (time.time() - t0), flush=True)
    print('total %.0f s' % (time.time() - T0))
    for kk, c in sorted(tally.items(), key=str): print('  %5d  %s' % (c, kk))

if __name__ == '__main__':
    main()
