"""Round 161 (skeptic), T5 / H-023 / F-060: a non-author certificate "library child ~ End(T)" by honest MODULE theory.

No chain complexes, no homotopies, no Lemma H formula, no code of rounds 149-157, no library ideal code.
Idea: Hom_A(-, A) sends T = (+)_{x != k} P_x (+) cone-shift( (+)_j P_{t(a_j)} -> P_k ) (a_j: the arrows out of k) to complexes
of LEFT modules; the k-summand becomes  delta: A e_k -> (+)_j A e_{t(a_j)},  s |-> (s a_j)_j,  and J = ker delta.  If J = 0
the k-summand is the honest left module M = coker(delta), so with N_x = A e_x (x != k), N_k = M,
    e_x End(T) e_y = Hom_A(N_x, N_y)        (x ~> y in traversal order; a path p: x ~> y acts by s |-> s p).
Modules are quiver representations with explicit matrices over Q (exact); Hom is the solution space of the intertwiner equations.

Legs, for a candidate B = kQ_c / I_c on the same vertices (all evaluated, the set of failing legs is returned):
  J     delta injective (else N_k is not the k-summand and T is not tilting)
  EXT   Ext^1(N_k, N_x) = coker( (+)_j e_{t(a_j)} N_x -> e_k N_x ) = 0 for all x.  J + EXT + the sequence
        0 -> A e_k -> (+) A e_{t(a_j)} -> M -> 0 say that N is a classical (pd <= 1) tilting left A-module.
  MOR   every arrow image is a homomorphism (intertwines all arrows)
  REL   every relation of B is 0 on N                              => algebra map kQ_c/I_c -> End(N)
  SURJ  the images of paths span Hom(N_x, N_y) for all x, y        => onto
  DIM   dim e_x B e_y = dim Hom(N_x, N_y) for all x, y (own ideal recursion, acyclic Q_c)   => bijective
YES iff no leg fails: B ~ End(T) as an algebra, vertex-preserving.  NO = not certified by this arrow map (fixed map, so an
isomorphic but differently scaled presentation is also refused).

SAMPLING RULE: for n in (10, 11) and index i: rng = random.Random('skeptic161:<n>:<i>'); LNA index uniform in allOfLength(n);
depth d in 1..4 with weights 1:2:3:4; walk d F moves, each uniform among the gate-admitted vertices; the LAST move is the sampled
step.  A stuck or cyclic walk is redrawn from the same rng (<= 50 times).  Independent of sharding.  (Uniform on walks, not on steps.)

usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py sample N LO HI [--plants] [--degen K] [--plan]
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py controls     # hand example, 7 known J = 1 steps
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py hits         # the 22 depth-4 hit steps of E-390 and
                                # their same-Cartan same-profile non-isomorphic degenerations (the B'-type plants)
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py classify N LO HI    # (revision) redraw the sample
                                # steps and count AMBIGUOUS children: some arrow is parallel to another path
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py listed       # (revision) the 129 depth-4 steps E-392's
                                # seeded outputs list as "held-out plant(s)"; one line and key per step, overlap with E-395's 37
  .venv/bin/python -W ignore workshop/rounds/161/skeptic_endmod.py tally FILES...           # sum shards, distinct steps
"""
import sys, time, random, collections, json, zlib, warnings
from fractions import Fraction as Fr
sys.path.insert(0, '.'); warnings.simplefilter('ignore')
import networkx as nx
from quivermutation import procedure as pr, mutation, reduction, invariants, nakayama as nk, arrowPaths as ap

# ------------------------------------------------------------------ exact sparse linear algebra (dict index -> int/Fraction)
def axpy(v, c, w):
    for i, e in w.items():
        t = v.get(i, 0) + c * e
        if t: v[i] = t
        else: v.pop(i, None)
class Span:
    """fully reduced echelon basis; red(v) = canonical representative mod the span."""
    def __init__(s): s.piv = {}
    def red(s, v):
        v = dict(v)
        for i in [i for i in v if i in s.piv]: axpy(v, -v[i], s.piv[i])
        return v
    def add(s, v):
        v = s.red(v)
        if not v: return False
        i = max(v); c = v[i]
        if c != 1: v = {j: (e // c if isinstance(e, int) and isinstance(c, int) and e % c == 0 else Fr(e) / c) for j, e in v.items()}
        for w in s.piv.values():
            if i in w: axpy(w, -w[i], v)
        s.piv[i] = v; return True
    def __len__(s): return len(s.piv)

# ------------------------------------------------------------------ bound path algebra of an acyclic quiver
class Alg:
    """kQ/I slotwise.  I(x,y) = sum_{a: x->u} a I(u,y) + span{ r v : r relation out of x } -- recursion over a reverse topological order."""
    def __init__(s, nodes, arrows, rels):
        s.V = sorted(nodes); s.arrows = sorted(tuple(a) for a in arrows)
        G = nx.MultiDiGraph(); G.add_nodes_from(s.V)
        for a in s.arrows: G.add_edge(a[0], a[1])
        order = list(reversed(list(nx.topological_sort(G))))              # raises on a cycle
        out = collections.defaultdict(list)
        for a in s.arrows: out[a[0]].append(a)
        s.P = {(x, y): [] for x in s.V for y in s.V}
        for x in order:
            s.P[(x, x)] = [()]
            for a in out[x]:
                for y in s.V: s.P[(x, y)] += [(a,) + p for p in s.P[(a[1], y)]]
        s.ix = {xy: {p: i for i, p in enumerate(ps)} for xy, ps in s.P.items()}
        rout = collections.defaultdict(list)
        for r in rels:
            q = next(iter(r)); assert all(p[0][0] == q[0][0] and p[-1][1] == q[-1][1] for p in r), 'relation not uniform'
            rout[q[0][0]].append((q[-1][1], r))
        s.I = {}
        for x in order:
            for y in s.V:
                S = Span(); ix = s.ix[(x, y)]
                if ix:
                    for a in out[x]:
                        ps = s.P[(a[1], y)]
                        for w in s.I[(a[1], y)].piv.values(): S.add({ix[(a,) + ps[i]]: c for i, c in w.items()})
                    for z, r in rout[x]:
                        for v in s.P[(z, y)]: S.add({ix[p + v]: c for p, c in r.items()})
                s.I[(x, y)] = S
        s.B = {xy: [i for i in range(len(ps)) if i not in s.I[xy].piv] for xy, ps in s.P.items()}
        s.pos = {xy: {i: j for j, i in enumerate(b)} for xy, b in s.B.items()}
    def dim(s, x, y): return len(s.B[(x, y)])
    def vec(s, comb, x, y):
        """coordinates of a combination of paths x ~> y in the basis s.B[(x,y)]"""
        v = {}; ix = s.ix[(x, y)]
        for p, c in comb.items(): axpy(v, c, {ix[p]: 1})
        return {s.pos[(x, y)][i]: c for i, c in s.I[(x, y)].red(v).items()}

# ------------------------------------------------------------------ left modules = representations; arrow a: u -> v acts M_v -> M_u
class Rep:
    def __init__(s, dim, act): s.dim, s.act = dim, act                     # act[a] = list over basis of M_v of sparse vectors in M_u
def lin(M, v):
    out = {}
    for i, c in v.items(): axpy(out, c, M[i])
    return out
def proj(A, x):
    bas = lambda v: [A.P[(v, x)][i] for i in A.B[(v, x)]]
    return Rep({v: A.dim(v, x) for v in A.V}, {a: [A.vec({(a,) + p: 1}, a[0], x) for p in bas(a[1])] for a in A.arrows})
def rmul(A, x, y, comb):
    """A e_x -> A e_y, s |-> s comb  (comb: combination of paths x ~> y); morphism = {v: list of sparse vectors}"""
    return {v: [A.vec({A.P[(v, x)][i] + q: c for q, c in comb.items()}, v, y) for i in A.B[(v, x)]] for v in A.V}
def is_hom(A, X, Y, f):
    return all(lin(f[a[0]], X.act[a][b]) == lin(Y.act[a], f[a[1]][b]) for a in A.arrows for b in range(X.dim[a[1]]))
def hom(A, X, Y, basis=False):
    """dim (or a basis) of Hom_A(X, Y): the intertwiner equations, nothing else."""
    unk = {}
    for v in A.V:
        for i in range(X.dim[v]):
            for j in range(Y.dim[v]): unk[(v, i, j)] = len(unk)
    S = Span()
    for a in A.arrows:
        u, v = a[0], a[1]
        for b in range(X.dim[v]):
            eq = collections.defaultdict(dict)
            for i, c in X.act[a][b].items():
                for j in range(Y.dim[u]): axpy(eq[j], c, {unk[(u, i, j)]: 1})
            for m in range(Y.dim[v]):
                for j, c in Y.act[a][m].items(): axpy(eq[j], -c, {unk[(v, b, m)]: 1})
            for e in eq.values(): S.add(e)
    if not basis: return len(unk) - len(S)
    out = []; names = {i: k for k, i in unk.items()}
    for free in range(len(unk)):
        if free in S.piv: continue
        f = {v: [{} for _ in range(X.dim[v])] for v in A.V}
        for i in [free] + [p for p, w in S.piv.items() if free in w]:
            v, r, j = names[i]; f[v][r][j] = 1 if i == free else -S.piv[i][free]
        out.append(f)
    return out
def comp(f, g): return {v: [lin(g[v], r) for r in f[v]] for v in f}          # f then g
def flat(f): return {(v, i, j): c for v in f for i, r in enumerate(f[v]) for j, c in r.items()}

# ------------------------------------------------------------------ N = (+) N_x from the parent
def clean(rels): return [{tuple(tuple(a) for a in p): (int(c) if Fr(c).denominator == 1 else Fr(c)) for p, c in r.items() if c} for r in rels if r]
class Tilt:
    def __init__(s, nodes, arrows, rels, k):
        A = s.A = Alg(nodes, arrows, rels); s.k = k; s.rels = rels
        s.out = [a for a in A.arrows if a[0] == k]; s.inn = [a for a in A.arrows if a[1] == k]
        s.N = {x: proj(A, x) for x in A.V if x != k}
        Pk = proj(A, k); off = {}; big = {v: 0 for v in A.V}
        for j, a in enumerate(s.out):
            for v in A.V: off[(j, v)] = big[v]; big[v] += A.dim(v, a[1])
        dl = [rmul(A, k, a[1], {(a,): 1}) for a in s.out]
        s.J = 0; im = {}
        for v in A.V:
            S = im[v] = Span()
            for i in range(Pk.dim[v]):
                w = {off[(j, v)] + m: c for j in range(len(s.out)) for m, c in dl[j][v][i].items()}
                if not S.add(w): s.J += 1
        keep = {v: [i for i in range(big[v]) if i not in im[v].piv] for v in A.V}
        ps = {v: {i: m for m, i in enumerate(keep[v])} for v in A.V}
        s.pr = lambda v, w: {ps[v][i]: c for i, c in im[v].red(w).items()}   # projection (+)_j A e_{t(a_j)} -> M at vertex v
        where = {(v, off[(j, v)] + m): (j, m) for j, a in enumerate(s.out) for v in A.V for m in range(A.dim(v, a[1]))}
        act = {}
        for a in A.arrows:
            act[a] = []
            for i in keep[a[1]]:
                j, m = where[(a[1], i)]; w = s.N[s.out[j][1]].act[a][m]
                act[a].append(s.pr(a[0], {off[(j, a[0])] + q: c for q, c in w.items()}))
        s.N[k] = Rep({v: len(keep[v]) for v in A.V}, act); s.keep, s.where, s.off = keep, where, off
        for x in A.V:                                                     # self-check: the parent's relations act as 0 on every N_x
            X = s.N[x]
            for r in rels:
                y = next(iter(r))[-1][1]
                for b in range(X.dim[y]):
                    tot = {}
                    for p, c in r.items():
                        v = {b: 1}
                        for a in reversed(p): v = lin(X.act[a], v)
                        axpy(tot, c, v)
                    assert not tot, 'N_x is not a module over kQ/I'
        s.ext = 0
        for x in A.V:                                                     # Ext^1(N_k, N_x)
            S = Span()
            for a in s.out:
                for w in s.N[x].act[a]: S.add(w)
            s.ext += s.N[x].dim[k] - len(S)
        s.H = {(x, y): hom(A, s.N[x], s.N[y]) for x in A.V for y in A.V}
    def ident(s, x): return {v: [{i: 1} for i in range(s.N[x].dim[v])] for v in s.A.V}
    def images(s):
        """child arrow (tail, head, key) -> morphism, from the documented key order of procedure._Arrows
        (carried, flips, composites, relation arrows; each in the order declared).  Only a guess: the legs decide."""
        A, k = s.A, s.k; ent = []
        for o, a in enumerate(A.arrows):
            if k not in (a[0], a[1]): ent.append((a[0], a[1], 0, (o,), rmul(A, a[0], a[1], {(a,): 1})))
        for j, a in enumerate(s.out):                                     # A e_{t(a)} -> M: the j-th coprojection
            t = a[1]; ent.append((t, k, 1, (j,), {v: [s.pr(v, {s.off[(j, v)] + i: 1}) for i in range(A.dim(v, t))] for v in A.V}))
        for o, b in enumerate(s.inn):
            for j, a in enumerate(s.out): ent.append((b[0], a[1], 2, (o, j), rmul(A, b[0], a[1], {(b, a): 1})))
        o = 0
        for r in s.rels:
            if next(iter(r))[0][0] != k: continue
            t = next(iter(r))[-1][1]                                      # M -> A e_t, (s_j) |-> sum s_j (r / a_j)
            fs = [rmul(A, a[1], t, {p[1:]: c for p, c in r.items() if p[0] == a}) for a in s.out]
            f = {v: [fs[s.where[(v, i)][0]][v][s.where[(v, i)][1]] for i in s.keep[v]] for v in A.V}
            ent.append((k, t, 3, (o,), f)); o += 1
        cnt = collections.Counter(); phi = {}
        for t, h, _, _, f in sorted(ent, key=lambda e: e[:4]): phi[(t, h, cnt[(t, h)])] = f; cnt[(t, h)] += 1
        return phi

def certify(T, nodes, arrows, rels, phi=None):
    """set of failing legs ('' none = YES)."""
    A = T.A; bad = set(); V = A.V
    assert sorted(nodes) == V
    if T.J: bad.add('J')
    if T.ext: bad.add('EXT')
    full = phi or T.images(); ph = {}
    for a in arrows:
        f = full.get(a)
        if f is None:                                                     # arrow unknown to the mutation: a generic homomorphism
            f = {v: [{} for _ in range(T.N[a[0]].dim[v])] for v in V}
            for m, g in enumerate(hom(A, T.N[a[0]], T.N[a[1]], True)):
                for v in V:
                    for i in range(len(f[v])): axpy(f[v][i], m + 1, g[v][i])
        if not is_hom(A, T.N[a[0]], T.N[a[1]], f): bad.add('MOR')
        ph[a] = f
    for r in rels:
        tot = {}
        for p, c in r.items():
            f = ph[p[0]]
            for a in p[1:]: f = comp(f, ph[a])
            axpy(tot, c, flat(f))
        if tot: bad.add('REL'); break
    out = collections.defaultdict(list)
    for a in arrows: out[a[0]].append(a)
    for x in V:
        S = collections.defaultdict(Span); q = [(x, T.ident(x))]; S[x].add({repr(i): c for i, c in flat(q[0][1]).items()})
        while q:
            y, f = q.pop()
            for a in out[y]:
                g = comp(f, ph[a]); w = {repr(i): c for i, c in flat(g).items()}
                if S[a[1]].add(w): q.append((a[1], g))
        if any(len(S[y]) != T.H[(x, y)] for y in V): bad.add('SURJ')
    G = nx.MultiDiGraph(); G.add_edges_from((a[0], a[1]) for a in arrows)
    if not nx.is_directed_acyclic_graph(G): bad.add('CYCLIC'); return bad
    B = Alg(nodes, arrows, rels)
    if any(B.dim(x, y) != T.H[(x, y)] for x in V for y in V): bad.add('DIM')
    return bad

# ------------------------------------------------------------------ library side: steps, children (shared input), truth oracles
def data(A): return sorted(A.quiver.nodes), sorted(tuple(a) for a in A.quiver.edges(keys=True)), clean(pr.relationsFrom(A))
def child_of(A, k):
    raw = mutation.quiverMutationAtVertex(A, k)
    if any(ap.isIllegalRelation(raw.quiver, r) for r in pr.relationsFrom(raw)): return None, None
    return raw, reduction.reducePathAlgebra(raw)
def acyclic(A): return nx.is_directed_acyclic_graph(A.quiver)
LN = {}
def draw(n, i):
    rng = random.Random('skeptic161:%d:%d' % (n, i)); L = LN.setdefault(n, nk.LinearNakayamaAlgebra.allOfLength(n))
    for t in range(50):
        li = rng.randrange(len(L)); d = rng.choices((1, 2, 3, 4), (1, 2, 3, 4))[0]; A = L[li]; w = []
        while True:
            ks = [k for k in sorted(A.quiver.nodes) if mutation.mutationIsPossibleAtVertex(A, k)]
            if not ks: break
            k = rng.choice(ks); w.append(k); raw, ch = child_of(A, k)
            if ch is None or not acyclic(ch): break
            if len(w) == d: return li, w, A, k, raw, ch, t
            A = ch
    raise RuntimeError('no walk')

def libcar(nodes, arrows, rels):
    """the LIBRARY's Cartan matrix (an oracle independent of this file); its entry sum = dim is an isomorphism invariant,
    the labelled matrix an invariant of vertex-preserving isomorphism."""
    Q = nx.MultiDiGraph(); Q.add_nodes_from(nodes)
    for t, h, key in arrows: Q.add_edge(t, h, key=key)
    B = pr.toPathAlgebra(Q, [dict(r) for r in rels])
    C = invariants.cartanMatrix(B); m = C.tolist() if hasattr(C, 'tolist') else C
    return [[int(e) for e in row] for row in m]

def plants(raw, ch, rng):
    """(kind, arrows, rels) planted wrong children."""
    nodes, arrows, rels = data(ch); out = []
    if rels:
        i = rng.randrange(len(rels)); out.append(('drop a relation', arrows, rels[:i] + rels[i + 1:]))
    multi = [i for i, r in enumerate(rels) if len(r) > 1]
    if multi:
        i = rng.choice(multi); p = rng.choice(sorted(rels[i]))
        out.append(('relation loses one term', arrows, rels[:i] + [{q: c for q, c in rels[i].items() if q != p}] + rels[i + 1:]))
        out.append(('one sign flipped', arrows, rels[:i] + [{q: (-c if q == p else c) for q, c in rels[i].items()}] + rels[i + 1:]))
    # wrong substitution: corrupt one Note relation (arrow = combination) BEFORE the library's own reduce
    rr = clean(pr.relationsFrom(raw)); note = [i for i, r in enumerate(rr) if len(r) > 1 and sum(len(p) == 1 for p in r) == 1]
    if note:
        for kind in ('Note sign flipped', 'Note loses one term', 'Note substitutes a wrong path'):
            i = rng.choice(note); long_ = sorted(p for p in rr[i] if len(p) > 1); p = rng.choice(long_); r = dict(rr[i])
            if kind == 'Note sign flipped': r[p] = -r[p]
            elif kind == 'Note loses one term': del r[p]
            else:
                alt = [q for q in ap.allPathsBetween(raw.quiver, p[0][0], p[-1][1]) if len(q) > 1 and q not in r]
                if not alt: continue
                r[tuple(tuple(a) for a in rng.choice(sorted(alt)))] = r.pop(p)
            Q2, R2 = pr.reduce(raw.quiver, rr[:i] + [r] + rr[i + 1:])
            out.append((kind, sorted(tuple(a) for a in Q2.edges(keys=True)), clean(R2)))
    # swapped arrows: exchange the heads of two arrows / reverse one arrow (relations through them go, they no longer compose)
    for kind in ('two arrow heads swapped', 'one arrow reversed'):
        for _ in range(20):
            if kind[0] == 'o': gone = [rng.choice(arrows)]; new = [(gone[0][1], gone[0][0])]
            else:
                gone = rng.sample(arrows, 2); new = [(gone[0][0], gone[1][1]), (gone[1][0], gone[0][1])]
                if gone[0][1] == gone[1][1] or gone[0][0] == gone[1][0]: continue
            ar = [a for a in arrows if a not in gone]
            for t, h in new: ar.append((t, h, next(m for m in range(99) if (t, h, m) not in ar)))
            G = nx.DiGraph((a[0], a[1]) for a in ar)
            if any(t == h for t, h in new) or not nx.is_directed_acyclic_graph(G): continue
            out.append((kind, sorted(ar), [r for r in rels if not any(a in gone for p in r for a in p)])); break
    # two parallel arrows exchanged in ONE relation only
    par = [(i, a, b) for i, r in enumerate(rels) for a in arrows for b in arrows if a != b and a[:2] == b[:2] and any(a in p for p in r)]
    if par:
        i, a, b = rng.choice(par); sw = {a: b, b: a}
        out.append(('parallel arrows swapped in one relation', arrows,
                    rels[:i] + [{tuple(sw.get(c, c) for c in p): e for p, e in rels[i].items()}] + rels[i + 1:]))
    return out
def canon(rels): return sorted(repr(sorted((p, Fr(c) / Fr(r[min(r)])) for p, c in r.items())) for r in rels)

def sample(n, lo, hi, do_plants, degen, plan):
    out = collections.Counter(); keys = []; roots = []; t0 = time.time(); tc = 0; worst = 0
    if degen:
        sys.path.insert(0, 'workshop/rounds/154'); import skeptic_degen as D; D.SPARSE[0] = True
    for i in range(lo, hi):
        li, w, A, k, raw, ch, red = draw(n, i); d = len(w); out['redrawn walks'] += red
        nodes, ar, rl = data(A); cn, ca, cr = data(ch)
        roots.append(li); keys.append(zlib.crc32(repr((ar, sorted(map(repr, rl)), k)).encode())); out['steps d%d' % d] += 1
        if plan: continue
        t1 = time.time(); T = Tilt(nodes, ar, rl, k); bad = certify(T, cn, ca, cr); dt = time.time() - t1; tc += dt; worst = max(worst, dt)
        B = max(len(v) for v in Alg(cn, ca, cr).P.values()); shape = 'max slot %s' % ('1' if B == 1 else '2' if B == 2 else '3+')
        v = 'YES' if not bad else 'NO:' + '+'.join(sorted(bad)); out['CHILD d%d %s: %s' % (d, shape, v)] += 1
        if bad: print('NOT YES', n, i, li, w, v, flush=True)
        if any(len(r) > 1 for r in cr): out['children with a relation of >= 2 terms'] += 1
        if not do_plants: continue
        rng = random.Random('plant161:%d:%d' % (n, i)); c0 = libcar(cn, ca, cr); tot = lambda c: sum(map(sum, c))
        P = plants(raw, ch, rng)
        if degen and B > 1:
            for how, R in D.degenerations(cn, ca, cr, degen, random.Random('degen161:%d:%d' % (n, i)))[:3]:
                P.append(('flat degeneration (same Cartan)', ca, clean(R)))
        de0 = None
        for kind, a2, r2 in P:
            if a2 == ca and canon(r2) == canon(cr): out['PLANT %s | inert (same presentation)' % kind] += 1; continue
            c2 = libcar(cn, a2, r2)
            if tot(c2) != tot(c0): truth = 'truth NO (library dim)'
            elif len(a2) != len(ca): truth = 'truth NO (arrow count)'
            elif c2 != c0: truth = 'truth NO for vertex-preserving maps (library Cartan)'
            else:
                sys.path.insert(0, 'workshop/rounds/153'); import experimentalist_bprime as XB
                if de0 is None: de0 = XB.derE(cn, ca, cr)
                truth = 'truth NO (dim Der_E)' if XB.derE(cn, a2, r2) != de0 else 'truth open'
            b2 = certify(T, cn, a2, r2); vv = 'NO:' + '+'.join(sorted(b2)) if b2 else 'YES'
            out['PLANT %s | %s | %s' % (kind, truth, vv)] += 1
            if not b2: print('ACCEPTED PLANT', n, i, w, kind, truth, r2, flush=True)
        free = [a for a in ca if not any(a in p for r in cr for p in r)]   # planted wrong MAP: only SURJ can object
        if free:
            ph = dict(T.images()); a = rng.choice(free); ph[a] = {v: [{} for _ in ph[a][v]] for v in ph[a]}
            b2 = certify(T, cn, ca, cr, ph); out['PLANT wrong map (free arrow -> 0) | truth NO (by construction) | %s' % ('NO:' + '+'.join(sorted(b2)) if b2 else 'YES')] += 1
        T_im = T.images()                                                  # planted non-homomorphism: one vertex component negated
        cand = [a for a in ca if a in T_im and sum(any(map(bool, r)) for r in T_im[a].values()) > 1]
        if cand:
            a = rng.choice(cand); f = dict(T_im[a]); v = rng.choice([v for v in f if any(map(bool, f[v]))])
            f[v] = [{j: -c for j, c in r.items()} for r in f[v]]
            b2 = certify(T, cn, ca, cr, T_im | {a: f}); out['PLANT wrong map (one vertex component negated) | %s' % ('NO:' + '+'.join(sorted(b2)) if b2 else 'YES')] += 1
    print('SHARD n=%d %d..%d  certificate %.0f s (worst %.2f), total %.0f s' % (n, lo, hi, tc, worst, time.time() - t0))
    print('JSON ' + json.dumps(dict(n=n, lo=lo, hi=hi, out=out, keys=keys, roots=roots, cert=tc, total=time.time() - t0)), flush=True)

def show(name, A, k, ch, want):
    T = Tilt(*data(A), k); cn, ca, cr = data(ch) if not isinstance(ch, tuple) else ch
    bad = certify(T, cn, ca, cr); v = 'YES' if not bad else 'NO:' + '+'.join(sorted(bad))
    print('%-52s J=%d ext=%d dim End=%d  %-14s want %-4s %s' % (name, T.J, T.ext, sum(T.H.values()), v, want, 'ok' if v[:2] == want[:2] else 'XXXX')); return T

def controls():
    """truths recorded before this round; other people's scripts supply only the STEPS."""
    def build(ar, rels):
        Q = nx.MultiDiGraph(); [Q.add_edge(a, b) for a, b in ar]
        E = [(a, b, 0) for a, b in ar]; return pr.toPathAlgebra(Q, [{tuple(E[i] for i in p): c for p, c in r.items()} for r in rels])
    F = build([(1, 2), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6), (6, 7)], [{(0, 1): 1}, {(2, 4): 1, (3, 5): 1}, {(4, 6): 1}, {(5, 6): 1}])
    T = show('Fosse Ex. 3.1 @3 (hand table, round 150)', F, 3, child_of(F, 3)[1], 'YES')
    hand = {(1, 2), (2, 4), (2, 5), (2, 3), (2, 6), (4, 3), (4, 6), (5, 3), (5, 6), (3, 6), (6, 7)} | {(x, x) for x in range(1, 8)}
    diff = {xy for xy in T.H if T.H[xy] != (xy in hand)}
    print('   Hom table against maverick\'s hand table of round 150, differing slots:', sorted(diff))
    E = build([(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)], [{(0, 2, 4): 1, (1, 3, 4): -1}]); show('E-080 @4 (J = 1)', E, 4, child_of(E, 4)[1], 'NO')
    for p in ('143', '153', '155', '154'): sys.path.insert(0, 'workshop/rounds/' + p)
    import toolsmith_endt357 as R143
    from quivermutation import pathAlgebra
    J1 = {('b', 6), ('a', 6)}
    for wk in ('b', 'a'):
        for d, mv, A, k, ch in R143.steps(wk): show('E-357 %s%d %s' % (wk, d, mv), A, k, ch, 'NO' if (wk, d) in J1 and mv in ('F7', 'F8') else 'YES')
    for line in open('workshop/rounds/149/toolsmith_exit_paths.jsonl'):
        r = json.loads(line); X = nk.LinearNakayamaAlgebra.fromClassName(r['name'])
        if r['side'] == 'dual': X = pathAlgebra.dualPathAlgebra(X)
        for d, st in enumerate(r['path'], 1):
            k = int(st[1:]); ch = child_of(X, k)[1]
            show('E-379 %s %s step %d %s' % (r['name'], r['side'], d, st), X, k, ch, 'NO' if d == len(r['path']) else 'YES'); X = ch

def hits():
    sys.path.insert(0, 'workshop/rounds/157'); sys.path.insert(0, 'workshop/rounds/154')
    from skeptic_iso import HITS, step                                    # list of steps only (my round 157)
    import skeptic_degen as D; D.SPARSE[0] = True
    tot = collections.Counter()
    for name, w, kind in HITS:
        A, k, ch = step(name, w); T = Tilt(*data(A), k); cn, ca, cr = data(ch); bad = certify(T, cn, ca, cr)
        P0 = D.R143.profile_alg(cn, ca, cr); d0 = D.derE(cn, ca, cr); res = collections.Counter()
        for how, R in D.degenerations(cn, ca, cr, 80, random.Random(154)):
            if D.R143.profile_alg(cn, ca, R) != P0: cl = 'other profile'
            else: cl = 'same profile, truth NO' if D.derE(cn, ca, R) != d0 else 'same profile, truth open'
            b = certify(T, cn, ca, clean(R)); res[(cl, 'NO:' + '+'.join(sorted(b)) if b else 'YES')] += 1
        tot.update(res); tot[('child', 'YES' if not bad else 'NO')] += 1
        print('%-10s %-9s %-26s child %s  plants %s' % (name, w, kind, 'YES' if not bad else sorted(bad), dict(res)), flush=True)
    print(dict(tot))

def ambiguous(cn, ca, cr):
    """arrows a of the child with another path (an arrow or longer) from tail to head: only there is a vertex-fixing change of
    arrows a -> a + lam q possible that is not a rescaling."""
    P = Alg(cn, ca, cr).P; return [a for a in ca if len(P[(a[0], a[1])]) > 1]
def stepkey(A, k):
    nodes, ar, rl = data(A); return zlib.crc32(repr((ar, sorted(map(repr, rl)), k)).encode())      # the key `sample` uses

def classify(n, lo, hi):
    c = collections.Counter(); keys = []; t0 = time.time()
    for i in range(lo, hi):
        li, w, A, k, raw, ch, red = draw(n, i); am = ambiguous(*data(ch)); c['ambiguous' if am else 'not ambiguous'] += 1; keys.append(stepkey(A, k))
        if am: print('AMBIGUOUS n=%d i=%d LNA%d %s arrows %s' % (n, i, li, w, am), flush=True)
    print('CLASSIFY n=%d %d..%d %s keysum %d  %.0f s' % (n, lo, hi, dict(c), sum(keys), time.time() - t0)); print('KEYS', *keys, flush=True)

def listed():
    import glob, re
    for p in ('143', '154', '157'): sys.path.insert(0, 'workshop/rounds/' + p)
    from skeptic_iso import HITS, step
    import toolsmith_endt357 as R143
    import skeptic_degen as D; D.SPARSE[0] = True
    full = lambda A, k: repr(data(A)[1:]) + repr(k)                         # literal parent presentation and vertex
    rec = {full(*step(name, w)[:2]) for name, w, _ in HITS}; assert all(ambiguous(*data(step(name, w)[2])) for name, w, _ in HITS)
    print('E-390 hit steps: %d distinct, children ambiguous %d/%d' % (len(rec), len(HITS), len(HITS)))
    rows = [(A, k, ch) for wk in ('b', 'a') for d, mv, A, k, ch in R143.steps(wk)]
    rec |= {full(A, k) for A, k, ch in rows}
    print('E-357 rows here: %d, children ambiguous %d; union with the hit steps: %d distinct' % (len(rows), sum(bool(ambiguous(*data(ch))) for A, k, ch in rows), len(rec)))
    tot = collections.Counter(); seen = collections.Counter(); keys = []
    for n in (10, 11):
        for f in sorted(glob.glob('workshop/rounds/155/experimentalist_d4cert_seeded_n%d_*.out' % n)):
            for li, w in re.findall(r'held-out plant\(s\) at LNA(\d+) ((?:F\d+)+):', open(f).read()):
                A, k, ch = step('%d:%s' % (n, li), w); T = Tilt(*data(A), k); cn, ca, cr = data(ch); bad = certify(T, cn, ca, cr)
                v = 'YES' if not bad else 'NO:' + '+'.join(sorted(bad)); am = ambiguous(cn, ca, cr); fk = full(A, k)
                tot['n=%d child %s, %s, J=%d' % (n, v, 'ambiguous' if am else 'not ambiguous', T.J)] += 1
                old = fk in rec; tot['n=%d also in E-395' % n] += old; seen[fk] += 1; keys.append(stepkey(A, k)); res = collections.Counter()
                P0 = D.R143.profile_alg(cn, ca, cr); d0 = D.derE(cn, ca, cr)
                for how, R in D.degenerations(cn, ca, cr, 12, random.Random('listed161:%d:%s:%s' % (n, li, w))):
                    same = 'same profile' if D.R143.profile_alg(cn, ca, R) == P0 else 'other profile'
                    b = certify(T, cn, ca, clean(R))
                    res['%s, %s, %s' % (same, 'truth NO (dim Der_E)' if D.derE(cn, ca, R) != d0 else 'truth NO for vertex-preserving maps (profile)' if same[0] == 'o' else 'truth open', 'NO:' + '+'.join(sorted(b)) if b else 'YES')] += 1
                for c, m in res.items(): tot['degeneration ' + c] += m
                print('%d:%s %s key %d  child %s  ambiguous arrows %d  %s%s' % (n, li, w, keys[-1], v, len(am), dict(res), '  IN E-395' if old else ''), flush=True)
    print('listed steps %d, distinct (parent, vertex) %d, not in E-395: %d' % (sum(seen.values()), len(seen), len(set(seen) - rec)))
    for c in sorted(tot): print('%6d  %s' % (tot[c], c))
    print('KEYS', *keys)

def tally(files):
    out = collections.Counter(); keys = {}; roots = {}; ran = collections.defaultdict(list); c = t = 0
    for f in files:
        for l in open(f):
            if l.startswith('JSON '):
                r = json.loads(l[5:]); out.update(r['out']); keys.setdefault(r['n'], []).extend(r['keys']); roots.setdefault(r['n'], []).extend(r['roots']); ran[r['n']].append((r['lo'], r['hi'])); c += r['cert']; t += r['total']
    for kk in sorted(out): print('%7d  %s' % (out[kk], kk))
    for n in keys: print('n = %d: ranges %s, %d steps, %d distinct (parent, vertex)' % (n, sorted(ran[n]), len(keys[n]), len(set(keys[n]))))
    for n in roots:                                                       # overlap with E-392's roots (rule copied from its text: seed 155)
        N = len(nk.LinearNakayamaAlgebra.allOfLength(n)); nr, ex = {10: (400, 25), 11: (200, 15)}[n]
        excl = set(random.Random(154).sample(range(N), ex))
        E392 = set([i for i in sorted(random.Random(155).sample(range(N), nr + ex)) if i not in excl][:nr])
        print('n = %d: %d distinct root LNAs, %d steps start at a root of E-392' % (n, len(set(roots[n])), sum(i in E392 for i in roots[n])))
    print('CPU: certificate %.0f s, total %.0f s' % (c, t))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'controls': controls()
    elif a[0] == 'hits': hits()
    elif a[0] == 'listed': listed()
    elif a[0] == 'classify': classify(int(a[1]), int(a[2]), int(a[3]))
    elif a[0] == 'tally': tally(a[1:])
    else: sample(int(a[1]), int(a[2]), int(a[3]), '--plants' in a, int(a[a.index('--degen') + 1]) if '--degen' in a else 0, '--plan' in a)
