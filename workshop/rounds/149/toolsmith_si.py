"""Round 149 (toolsmith), H-023 / E-369: Fosse's hypothesis J (+) S_i = 0 computed term by term, and End(T) as a callable.

Fosse's hypothesis at vertex i (E-369, scholar_h023chain.md L1): Hom(P_i^*[1], Lambda) = J (+) S_i with
    J   = sum_{j != i} dim { x in e_j Lambda e_i (paths j ~> i mod I) : x alpha = 0 for every arrow alpha out of i }
    S_i =              dim { y in e_i rad Lambda e_i                    : y alpha = 0 for every arrow alpha out of i }
(traversal order, the library's and round 129's J_lib convention).  Engine `Cyc` (own code, exact Fractions): paths of
length <= N (cycles allowed), e_x I e_y spanned by u r v (all u, v; terms longer than N dropped) plus every path of
length N; slot quotient = paths / that span.  It equals kQ/I iff every path of length N lies in I; checked by
`stable` (all slot dimensions equal at N and N + 2).  Hom(P_i^*[1], Lambda) is ALSO solved directly as module maps by
the round-145 referee's sympy code (experimentalist_lemma.lhs_rhs, independent of the e_i Lambda e_j reading) where
small enough (cyclic parent, controls), and J is compared with round 129's J_lib and round 139's own_verdict on
acyclic parents.

  si       S_i, J, Hom at the 14 J = 0 steps of E-357 (walks b, a of 143/toolsmith_endt357.py) + controls
  cyclic [NR]  (i) cyclic children on the E-357 walk nodes (none), (ii) NR random finite-dimensional cyclic parents (3-4
               vertices, seed 149): J, S_i, direct Hom, library gate and isTiltingAtVertex at every on-cycle vertex
               (50 draws ~7 min)
  cert     End(T) certificate callable `certify(A, k)` on the 14 steps (and its planted-error control)
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_si.py si|cyclic|cert|all
"""
import sys, time, collections, warnings
from fractions import Fraction
sys.path.insert(0, '.')
for d in ('129', '131', '134', '139', '143', '145'): sys.path.insert(0, 'workshop/rounds/' + d)
warnings.simplefilter('ignore')
import networkx as nx
from quivermutation import procedure, mutation, pathAlgebra
from quivermutation import nakayama as nk

# ---------------- own engine, cycles allowed ----------------
def _reduce(row, piv):
    row = {k: Fraction(v) for k, v in row.items() if v}
    changed = True
    while changed:
        changed = False
        for h in [h for h in row if h in piv]:
            if h in row:
                f = row[h]
                for k, v in piv[h].items(): row[k] = row.get(k, 0) - f * v
                row = {k: v for k, v in row.items() if v}; changed = True
    return row

def _echelon(rows, order):
    """pivots {lead: normalised row}, lead = max under `order`; fully reduced against earlier pivots."""
    piv = {}
    for r in rows:
        r = _reduce(r, piv)
        if not r: continue
        h = max(r, key=order); c = r[h]; r = {k: v / c for k, v in r.items()}
        for p in list(piv):
            if h in piv[p]:
                f = piv[p][h]; q = {k: piv[p].get(k, 0) - f * r.get(k, 0) for k in set(piv[p]) | set(r)}
                piv[p] = {k: v for k, v in q.items() if v}
        piv[h] = r
    return piv

class Cyc:
    """kQ/I truncated at path length N (cycles allowed).  Paths are tuples of edges (a, b, key)."""
    def __init__(s, quiver, rels, N):
        s.Q, s.N = quiver, N; s.E = sorted(quiver.edges(keys=True), key=repr); s.V = sorted(quiver.nodes)
        s.P = collections.defaultdict(list)
        for v in s.V: s.P[(v, v)].append(())
        fr = [(e,) for e in s.E]
        while fr:
            nf = []
            for p in fr:
                s.P[(p[0][0], p[-1][1])].append(p)
                if len(p) < N: nf += [p + (e,) for e in s.E if e[0] == p[-1][1]]
            fr = nf
        I = collections.defaultdict(list)
        for (x, y), ps in s.P.items():
            for p in ps:
                if len(p) == N: I[(x, y)].append({p: 1})
        for r in rels:
            terms = [(tuple(tuple(a) for a in p), Fraction(c)) for p, c in r.items() if c]
            a = {p[0][0] for p, _ in terms}; b = {p[-1][1] for p, _ in terms}
            assert len(a) == 1 and len(b) == 1, 'inhomogeneous relation'
            a, b = a.pop(), b.pop()
            for i in s.V:
                for u in s.P[(i, a)]:
                    for j in s.V:
                        for v in s.P[(b, j)]:
                            vec = {}
                            for w, c in terms:
                                q = u + w + v
                                if len(q) <= N: vec[q] = vec.get(q, 0) + c
                            if any(vec.values()): I[(i, j)].append(vec)
        order = lambda p: (len(p), repr(p))
        s.piv = {xy: _echelon(I[xy], order) for xy in s.P}
        s.B = {xy: [p for p in ps if p not in s.piv[xy]] for xy, ps in s.P.items()}
    def dim(s, x, y): return len(s.B.get((x, y), []))
    def nf(s, comb, x, y): return _reduce(comb, s.piv.get((x, y), {}))
    def kernel_dim(s, x, i, outs, rad=False):
        """dim { z in e_x Lambda e_i (rad part only if rad) : z alpha = 0 mod I for all alpha in outs }"""
        dom = [p for p in s.B.get((x, i), []) if not (rad and p == ())]
        if not dom: return 0
        imgs = []
        for p in dom:
            row = {}
            for e in outs:
                for q, c in s.nf({p + (e,): 1}, x, e[1]).items(): row[(e, q)] = row.get((e, q), 0) + c
            imgs.append(row)
        return len(dom) - len(_echelon(imgs, repr))

def cyc_of(A, N): return Cyc(A.quiver, procedure.relationsFrom(A), N)

def stable(A, N):
    a, b = cyc_of(A, N), cyc_of(A, N + 2)
    return all(a.dim(x, y) == b.dim(x, y) for x in a.V for y in a.V)

def loewy_N(A, start=4, cap=40):
    """smallest N >= start (step 2) with the truncation stable; None if none <= cap (algebra not finite-dimensional?)"""
    N = start
    while N <= cap:
        if stable(A, N): return N
        N += 2
    return None

def fosse(A, i, N=None):
    """dict(J, S, hom = J + S, eii = dim e_i Lambda e_i) at vertex i; N = truncation (default: longest path + 2 if acyclic)."""
    if N is None:
        N = nx.dag_longest_path_length(A.quiver) + 2 if nx.is_directed_acyclic_graph(A.quiver) else loewy_N(A)
    C = cyc_of(A, N); outs = sorted(C.Q.out_edges(i, keys=True), key=repr)
    Jv = sum(C.kernel_dim(x, i, outs) for x in C.V if x != i)
    S = C.kernel_dim(i, i, outs, rad=True)
    return dict(J=Jv, S=S, hom=Jv + S, eii=C.dim(i, i), N=N, outs=len(outs))

# ---------------- library -> referee's sympy Alg (direct module-map Hom) ----------------
def to_alg(A, N):
    import experimentalist_lemma as L
    V = sorted(A.quiver.nodes); ix = {v: n for n, v in enumerate(V)}
    E = sorted(A.quiver.edges(keys=True), key=repr); nm = {e: 'x%d' % n for n, e in enumerate(E)}
    arrows = {nm[e]: (ix[e[0]], ix[e[1]]) for e in E}
    rels = [{tuple(nm[tuple(a)] for a in p): c for p, c in r.items() if c} for r in procedure.relationsFrom(A)]
    return L.Alg(len(V), arrows, rels, N), ix

def hom_direct(A, i, N):
    import experimentalist_lemma as L
    Al, ix = to_alg(A, N); lhs, rhs, S, eii = L.lhs_rhs(Al, ix[i])
    return dict(hom_direct=lhs, J_ref=rhs - S, S_ref=S, eii_ref=eii)

# ---------------- part (a): the 14 E-357 steps ----------------
def controls():
    """known truths (E-369): 2-cycle a: 0 -> 1, b: 1 -> 0, i = 0.  I = (aba, bab): J = 0, S = 1.  I = (bab): S = 0 though
    dim e_0 Lambda e_0 = 2.  I = (aba): J = 1 (x = bab: bab.a = b.aba = 0), S = 1.  Planted: the same with the relation list emptied must refuse (N unstable)."""
    def two(rels):
        A = pathAlgebra.PathAlgebra(); Q = nx.MultiDiGraph(); Q.add_edge(0, 1, key=0); Q.add_edge(1, 0, key=0); A.quiver = Q
        a, b = (0, 1, 0), (1, 0, 0); w = {'a': a, 'b': b}
        from quivermutation import arrowPaths as ap
        A.arrowRels = [ap.combination({tuple(w[c] for c in r): 1}) for r in rels]
        A.rels = [[list(ap.projectPath(p)) for p in r] for r in A.arrowRels]
        return A
    out = []
    for rels, truth in ((['aba', 'bab'], (0, 1)), (['bab'], (0, 0)), (['aba'], (1, 1))):
        A = two(rels); f = fosse(A, 0); d = hom_direct(A, 0, f['N'])
        ok = (f['J'], f['S']) == truth and f['hom'] == d['hom_direct'] and (f['J'], f['S']) == (d['J_ref'], d['S_ref'])
        print('control 2-cycle I=(%s) i=0: J %d S %d hom %d eii %d N %d | direct Hom %d (ref J %d S %d) | truth J,S = %s -> %s'
              ' | library gate %s isTiltingAtVertex %s'
              % (','.join(rels), f['J'], f['S'], f['hom'], f['eii'], f['N'], d['hom_direct'], d['J_ref'], d['S_ref'], truth,
                 'OK' if ok else 'FAIL', lib(mutation.mutationIsPossibleAtVertex, A, 0), lib(mutation.isTiltingAtVertex, A, 0)))
        out.append(ok)
    print('planted (2-cycle, no relations: infinite-dimensional): loewy_N ->', loewy_N(two([]), 4, 12), '(must be None)')
    return all(out)

def si():
    import toolsmith_endt357 as R143, theorist_jsilt as J, toolsmith_homj0 as H
    tab = collections.Counter()
    for w in ('b', 'a'):
        for d, mv, A, k, ch in R143.steps(w):
            t0 = time.time(); f = fosse(A, k); dd = hom_direct(A, k, f['N']) if '--direct' in sys.argv else {}
            Jl = J.J_lib(A, k); Jo = H.own_verdict(A, k)['own_Hm1']; lt = mutation.isTiltingAtVertex(A, k)
            row = (f['J'], f['S'], f['eii'], Jl, Jo, lt) + ((dd['hom_direct'],) if dd else ())
            print('%s%d %-4s J %d S_i %d (dim e_iLe_i %d, N %d) | J_lib %d own_Hm1 %d isTilting %s %s (%.1f s)' % (
                w, d, mv, f['J'], f['S'], f['eii'], f['N'], Jl, Jo, lt, ('direct Hom %d' % dd['hom_direct']) if dd else '',
                time.time() - t0), flush=True)
            tab[row] += 1
    print('(J, S_i, dim e_iLe_i, J_lib, own_Hm1, isTiltingAtVertex[, direct Hom]) -> count:', dict(tab))

# ---------------- part (b): cyclic parents ----------------
def build(n, arrows, rels):
    """library PathAlgebra: arrows = list of (s, t) (vertex 0..n-1, key = index), rels = list of {tuple of arrow indices: coef}"""
    from quivermutation import arrowPaths as ap
    A = pathAlgebra.PathAlgebra(); Q = nx.MultiDiGraph(); Q.add_nodes_from(range(n)); E = []
    for m, (x, y) in enumerate(arrows): Q.add_edge(x, y, key=m); E.append((x, y, m))
    A.quiver = Q
    A.arrowRels = [ap.combination({tuple(E[i] for i in w): c for w, c in r.items()}) for r in rels]
    A.rels = [[list(ap.projectPath(p)) for p in r] for r in A.arrowRels]
    return A

def lib(f, *a):
    try: return f(*a)
    except Exception as e: return 'raise:' + type(e).__name__

def random_cyclic(rnd):
    """random connected quiver on 3-4 vertices containing a 2- or 3-cycle through 0; relations: 1-3 random paths of length
    2-3 (monomial) or one commutativity pair; kept only if finite-dimensional (stable truncation, N <= 8)."""
    n = rnd.randint(3, 4); L = rnd.randint(2, 3)
    cyc = list(range(L)); arrows = [(cyc[j], cyc[(j + 1) % L]) for j in range(L)]
    for v in range(L, n): arrows.append((rnd.randrange(v), v) if rnd.random() < 0.6 else (v, rnd.randrange(v)))
    for _ in range(rnd.randint(0, 1)):
        x, y = rnd.sample(range(n), 2); arrows.append((x, y))
    paths = [(m,) for m in range(len(arrows))]; allp = []
    for _ in range(3):
        paths = [p + (m,) for p in paths for m in range(len(arrows)) if arrows[m][0] == arrows[p[-1]][1]]; allp += paths
    rels = [{w: 1} for w in rnd.sample(allp, min(len(allp), rnd.randint(1, 3)))]
    return build(n, arrows, rels)

def cyclic(nr=300, seed=149):
    """(i) walks: cyclic gate-admitted children on the E-357 walk nodes (E-204 found 0 at n = 7, 8);
    (ii) random finite-dimensional cyclic parents: at every vertex i ON A CYCLE with an out-arrow, J, S_i (own engine),
    direct Hom (referee's sympy module-map solve), the library gate and isTiltingAtVertex."""
    import random, toolsmith_endt357 as R143, theorist_jsilt as J
    nc = 0; tot = 0
    for w in ('b', 'a'):
        for d, mv, A, k, ch in R143.steps(w):
            for v in sorted(A.quiver.nodes):
                if not mutation.mutationIsPossibleAtVertex(A, v): continue
                tot += 1; c = J.child_of(A, v)
                if c is not None and not nx.is_directed_acyclic_graph(c.quiver): nc += 1
    print('(i) E-357 walk nodes: %d gate-admitted steps, %d cyclic legal children' % (tot, nc))
    rnd = random.Random(seed); tab = collections.Counter(); shown = 0; bad = 0; fd = 0
    for t in range(nr):
        A = random_cyclic(rnd)
        if any(len(p) < 2 for r in procedure.relationsFrom(A) for p in r): continue
        N = loewy_N(A, 4, 8)
        if N is None: continue
        fd += 1
        oncyc = set(v for c in nx.simple_cycles(nx.DiGraph(A.quiver)) for v in c)
        for i in sorted(oncyc):
            if not A.quiver.out_degree(i): continue
            f = fosse(A, i, N); dd = hom_direct(A, i, N)
            if dd['hom_direct'] != f['hom'] or (dd['J_ref'], dd['S_ref']) != (f['J'], f['S']): bad += 1
            g = lib(mutation.mutationIsPossibleAtVertex, A, i); ti = lib(mutation.isTiltingAtVertex, A, i)
            tab[('J=0' if f['J'] == 0 else 'J>0', 'S=0' if f['S'] == 0 else 'S>0', 'gate %s' % g, 'isTilting %s' % ti)] += 1
            if f['J'] == 0 and f['S'] > 0 and shown < 1:
                shown += 1
                print('(ii) example cyclic parent: arrows', sorted(A.quiver.edges(keys=True)), 'relations',
                      [{tuple(e[2] for e in p): str(c) for p, c in r.items()} for r in procedure.relationsFrom(A)],
                      '| i = %d: J %d S_i %d direct Hom %d dim e_iLe_i %d N %d gate %s isTiltingAtVertex %s' % (
                          i, f['J'], f['S'], dd['hom_direct'], f['eii'], N, g, ti))
    print('(ii) %d random draws, %d finite-dimensional cyclic parents; own engine vs direct Hom mismatches: %d' % (nr, fd, bad))
    print('    (J, S_i, gate, isTiltingAtVertex) at on-cycle vertices -> count:')
    for kk, v in sorted(tab.items(), key=str): print('      ', v, kk)

# ---------------- part (c): End(T) certificate callable ----------------
def certify(A, k, child=None, tmax=90):
    """End(T) certificate for the vertex-k step of an ACYCLIC parent A (T = Okuyama-Rickard T^+_k), all own code
    (round-145 OwnCat engine, library ideal maths blocked while it runs):
      J, S (this file's engine), H[m] = dim Hom(T, T[m]) is not recomputed here (use theorist_jsilt.test),
      End(T) multiplication table (Et), its Cartan, the number of non-associative basis triples,
      verdict 'ISO' iff child (default: the library child) ~= End(T)^op as algebras (round-134 iso + associativity),
      both orientations reported.
    Returns a dict; 'certified' is True iff J = S = 0, the table is associative and the direct verdict is ISO."""
    import toolsmith_ownendt as O, theorist_endt as E, theorist_jsilt as J
    if child is None: child = J.child_of(A, k)
    f = fosse(A, k)
    nodes, arrows, rels = E.child_data(child)
    with O.nolib():
        Et = O.OwnEndT(A, k).table().rad()
        nassoc = O.assoc(Et)
        v = E.iso(Et, nodes, arrows, rels, tmax)
    if v == 'ISO' and nassoc: v = 'NO:assoc(%d)' % nassoc
    v_opp = E.iso(Et, *E.reverse(nodes, arrows, rels), tmax)
    return dict(J=f['J'], S=f['S'], cartanEnd=Et.cartan(), nonassoc=nassoc, iso=v, iso_opp=v_opp, table=Et,
                certified=(f['J'] == 0 and f['S'] == 0 and nassoc == 0 and v == 'ISO'))

def cert():
    import toolsmith_endt357 as R143, theorist_jsilt as J
    tally = collections.Counter(); S = []
    for w in ('b', 'a'):
        S += [(w, d, mv, A, k, ch) for d, mv, A, k, ch in R143.steps(w)]
    for w, d, mv, A, k, ch in S:
        r = certify(A, k, ch); tally[('cert', r['certified'], r['iso'].split(':')[0])] += 1
        print('%s%d %-4s certified %s iso %s opp %s nonassoc %d' % (w, d, mv, r['certified'], r['iso'], r['iso_opp'].split(':')[0], r['nonassoc']), flush=True)
    # control: a neighbour's child (wrong child, truth NO) must not certify
    for n, (w, d, mv, A, k, ch) in enumerate(S):
        ch2 = S[n + 1][5] if n + 1 < len(S) else S[n - 1][5]
        r = certify(A, k, ch2); tally[('SWAP', r['certified'], r['iso'].split(':')[0])] += 1
    print('(kind, certified, iso) -> count:', dict(tally))

if __name__ == '__main__':
    m = sys.argv[1] if len(sys.argv) > 1 else 'all'; t0 = time.time()
    if m in ('si', 'all'): print('controls pass:', controls()); si()
    if m in ('cyclic', 'all'): cyclic(int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 300)
    if m in ('cert', 'all'): cert()
    print('time %.0f s' % (time.time() - t0))
