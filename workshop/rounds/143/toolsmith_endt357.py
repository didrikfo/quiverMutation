"""Round 143 (toolsmith), T5 / H-023: algebra-level child = End(T) on the 14 J = 0 steps of E-357 (n = 11).

Steps: E-332's walk b = dual(303305000) . F6 F11 F7 F11 F7 F7* F3 F3 F4 F7 (9 J = 0 steps) and walk a = 303500030 .
F1 F1 F4 F3 F1 F8* (5 J = 0 steps); * = the J != 0 step (run too, reported, not a control).
Per step (parent A, vertex k): E = End^0(T), T = [P_k -> sum_beta P_t] + sum_{i != k} P_i, as a multiplication table
over Q (round-134 theorist engine `EndT`, imported unchanged; its Hom spaces come from round-129 `Cat`, i.e. the library
ideal basis `ap.idealBasis` of the PARENT); the child C = reducePathAlgebra(quiverMutationAtVertex(A, k)) as quiver +
relation generators. Verdict `iso` (round 134, unchanged): label-preserving Cartan, arrow counts = dim rad/rad^2, then a
Groebner certificate over QQ for an algebra map kQ_C/(rels) -> E sending arrows to elements independent mod rad^2
(ISO <=> GB != [1]); both orientations (C and C^op) are tried.
Independent cross-check of the child's Cartan: `alg_cartan` uses round-131 `Alg` (own row reduction, no library maths).
Plants (truth NO unless the verdict ISO is explained):
  KILL  : one binomial p - l q of the child replaced by p (only if the Cartan matrix is unchanged) -- same quiver, same Cartan
  SWAP  : the child of step d tested against End(T) of step d' != d on the same walk (different algebra; Cartan-level NO)
  SCALE : l -> 2 l (truth usually ISO: torus rescaling; checks the test is not over-strict)
usage (repo root):  timeout 10m .venv/bin/python -W ignore workshop/rounds/143/toolsmith_endt357.py [a|b|all] [tmax]
"""
import sys, time, collections, itertools, warnings
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/129'); sys.path.insert(0, 'workshop/rounds/131')
sys.path.insert(0, 'workshop/rounds/134')
warnings.simplefilter('ignore')
import networkx as nx
import theorist_endt as E
import theorist_jsilt as J
from quivermutation import nakayama as nk, pathAlgebra, mutation, procedure

PLANTS = collections.Counter()
WALKS = {'b': ('303305000', True, 'F6 F11 F7 F11 F7 F7 F3 F3 F4 F7'),
         'a': ('303500030', False, 'F1 F1 F4 F3 F1 F8')}

def steps(w):
    root, dual, moves = WALKS[w]
    X = nk.LinearNakayamaAlgebra.fromClassName(root)
    if dual: X = pathAlgebra.dualPathAlgebra(X)
    out = []
    for d, mv in enumerate(moves.split(), 1):
        k = int(mv[1:])
        assert mv[0] == 'F' and mutation.mutationIsPossibleAtVertex(X, k)
        assert nx.is_directed_acyclic_graph(X.quiver)
        ch = J.child_of(X, k)
        out.append((d, mv, X, k, ch))
        X = ch
    return out

# ---------- independent invariant: factorisation profile F(x, y, z) = dim span rad_xy . rad_yz inside e_x A e_z
def profile_alg(nodes, arrows, rels):
    al = E.TH.Alg(len(nodes), arrows, rels); out = {}
    for x in nodes:
        for z in nodes:
            std = al.std(x, z) if x != z else []
            if not std: continue
            for y in nodes:
                if y in (x, z): continue
                vecs = []
                for p in al.std(x, y):
                    for q in al.std(y, z):
                        v = al.nf({p + q: 1})
                        if v: vecs.append([v.get(b, 0) for b in std])
                    # note: nf reduces to the std basis of (x, z)
                r = len(E.rref(vecs, len(std))[0]) if vecs else 0
                if r: out[(x, y, z)] = r
    return out

def profile_E(Et):
    out = {}; n = len(Et.T)
    for X in range(n):
        for Z in range(n):
            if X == Z: continue
            d = len(Et.basis[(X, Z)])
            for Y in range(n):
                if Y in (X, Z): continue
                vecs = [Et.mulvec(X, Y, Z, u, w) for u in Et.R[(X, Y)] for w in Et.R[(Y, Z)]]
                r = len(E.rref(vecs, d)[0]) if vecs else 0
                if r: out[(Et.lab[X], Et.lab[Y], Et.lab[Z])] = r
    return out

def plants(nodes, arrows, rels, cap=12):
    """same quiver, same Cartan matrix (own engine), different relation set.  One change: KILL either term of a
    binomial; IDENT a zero path p -> p - q (q another nonzero path with the same ends).  Two changes (tag + '2'): any two
    of those on different relations, or one of them plus DROP of another relation."""
    al = E.TH.Alg(len(nodes), arrows, rels); C0 = E.alg_cartan(nodes, arrows, rels); out = []; seen = set()
    single = []
    for n, r in enumerate(rels):
        if len(r) == 2: single += [(n, 'KILL', {p: 1}) for p in r]
        if len(r) == 1:
            (p, c), = r.items()
            single += [(n, 'IDENT', {p: 1, q: -1}) for q in al.std(p[0][0], p[-1][1]) if q != p]
        single.append((n, 'DROP', None))
    cands = [((n, t, x),) for n, t, x in single if t != 'DROP'] + \
            [c for c in itertools.combinations(single, 2) if c[0][0] != c[1][0] and not (c[0][1] == c[1][1] == 'DROP')]
    for ch in cands:
        mod = {n: x for n, t, x in ch}
        R2 = [mod[i] if i in mod else r for i, r in enumerate(rels)]; R2 = [r for r in R2 if r is not None]
        key = tuple(sorted(str(sorted(x.items())) for x in R2))
        if key in seen: continue
        seen.add(key)
        if E.alg_cartan(nodes, arrows, R2) != C0: continue
        out.append(('+'.join(t for _, t, _ in ch), R2))
        if len(out) >= cap: return out
    return out

def run(w, tmax):
    S = steps(w); Es = {}; rows = []
    for d, mv, A, k, ch in S:
        t0 = time.time()
        nodes, arrows, rels = E.child_data(ch)
        Jv = J.J_lib(A, k)
        Et = E.EndT(A, k).table().rad(); Es[d] = Et
        tE = time.time() - t0
        cart_own = E.alg_cartan(nodes, arrows, rels) == Et.cartan()
        pn = sorted(A.quiver.nodes); pa_ = list(A.quiver.edges(keys=True)); pr_ = [dict(r) for r in procedure.relationsFrom(A)]; CA = E.alg_cartan(pn, pa_, pr_); Cat = J.Cat(A)
        parent_own = all(len(Cat.basis(x, y)) == CA[(x, y)] for x in pn for y in pn)   # library idealBasis vs own engine
        nbin = sum(len(r) == 2 for r in rels)
        alc = E.TH.Alg(len(nodes), arrows, rels)   # own engine: max number of standard paths over vertex pairs x != z
        Gq = nx.MultiDiGraph(); Gq.add_nodes_from(nodes); Gq.add_edges_from(arrows)   # child quiver, before relations
        qpaths = max((len(list(nx.all_simple_edge_paths(Gq, x, z))) for x in nodes for z in nodes if x != z), default=0)
        maxpaths = max((len(alc.std(x, z)) for x in nodes for z in nodes if x != z), default=0)
        v_dir = E.iso(Et, nodes, arrows, rels, tmax)
        v_opp = E.iso(Et, *E.reverse(nodes, arrows, rels), tmax)
        pk = E.planted(nodes, arrows, rels, 'KILL'); ps = E.planted(nodes, arrows, rels, 'SCALE')
        kill = None if pk is None else pk[1] + ' ' + E.iso(Et, nodes, arrows, pk[0], tmax)
        scale = None if ps is None else ps[1] + ' ' + E.iso(Et, nodes, arrows, ps[0], tmax)
        Pc = profile_alg(nodes, arrows, rels); PE = profile_E(Et)
        pl = []
        for tag, R2 in plants(nodes, arrows, rels):
            pr = 'profNO' if profile_alg(nodes, arrows, R2) != PE else 'profEQ'
            pl.append('%s %s %s' % (tag, pr, E.iso(Et, nodes, arrows, R2, tmax)))
            PLANTS[(tag, pr, pl[-1].split()[-1])] += 1
        r = dict(walk=w, d=d, mv=mv, J=Jv, profile=(Pc == PE), plants=pl, dimE=sum(Et.cartan().values()), arrows=len(arrows), rels=len(rels), binom=nbin, maxpaths=maxpaths, qpaths=qpaths,
                 cartanOwn=cart_own, parentOwn=parent_own, dir=v_dir, opp=v_opp, KILL=kill, SCALE=scale, tEnd=round(tE, 1), t=round(time.time() - t0, 1))
        rows.append(r); print(r, flush=True)
    # SWAP: child of step d against End(T) of step d+1 (and d-1 for the last)
    for i, (d, mv, A, k, ch) in enumerate(S):
        d2 = S[i + 1][0] if i + 1 < len(S) else S[i - 1][0]
        v = E.iso(Es[d2], *E.child_data(ch), tmax)
        print(dict(walk=w, SWAP='child d%d vs End(T) d%d' % (d, d2), verdict=v), flush=True)
        rows.append(dict(walk=w, d=d, swap=v))
    return rows

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'; tmax = int(sys.argv[2]) if len(sys.argv) > 2 else 90
    t0 = time.time(); rows = []
    for w in (('b', 'a') if which == 'all' else (which,)): rows += run(w, tmax)
    tab = collections.Counter()
    for r in rows:
        if 'swap' in r: tab[('SWAP', r['swap'].split(':')[0] + (':' + r['swap'].split(':')[1] if ':' in r['swap'] else ''))] += 1
        else: tab[('J=0' if r['J'] == 0 else 'J=%d' % r['J'], 'dir ' + r['dir'], 'opp ' + r['opp'], 'KILL ' + str(r['KILL']),
                   'SCALE ' + str(r['SCALE']), 'profile ' + str(r['profile']), 'cartanOwn ' + str(r['cartanOwn']), 'parentOwn ' + str(r['parentOwn']))] += 1
    print('TALLY'); [print('  ', v, k) for k, v in sorted(tab.items(), key=str)]
    print('PLANTS (kind, profile verdict, iso verdict) -> count'); [print('  ', v, k) for k, v in sorted(PLANTS.items(), key=str)]
    print('maxpaths (max dim e_x C e_z, x != z, own engine) per step:', ' '.join('%s%d=%d' % (r['walk'], r['d'], r['maxpaths']) for r in rows if 'maxpaths' in r))
    print('qpaths (max number of quiver paths x -> z, x != z, child quiver) per step:', ' '.join('%s%d=%d' % (r['walk'], r['d'], r['qpaths']) for r in rows if 'qpaths' in r))
    for r in rows:   # referee item 3: where binom = 0, at most one quiver path per pair, so the ideal is monomial and the Cartan matrix fixes it
        if r.get('binom') == 0: assert r['qpaths'] <= 1 and r['maxpaths'] <= 1 and not r['plants'], r
    print('time %.0f s' % (time.time() - t0))
