"""Round 161 (theorist): machine check of Theorem S (rounds/161/theorist.md):
  i on no oriented cycle and D(i) acyclic  ==>  kQ'/I' (output of procedure.mutateAtVertex, BEFORE reduce) ~= End(T),
  label-preserving; no gate, no J = 0, no minimality, no condition on the parent or child's path slots.
The certificate (REL + SURJ + DIM, library algebra code blocked) is rounds/154/toolsmith_lemmah.py, unchanged except that
the parent may have a cycle off i (its engine is then `exact_engine`, exact by a proved nilpotency length).
usage (repository root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/theorist_step4.py controls
  timeout 10m .venv/bin/python -W ignore workshop/rounds/161/theorist_step4.py random DRAWS SEED {acyclic|cyclic} [--reduce]
Tally key: (parent, gate, J, relations minimal?, verdict)."""
import sys, time, random, collections
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/154')
import networkx as nx
import toolsmith_lemmah as L
from quivermutation import procedure as pr, arrowPaths as ap

_Cyc = L.Cyc
class Cyc(_Cyc):
    """`Cyc.nf` leaves a path LONGER than its truncation length N unreduced (reads it as nonzero).  Harmless on an acyclic
    quiver; with a cycle, products in the parent get longer than N.  exact_engine has proved (paths)^N in I, so they are 0."""
    def nf(s, comb, x, y): return _Cyc.nf(s, {p: c for p, c in comb.items() if len(p) < s.N or not LONGZERO[0]}, x, y)
LONGZERO = [True]
L.Cyc = Cyc

class EndT(L.EndT):
    """toolsmith's EndT with the parent's engine exact on a cyclic, finite-dimensional parent as well."""
    def __init__(s, Q, rels, k):
        s.Q, s.k = Q, k; s.rels = [L.comb(r) for r in rels if r]
        s.P = PARENT[0]
        s.V = sorted(Q.nodes); s.outA = sorted(L.T(Q.out_edges(k, keys=True)))
        s.obj = {v: ([v], []) for v in s.V if v != k}; s.obj[k] = ([a[1] for a in s.outA], [k])
        s.d = {v: {} for v in s.V}; s.d[k] = {(0, j): {(a,): L.Fraction(1)} for j, a in enumerate(s.outA)}
        s.hpiv = {}; s.hdim = {}; s.homdim = {}
PARENT = [None]
L.EndT = EndT

def cert(Q, rels, k, Qc, Rc):
    PARENT[0] = L.exact_engine(Q, rels, cap_paths=3000)[0]
    if PARENT[0] is None: return 'SKIP parent'
    r = L.certify(Q, rels, k, Qc, Rc)
    return r['verdict'] + ('' if r['verdict'] == 'YES' else ' ' + r['why'].split(':')[0])

def jdim(E, Q, k):
    """dim J from the exact parent engine: s in e_x L e_k (x != k) with s.alpha = 0 for all alpha out of k."""
    outs = sorted(L.T(Q.out_edges(k, keys=True)))
    return sum(E.kernel_dim(x, k, outs) for x in E.V if x != k)

def controls():
    e = lambda x, y, m=0: (x, y, m); c = lambda *ps: {p: v for p, v in ps}
    # E-211: a:1->2, s:2->3, b:3->4, c:4->3; as, sbc, cb; i = 1: D(1) cyclic, hypothesis fails, step 7 known to drop rbar b c
    A = L.build([(1, 2), (2, 3), (3, 4), (4, 3)], [{(e(1, 2), e(2, 3)): 1}, {(e(2, 3), e(3, 4), e(4, 3)): 1}, {(e(4, 3), e(3, 4)): 1}])
    Q, R = A.quiver, pr.relationsFrom(A); Qc, Rc = pr.mutateAtVertex(Q, R, 1, allowCyclic=True)
    print('E-211 @1, D(1) cyclic (truth NO):', cert(Q, R, 1, Qc, Rc))
    rb = [a for a in Qc.edges(keys=True) if a[0] == 1][0]
    print('E-211 corrected by hand, + rbar b c = 0 (truth YES):', cert(Q, R, 1, Qc, Rc + [{(rb, e(3, 4), e(4, 3)): 1}]))
    # E-080: abde = acde @4, gate True, J != 0: the child is still End(T) (T silting, not tilting)
    A = L.build([(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)], [{(e(1, 2), e(2, 4), e(4, 5)): 1, (e(1, 3), e(3, 4), e(4, 5)): -1}])
    Q, R = A.quiver, pr.relationsFrom(A); E = L.exact_engine(Q, R)[0]
    print('E-080 @4: J =', jdim(E, Q, 4), '; pre-Note child:', cert(Q, R, 4, *pr.mutateAtVertex(Q, R, 4)))

    # harness control: parent 1 <-> 2 upstream of 3 (true YES); with the long-path rule switched off the certificate wrongly says NO
    A = L.build([(0, 1), (1, 2), (1, 3), (1, 4), (2, 1), (3, 4)], [{(e(1, 2), e(2, 1), e(1, y)): 1} for y in (2, 3, 4)] + [{(e(2, 1), e(1, 2), e(2, 1)): 1}])
    Q, R = A.quiver, pr.relationsFrom(A); ch = pr.mutateAtVertex(Q, R, 3)
    print('cycle upstream @3:', cert(Q, R, 3, *ch), end=''); LONGZERO[0] = False
    print('; with long products left nonzero (harness bug, planted):', cert(Q, R, 3, *ch)); LONGZERO[0] = True

def rand_parent(rnd, cyclic):
    n = rnd.randint(4, 6); arrows = []
    for _ in range(n + rnd.randint(0, 3)):
        x = rnd.randrange(n - 1); arrows.append((x, rnd.randrange(x + 1, n)))
    if cyclic:                                   # one back arrow closing a cycle of length 2 or 3
        x, y = rnd.choice(arrows); arrows.append((y, x))
    Q = L.build(arrows, []).quiver; Ed = L.T(Q.edges(keys=True)); allp = [(a,) for a in Ed]; fr = list(allp)
    while fr:
        fr = [p + (a,) for p in fr for a in Ed if a[0] == p[-1][1] and len(p) < 4]; allp += fr
    long = [p for p in allp if len(p) >= 2]; rels = []
    if not long: return None
    for _ in range(rnd.randint(1, 4)):
        p = rnd.choice(long); par = [q for q in long if (q[0][0], q[-1][1]) == (p[0][0], p[-1][1]) and q != p]
        r = {p: 1}
        for q in rnd.sample(par, min(len(par), rnd.choice((0, 1, 1, 2)))): r[q] = rnd.choice((1, -1, 2))
        rels.append(r)
    if cyclic: rels += [{p: 1} for p in long if len(p) == 3 and p[0][0] == p[-1][0] and rnd.random() < 0.9]
    if rnd.random() < 0.4:                       # a planted redundant relation r.w or a multiple of a sum
        r = rnd.choice(rels); y = next(iter(r))[-1][1]; ext = [a for a in Ed if a[0] == y]
        if ext: a = rnd.choice(ext); rels.append({p + (a,): c for p, c in r.items()})
    return L.build(arrows, rels)

def run(draws, seed, cyclic, red):
    rnd = random.Random(seed); out = collections.Counter(); t0 = time.time()
    for d in range(draws):
        A = rand_parent(rnd, cyclic)
        if A is None: continue
        Q, R = A.quiver, pr.relationsFrom(A)
        if cyclic and nx.is_directed_acyclic_graph(Q): continue
        E = L.exact_engine(Q, R, cap_paths=3000)[0]
        if E is None: out['parent not proved finite-dimensional / too big'] += 1; continue
        if rnd.random() < 0.5:                   # half the draws: throw out redundant relations first (parent = the thinned one)
            j = 0
            while j < len(R):
                r = L.comb(R[j]); F = L.Cyc(Q, R[:j] + R[j + 1:], E.N)
                if F.nf(r, next(iter(r))[0][0], next(iter(r))[-1][1]): j += 1
                else: R = R[:j] + R[j + 1:]
            E = L.exact_engine(Q, R, cap_paths=3000)[0]
            if E is None: out['parent not proved finite-dimensional / too big'] += 1; continue
        # minimal?  each relation against (others) + (paths of length N): 'min' is certain, 'redundant' may be over-called on a cyclic parent
        mini = True
        for j, r in enumerate(R):
            F = L.Cyc(Q, R[:j] + R[j + 1:], E.N); r = L.comb(r)
            if not F.nf(r, next(iter(r))[0][0], next(iter(r))[-1][1]): mini = False
        for k in sorted(Q.nodes):
            if not Q.out_degree(k) : continue
            try: Qc, Rc = pr.mutateAtVertex(Q, R, k)
            except pr.CyclicDescendantsError: out['refused: D(i) cyclic'] += 1; continue
            up = 'cycle upstream' if ap.hasCycleUpstream(Q, k) else ('cycle elsewhere' if cyclic else 'acyclic')
            key = (up, 'gate' if pr.isMutable(Q, R, k) else 'no gate', 'J=0' if not jdim(E, Q, k) else 'J!=0', 'min' if mini else 'redundant')
            v = cert(Q, R, k, Qc, Rc); out[('pre-Note',) + key + (v,)] += 1
            if v.startswith('NO'): print('NO', seed, d, k, key, v, sorted(Q.edges(keys=True)), R, flush=True)
            if v == 'YES':                       # plant: drop one relation that lies outside the ideal of the others (truth NO by dimension)
                j = rnd.randrange(len(Rc)) if Rc else None
                if j is not None:
                    w = cert(Q, R, k, Qc, Rc[:j] + Rc[j + 1:]); out[('plant DROP one child relation', w)] += 1
            if red:
                try: q2, r2 = pr.reduce(Qc, Rc)
                except pr.SelfReferentialNoteError: out[('reduce',) + key + ('raises',)] += 1; continue
                w = cert(Q, R, k, q2, r2); out[('reduce',) + key + (w,)] += 1
                if w.startswith('NO'): print('NO reduce', seed, d, k, key, w, flush=True)
    print('draws %d seed %d %s, %.0f s' % (draws, seed, 'cyclic' if cyclic else 'acyclic', time.time() - t0))
    for kk, v in sorted(out.items(), key=str): print('  %6d  %s' % (v, kk))

if __name__ == '__main__':
    if sys.argv[1] == 'controls': controls()
    else: run(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == 'cyclic', '--reduce' in sys.argv)
