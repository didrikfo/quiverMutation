"""Round 151 (toolsmith), T5 / H-023: machine check of maverick's Lemma H / L-b, L-c, L-d (E-382) against the library.

Conventions as E-382: right modules, paths in traversal order, e_y Lambda e_x = paths y ~> x = slot (y, x) of the
own engine `Cyc` (149/toolsmith_si.py, exact Fractions; library ideal maths not used for the verdicts).
Per step (A, k) with an acyclic child (pre = procedure.mutateAtVertex, post = procedure.reduce(pre)):

  ROW (Lemma H + L-b, element level).  For each x != k, K_x = ker( (+)_alpha e_{t(alpha)} L e_x -> e_k L e_x,
      (p_alpha) -> sum alpha p_alpha ).  The child path rbar_r . s (s read back to the old quiver arrow by arrow:
      carried = itself, composite = beta alpha) goes to phi = ((r / alpha) s)_alpha.  YES iff phi kills the child's
      ideal in slot (k, x) (sound), lands in K_x, and is a bijection e_k L' e_x -> K_x.  Tails meeting a flip, an
      rbar or a composite are counted (L-b says composite never occurs).
  COL (Lemma H, cokernel).  For x != k, the child path p . alpha* goes to [read(p)] in coker( e_x L e_k ->
      (+)_alpha e_x L e_{t(alpha)}, s -> (s alpha)_alpha ).  YES iff sound and bijective.  Plus dim e_k L' e_k = 1 and
      e_x L' e_y = e_x L e_y for x, y != k (dimension only).
  LD  (L-d, `reduce` preserves the isoclass).  Own re-run of the Note on pre's relations, same choice rule as the
      library, gives f: arrows of pre -> combinations in post.  YES iff the surviving arrows are post's arrows,
      f(every pre relation) = 0 in post and dim pre = dim post slotwise (then f is a surjective algebra map between
      equal dimensions, hence an isomorphism).  The certificate does not trust how f was found.
  LC  (L-c, redundant relations out of k are harmless).  Append r.gamma (first out relation, first arrow after it)
      and alpha.rho (first out arrow, first relation at its head), when they exist; YES iff the extra rbar arrows are
      gone after reduce, the reduced child has the same arrows as the minimal one and the two ideals are equal.

Planted violations (each must give NO): ROW-drop (one relation out of k removed from the child), ROW-false (a basis
path out of k added as a relation), COL-drop (one relation into k removed), LD-sign (one Note replacement with the
wrong sign), ROW-sign / COL-sign (one term of a
relation out of / into k with its sign flipped: keeps the Cartan matrix where marked 'same Cartan'), LD-drop (one child relation removed), LC-plant (a NON-redundant path out of k appended).

usage (from the repository root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py hand        # Fosse Ex. 3.1, referee cases
  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py e357        # the 14 E-357 steps
  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py ball n [first last] [--plan]
  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/toolsmith_lemmas.py random [NR] [--seed=S]  # L-d open-case probe, default seed 151
"""
import sys, time, collections, warnings
from fractions import Fraction
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/149')
warnings.simplefilter('ignore')
import networkx as nx
from toolsmith_si import Cyc, _echelon, _reduce            # also puts rounds 129..145 on sys.path
from quivermutation import procedure as pr, arrowPaths as ap, mutation, pathAlgebra
from quivermutation import nakayama as nk

def T(p): return tuple(tuple(a) for a in p)
def comb(r): return {T(p): Fraction(c) for p, c in r.items() if c}

def engine(Q, rels):
    if nx.is_directed_acyclic_graph(Q):
        return Cyc(Q, rels, nx.dag_longest_path_length(Q) + 2)
    V = sorted(Q.nodes); M = nx.to_numpy_array(Q, nodelist=V)
    for N in range(4, 13, 2):                               # cyclic: smallest stable truncation <= 12 (else skipped)
        walks, P = 0, M.copy()
        for _ in range(N + 2): walks += P.sum(); P = P @ M
        if walks > 3000: return None                        # too many paths for the own engine: skipped, counted
        a, b = Cyc(Q, rels, N), Cyc(Q, rels, N + 2)
        if all(a.dim(x, y) == b.dim(x, y) for x in a.V for y in a.V): return a
    return None

# ---------- the pre-child's arrows, reconstructed from the documented key contract (procedure._Arrows) ----------
def readings(Q, rels, k, Qp):
    outA, inA = ap.arrowsOutOf(Q, k), ap.arrowsInto(Q, k)
    outR = [comb(r) for r in rels if ap.source(r) == k]
    ent = [(a[0], a[1], 0, (o,), ('C', a)) for o, a in enumerate(ap.arrowsOf(Q)) if k not in (a[0], a[1])]
    ent += [(a[1], k, 1, (o,), ('F', a)) for o, a in enumerate(outA)]
    ent += [(b[0], a[1], 2, (o, p), ('M', b, a)) for o, b in enumerate(inA) for p, a in enumerate(outA)]
    ent += [(k, ap.target(r), 3, (o,), ('R', o)) for o, r in enumerate(outR)]
    cnt = collections.Counter(); tag = {}
    for t, h, _, _, tg in sorted(ent, key=lambda e: e[:4]):
        tag[(t, h, cnt[(t, h)])] = tg; cnt[(t, h)] += 1
    assert set(tag) == set(T(Qp.edges(keys=True))), 'key contract broken'
    return tag, outA, outR

def read(path, tag, bad, row=True):
    out = ()
    for a in path:
        tg = tag[a]
        if tg[0] == 'C': out += (tg[1],)
        elif tg[0] == 'M':
            out += (tg[1], tg[2])
            if row: bad['composite in row tail (L-b says never)'] += 1
        else: bad['flip/rbar in tail'] += 1; return None
    return out

def add(v, key, c):
    v[key] = v.get(key, 0) + c
    if not v[key]: del v[key]

# ---------- ROW: e_k L' e_x = K_x via phi ----------
def row_check(par, post, k, tag, outA, outR, x, bad):
    dom = [(a, b) for a in outA for b in par.B.get((a[1], x), [])]
    imgs = [par.nf({(a,) + b: 1}, k, x) for a, b in dom]
    dimK = len(dom) - len(_echelon(imgs, repr))
    def phi(cmb):
        v = {}
        for P, c in cmb.items():
            tg = tag[P[0]]
            if tg[0] != 'R': bad['row path not starting with rbar'] += 1; return None
            s = read(P[1:], tag, bad)
            if s is None: return None
            r = outR[tg[1]]
            for a in outA:
                for p, d in r.items():
                    if p[0] == a:
                        for q, e in par.nf({p[1:] + s: 1}, a[1], x).items(): add(v, (a, q), c * d * e)
        return v
    sound = True
    for rho in post.piv.get((k, x), {}).values():
        f = phi(rho)
        if f is None or f: sound = False
    vals = [phi({P: 1}) for P in post.B.get((k, x), [])]
    if any(v is None for v in vals): return False, 'unreadable'
    inK = all(not par.nf({(a,) + q: c for (a, q), c in v.items()}, k, x) for v in vals)
    rank = len(_echelon(vals, repr))
    ok = sound and inK and rank == len(vals) == dimK
    return ok, (dimK, len(vals), rank, sound, inK)

# ---------- COL: e_x L' e_k = coker ----------
def col_check(par, post, k, tag, outA, x, bad):
    dom = sum(len(par.B.get((x, a[1]), [])) for a in outA)
    ims = []
    for s in par.B.get((x, k), []):
        v = {}
        for a in outA:
            for q, c in par.nf({s + (a,): 1}, x, a[1]).items(): add(v, (a, q), c)
        ims.append(v)
    piv = _echelon(ims, repr); dimC = dom - len(piv)
    def psi(cmb):
        v = {}
        for P, c in cmb.items():
            tg = tag[P[-1]]
            if tg[0] != 'F': bad['col path not ending with a flip'] += 1; return None
            s = read(P[:-1], tag, bad, row=False)
            if s is None: return None
            for q, e in par.nf({s: 1}, x, tg[1][1]).items(): add(v, (tg[1], q), c * e)
        return _reduce(v, piv)
    sound = True
    for rho in post.piv.get((x, k), {}).values():
        f = psi(rho)
        if f is None or f: sound = False
    vals = [psi({P: 1}) for P in post.B.get((x, k), [])]
    if any(v is None for v in vals): return False, 'unreadable'
    rank = len(_echelon(vals, repr))
    return sound and rank == len(vals) == dimC, (dimC, len(vals), rank, sound)

def lemma_h(par, post, k, tag, outA, outR, bad):
    res = collections.Counter(); ok = True
    for x in par.V:
        if x == k: continue
        r, _ = row_check(par, post, k, tag, outA, outR, x, bad); c, _ = col_check(par, post, k, tag, outA, x, bad)
        ok &= r and c; res['row ' + ('ok' if r else 'NO')] += 1; res['col ' + ('ok' if c else 'NO')] += 1
    rest = post.dim(k, k) == 1 and all(post.dim(x, y) == par.dim(x, y) for x in par.V for y in par.V if k not in (x, y))
    return ok and rest, res

# ---------- LD: own Note + certificate ----------
def substitute(rel, a, repl):
    out = {}
    for p, c in rel.items():
        terms = [((), c)]
        for b in p:
            if b == a: terms = [(t + q, d * e) for t, d in terms for q, e in repl.items()]
            else: terms = [(t + (b,), d) for t, d in terms]
        for t, d in terms: add(out, t, d)
    return out

SELFREF = [0]
def own_note(Qp, Rp, sign=1, plant_at=None):
    rels = [comb(r) for r in Rp if r]; edges = set(T(Qp.edges(keys=True))); sub = {}; n = 0; SELFREF[0] = 0
    while True:
        for idx, rel in enumerate(rels):
            singles = sorted(p for p in rel if len(p) == 1)
            if not singles: continue
            a = singles[0][0]; c = rel[singles[0]]
            s = sign if (plant_at is None or plant_at == n) else 1
            repl = {p: -s * d / c for p, d in rel.items() if p != singles[0]}
            SELFREF[0] += any(a in p for p in repl)
            sub = {b: substitute(v, a, repl) for b, v in sub.items()}; sub[a] = repl; edges.discard(a); n += 1
            rels = [r2 for r2 in (substitute(o, a, repl) for o in rels[:idx] + rels[idx + 1:]) if r2]
            break
        else:
            return edges, sub, n

def ld_check(Qp, Rp, pre, Qc, post, sub, edges):
    if edges != set(T(Qc.edges(keys=True))): return False, 'arrow sets differ'
    if any(b not in edges for v in sub.values() for p in v for b in p): return False, 'f not into kQ_post'
    for r in Rp:
        r = comb(r)
        if not r: continue
        img = {}
        for p, c in r.items():
            v = {p: c}
            for a, repl in sub.items(): v = substitute(v, a, repl)
            for q, d in v.items(): add(img, q, d)
        if not img: continue
        x, y = next(iter(r))[0][0], next(iter(r))[-1][1]
        if post.nf(img, x, y): return False, 'f(pre relation) != 0'
    if any(pre.dim(x, y) != post.dim(x, y) for x in pre.V for y in pre.V): return False, 'dims differ'
    return True, 'iso'

# ---------- LC ----------
def ideals_equal(Q, R1, R2, e1, e2):
    for R, e in ((R1, e2), (R2, e1)):
        for r in R:
            r = comb(r)
            if r and e.nf(r, next(iter(r))[0][0], next(iter(r))[-1][1]): return False
    return True

def redundant(Q, rels, k):
    outR = [comb(r) for r in rels if ap.source(r) == k]; extra = []
    for r in outR:
        g = [e for e in T(Q.out_edges(ap.target(r), keys=True))]
        if g: extra.append({p + (g[0],): c for p, c in r.items()}); break
    for a in T(ap.arrowsOutOf(Q, k)):
        rh = [comb(r) for r in rels if ap.source(r) == a[1]]
        if rh: extra.append({(a,) + p: c for p, c in rh[0].items()}); break
    return extra

def lc_check(Q, rels, k, Qc, Rc, post, extra):
    if not extra: return None, 'no redundant relation available'
    Qp2, Rp2 = pr.mutateAtVertex(Q, list(rels) + [ap.combination(e) for e in extra], k)
    Qc2, Rc2 = pr.reduce(Qp2, Rp2)
    if set(T(Qc2.edges(keys=True))) != set(T(Qc.edges(keys=True))): return False, 'arrows differ'
    e2 = engine(Qc2, Rc2)
    return ideals_equal(Qc, Rc, Rc2, post, e2), 'ideals'

# ---------- one step ----------
def step(A, k, out, plants=True, tag_='', verbose=False):
    Q, rels = A.quiver, pr.relationsFrom(A)
    Qp, Rp = pr.mutateAtVertex(Q, rels, k); Qc, Rc = pr.reduce(Qp, Rp)
    par = engine(Q, rels); pre = engine(Qp, Rp); post = engine(Qc, Rc)
    from toolsmith_si import fosse
    J = fosse(A, k)['J']; key = 'J=0' if J == 0 else 'J>0'
    cyc = not nx.is_directed_acyclic_graph(Qc)
    edges, sub, nsub = own_note(Qp, Rp); selfref = SELFREF[0]
    if selfref: out[(key, 'Note replacement containing its own arrow')] += 1
    if pre is None or post is None: out[(key, 'cyclic: no stable truncation <= 12 or > 3000 paths: skipped')] += 1; return
    ld, why = ld_check(Qp, Rp, pre, Qc, post, sub, edges)
    out[(key, 'cyclic child' if cyc else 'acyclic child', 'LD', why)] += 1
    if cyc:
        onc = set().union(*[c for c in nx.strongly_connected_components(Qp) if len(c) > 1] or [set()])
        hit = sum(1 for a in sub if a[0] in onc or a[1] in onc)
        out[(key, 'cyclic child', 'substitutions with an endpoint on a cycle (outside L-d scope)', hit)] += 1
        if verbose or not ld or hit: print('cyclic child', tag_, 'LD', why, 'substitutions', nsub, 'on a cycle', hit, 'self-referential', selfref, flush=True)
        return
    tag, outA, outR = readings(Q, rels, k, Qp); bad = collections.Counter()
    h, res = lemma_h(par, post, k, tag, outA, outR, bad)
    out[(key, 'ROW+COL (Lemma H)', 'YES' if h else 'NO')] += 1
    for b, v in bad.items(): out[(key, 'tail', b)] += v
    lc, w = lc_check(Q, rels, k, Qc, Rc, post, redundant(Q, rels, k))
    out[(key, 'LC', {True: 'YES', False: 'NO', None: 'n/a'}[lc])] += 1
    if not (h and ld and lc is not False) or verbose:
        print('%s %s Lemma H %s %s | LD %s | LC %s %s | bad %s' % (tag_, key, h, dict(res), why, lc, w, dict(bad)), flush=True)
    if not plants: return
    def dt(e2):                                            # would a dimension-only check already say NO?
        return 'same dims' if all(e2.dim(x, y) == post.dim(x, y) for x in post.V for y in post.V) else 'dims change'
    real = pr._pathsOutOfMutatedVertex                     # L-b plant: step 7 without tails (the old docstring)
    pr._pathsOutOfMutatedVertex = lambda q, i, t: [p for p in real(q, i, t) if len(p) == 1]
    try: Qn, Rn = pr.reduce(*pr.mutateAtVertex(Q, rels, k))
    finally: pr._pathsOutOfMutatedVertex = real
    fired = []
    if set(T(Qn.edges(keys=True))) == set(T(Qc.edges(keys=True))) and not ideals_equal(Qc, Rc, Rn, post, engine(Qn, Rn)):
        en = engine(Qn, Rn); fired.append('notail')
        out[('plant', 'ROW-notail', dt(en), 'NO' if not lemma_h(par, en, k, tag, outA, outR, collections.Counter())[0] else 'missed')] += 1
    # planted violations: the truth is NO for each
    o = [r for r in Rc if ap.source(r) == k]
    if o:
        R2 = [r for r in Rc if r is not o[0]]; e2 = engine(Qc, R2); fired.append('drop')
        out[('plant', 'ROW-drop', dt(e2), 'NO' if not lemma_h(par, e2, k, tag, outA, outR, collections.Counter())[0] else 'missed')] += 1
    out[('key', 'ROW-notail fired / ROW-drop fired at this step', tuple(x in fired for x in ('notail', 'drop')))] += 1
    if fired == ['drop']:                                  # notail plant void although a relation out of k exists
        why_ = 'arrows differ' if set(T(Qn.edges(keys=True))) != set(T(Qc.edges(keys=True))) else 'same ideal'
        print('notail void', tag_, why_, '| rels out of k*:', [dict(r) for r in o], flush=True)
    xs = [(x, P) for x in sorted(post.V) if x != k for P in post.B.get((k, x), []) if len(P) >= 1]
    if xs:
        R2 = list(Rc) + [ap.combination({xs[-1][1]: 1})]; e2 = engine(Qc, R2)
        out[('plant', 'ROW-false', dt(e2), 'NO' if not lemma_h(par, e2, k, tag, outA, outR, collections.Counter())[0] else 'missed')] += 1
    for name, side in (('ROW-sign', ap.source), ('COL-sign', ap.target)):   # same Cartan matrix, wrong relation
        two = [r for r in Rc if side(r) == k and len(r) >= 2]
        if two:
            p0 = sorted(two[0])[0]; flipped = {p: (-c if p == p0 else c) for p, c in two[0].items()}
            R2 = [r for r in Rc if r is not two[0]] + [ap.combination(flipped)]; e2 = engine(Qc, R2)
            samedim = all(e2.dim(x, y) == post.dim(x, y) for x in post.V for y in post.V)
            if ideals_equal(Qc, Rc, R2, post, e2): out[('plant', name, 'void: same ideal (truth YES)')] += 1; continue
            out[('plant', name, 'same Cartan' if samedim else 'Cartan changes',
                 'NO' if not lemma_h(par, e2, k, tag, outA, outR, collections.Counter())[0] else 'missed')] += 1
    i_ = [r for r in Rc if ap.target(r) == k]
    if i_:
        R2 = [r for r in Rc if r is not i_[0]]; e2 = engine(Qc, R2)
        out[('plant', 'COL-drop', dt(e2), 'NO' if not lemma_h(par, e2, k, tag, outA, outR, collections.Counter())[0] else 'missed')] += 1
    for n in range(nsub):
        e2, s2, _ = own_note(Qp, Rp, sign=-1, plant_at=n)
        if any(s2.get(a) != sub[a] for a in sub):          # same algebras on both sides: a map-level plant
            out[('plant', 'LD-sign', 'same dims', 'NO' if not ld_check(Qp, Rp, pre, Qc, post, s2, e2)[0]
                 else 'YES: the flipped map is also a certified isomorphism (plant void)')] += 1
            break
    if Rc:
        R2 = list(Rc[1:]); p2 = engine(Qc, R2)
        out[('plant', 'LD-drop', dt(p2), 'NO' if not ld_check(Qp, Rp, pre, Qc, p2, sub, edges)[0] else 'missed')] += 1
    nz = [P for x in sorted(par.V) for P in par.B.get((k, x), []) if len(P) >= 2]
    if nz:
        r2, w2 = lc_check(Q, rels, k, Qc, Rc, post, [{nz[0]: 1}])
        if w2 == 'arrows differ': d2 = 'arrows change'
        else:
            Qx, Rx = pr.reduce(*pr.mutateAtVertex(Q, list(rels) + [ap.combination({nz[0]: 1})], k)); d2 = dt(engine(Qx, Rx))
        out[('plant', 'LC-plant', d2, 'NO' if r2 is False else 'missed')] += 1

KEY = """key: ('plant', NAME, D, V).  V = the check's verdict on a planted violation (NO wanted; 'missed' = a miss).
  D says whether a dimension-only check would also have said NO: 'dims change' / 'arrows change' = yes (the plant
  is dimension-detectable, so it gives no element-level power); 'same dims' / 'same Cartan' = no (element-level
  power); 'Cartan changes' = dimension-detectable sign plant.  LD-sign keeps both algebras and changes only the map f.
  ('key', 'ROW-notail fired / ROW-drop fired ...', (a, b)) counts acyclic-child steps by which of the two fired."""

def report(out, t0):
    print(KEY)
    for kk, v in sorted(out.items(), key=str): print('  %6d  %s' % (v, kk))
    print('time %.0f s' % (time.time() - t0), flush=True)

def build(arrows, rels):
    A = pathAlgebra.PathAlgebra(); Q = nx.MultiDiGraph()
    for m, (x, y) in enumerate(arrows): Q.add_edge(x, y, key=sum(1 for a in arrows[:m] if a == (x, y)))
    A.quiver = Q
    A.arrowRels = [ap.combination({tuple(p): c for p, c in r.items()}) for r in rels]
    A.rels = [[list(ap.projectPath(p)) for p in r] for r in A.arrowRels]
    return A

def hand():
    out = collections.Counter(); t0 = time.time()
    e = lambda x, y, kk=0: (x, y, kk)
    # Fosse Ex. 3.1: a 1->2, b 2->3, g 3->4, e 3->5, d 4->6, z 5->6, h 6->7; I = (ab, gd + ez, dh, zh); i = 3
    A = build([(1, 2), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6), (6, 7)],
              [{(e(1, 2), e(2, 3)): 1}, {(e(3, 4), e(4, 6)): 1, (e(3, 5), e(5, 6)): 1},
               {(e(4, 6), e(6, 7)): 1}, {(e(5, 6), e(6, 7)): 1}])
    print('Fosse Ex. 3.1 gate', mutation.mutationIsPossibleAtVertex(A, 3)); step(A, 3, out, tag_='Fosse3.1@3', verbose=True)
    # referee r150: 1 -a-> 2 =(g, g')=> 3, r = a(g + g'), i = 1
    A = build([(1, 2), (2, 3), (2, 3)], [{(e(1, 2), e(2, 3, 0)): 1, (e(1, 2), e(2, 3, 1)): 1}])
    print('referee parallel gate', mutation.mutationIsPossibleAtVertex(A, 1)); step(A, 1, out, tag_='a(g+g\')@1', verbose=True)
    # referee r150 cyclic child: a 1->2, a' 1->3, g 2->4, d 4->3, I = (a g), i = 1 (cycle through 1*: L-d open case)
    A = build([(1, 2), (1, 3), (2, 4), (4, 3)], [{(e(1, 2), e(2, 4)): 1}])
    print('referee cyclic gate', mutation.mutationIsPossibleAtVertex(A, 1)); step(A, 1, out, tag_='cyclic@1', verbose=True)
    report(out, t0)

def e357():
    import toolsmith_endt357 as R143
    out = collections.Counter(); t0 = time.time()
    for w in ('b', 'a'):
        for d, mv, A, k, ch in R143.steps(w): step(A, k, out, tag_='%s%d %s' % (w, d, mv), verbose=True)
    report(out, t0)

def ball(n, lo, hi, plan):
    import theorist_jsilt as J
    L = nk.LinearNakayamaAlgebra.allOfLength(n); out = collections.Counter(); t0 = time.time()
    for idx in range(lo, min(hi, len(L))):
        A0 = L[idx]
        for k1 in sorted(A0.quiver.nodes):
            if not mutation.mutationIsPossibleAtVertex(A0, k1): continue
            out['depth1'] += 1
            if not plan: step(A0, k1, out, tag_='LNA%d F%d' % (idx, k1))
            c1 = J.child_of(A0, k1)
            if c1 is None or not nx.is_directed_acyclic_graph(c1.quiver): continue
            for k2 in sorted(c1.quiver.nodes):
                if not mutation.mutationIsPossibleAtVertex(c1, k2): continue
                out['depth2'] += 1
                if not plan: step(c1, k2, out, tag_='LNA%d F%d F%d' % (idx, k1, k2))
    print('n = %d, LNAs %d..%d of %d' % (n, lo, min(hi, len(L)), len(L)))
    report(out, t0)

def random_parents(nr, seed=151):
    """Probe of the L-d open case: random acyclic parents (4-6 vertices, n+1..n+3 arrows, parallels allowed, 1-3
    relations: monomial paths of length 2-3 or a difference/sum of two paths with the same ends), every gate-admitted
    vertex; full checks on acyclic children, LD on finite-dimensional cyclic ones."""
    import random
    rnd = random.Random(seed); out = collections.Counter(); t0 = time.time()
    print('random: %d draws, seed %d' % (nr, seed))
    for draw in range(nr):
        n = rnd.randint(4, 6); arrows = []
        for _ in range(n + rnd.randint(1, 3)):
            x = rnd.randrange(n - 1); arrows.append((x, rnd.randrange(x + 1, n)))
        A0 = build(arrows, [])
        E = T(A0.quiver.edges(keys=True)); allp = [(e,) for e in E]; fr = list(allp)
        while fr:
            fr = [p + (e,) for p in fr for e in E if e[0] == p[-1][1] and len(p) < 3]; allp += fr
        long = [p for p in allp if len(p) >= 2]
        if not long: continue
        rels = []
        for _ in range(rnd.randint(1, 3)):
            p = rnd.choice(long); par = [q for q in long if q != p and q[0][0] == p[0][0] and q[-1][1] == p[-1][1]]
            rels.append({p: 1, par[0]: rnd.choice((1, -1))} if par and rnd.random() < 0.5 else {p: 1})
        A = build(arrows, rels)
        for k in sorted(A.quiver.nodes):
            try:
                if not mutation.mutationIsPossibleAtVertex(A, k): continue
                out['gate-admitted'] += 1; step(A, k, out, tag_='draw%d @%d' % (draw, k))
            except Exception as ex:
                out[('error', type(ex).__name__)] += 1
    report(out, t0)

if __name__ == '__main__':
    m = sys.argv[1]; args = [a for a in sys.argv[2:] if not a.startswith('--')]
    if m == 'hand': hand()
    elif m == 'e357': e357()
    elif m == 'ball':
        n = int(args[0]); lo, hi = (int(args[1]), int(args[2])) if len(args) > 2 else (0, 10 ** 9)
        ball(n, lo, hi, '--plan' in sys.argv)
    elif m == 'random':
        sd = [int(a.split('=')[1]) for a in sys.argv if a.startswith('--seed=')]
        random_parents(int(args[0]) if args else 200, sd[0] if sd else 151)
