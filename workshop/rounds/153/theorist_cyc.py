"""Round 153 (theorist), T5 / H-023 Step 4 residue: children with a cycle through i*.

Checks the three ingredients of the proof in rounds/153/theorist.md on gate-admitted steps out of random acyclic
parents whose child has an oriented cycle through i* (pre = procedure.mutateAtVertex, post = procedure.reduce(pre)):

  SHAPE  every arrow of the pre-child into i* is a flip and every arrow out of i* an rbar (counted against the parent:
         in-degree of i* = #arrows out of i, out-degree = #relations out of i), Q' minus i* is acyclic, and for every
         (alpha, r) the pre-child carries the step-5 relation alpha* rbar_r - r/alpha.
  BOUND  weight of a path = number of its arrows that are not flips; lam = longest path of Q, M = lam + 2.  Lemma B:
         every path of weight >= M of the pre-child lies in I' (checked in kQ'/(I' + weight >= M+1): each weight-M
         path has normal form 0; dims agree).  So kQ'/I' = kQ'/(I' + weight >= M) exactly, finite-dimensional, and
         its slot dimensions are compared with R C R^T.
  NOTE   the library's Note choice rule re-run by hand, flagging any replacement that contains its own arrow
         (self-reference), and `procedure.reduce` run under a 20 s alarm (a self-referential replacement that meets
         another relation makes `arrowPaths.substituteArrow` loop).  With no self-reference, the Note is a chain of
         Tietze moves (Lemma T) and post = pre; the certificate f (surjective, f(pre rels) = 0 in post) plus equal
         exact dims is also checked, post's exact truncation being justified by Lemma B transported along f.

Controls (power): DROP5 -- one step-5 relation alpha* rbar_r - r/alpha with (alpha, r) on a cycle through i* removed
from the pre-child: Lemma B's proof no longer applies, and the check reports whether a length-M path survives;
SELF -- a planted self-referential Note set (a - b c a ...) must be flagged by the self-reference detector.

usage (from the repository root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/153/theorist_cyc.py hand
  timeout 10m .venv/bin/python -W ignore workshop/rounds/153/theorist_cyc.py random NR [--seed=S] [--maxv=V] [--walkcap=C] [--minimal]
"""
import sys, time, collections, warnings, random, signal
from fractions import Fraction
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/149'); sys.path.insert(0, 'workshop/rounds/151')
warnings.simplefilter('ignore')
import networkx as nx
from toolsmith_si import Cyc, _echelon, _reduce

class WCyc:
    """kQ'/(I' + span of paths of weight >= W), where weight = number of arrows that do not end at the mutated
    vertex k (flips weigh 0).  Lemma B: every path of weight >= lam + 2 lies in I', so W = lam + 2 is exact."""
    def __init__(s, quiver, rels, W, k):
        s.Q, s.W = quiver, W; s.E = sorted(quiver.edges(keys=True), key=repr); s.V = sorted(quiver.nodes)
        wt = lambda p: sum(1 for a in p if a[1] != k); s.wt = wt
        s.P = collections.defaultdict(list)
        for v in s.V: s.P[(v, v)].append(())
        fr = [(e,) for e in s.E if wt((e,)) <= W]
        while fr:
            nf = []
            for p in fr:
                s.P[(p[0][0], p[-1][1])].append(p)
                nf += [p + (e,) for e in s.E if e[0] == p[-1][1] and wt(p + (e,)) <= W]
            fr = nf
        I = collections.defaultdict(list)
        for (x, y), ps in s.P.items():
            for p in ps:
                if wt(p) == W: I[(x, y)].append({p: 1})
        for r in rels:
            terms = [(T(p), Fraction(c)) for p, c in r.items() if c]
            a, b = terms[0][0][0][0], terms[0][0][-1][1]
            for i in s.V:
                for u in s.P[(i, a)]:
                    for j in s.V:
                        for v in s.P[(b, j)]:
                            vec = {}
                            for w, c in terms:
                                q = u + w + v
                                if wt(q) <= W: vec[q] = vec.get(q, 0) + c
                            if any(vec.values()): I[(i, j)].append(vec)
        order = lambda p: (wt(p), len(p), repr(p))
        s.piv = {xy: _echelon(I[xy], order) for xy in s.P}
        s.B = {xy: [p for p in ps if p not in s.piv[xy]] for xy, ps in s.P.items()}
    def dim(s, x, y): return len(s.B.get((x, y), []))
    def nf(s, comb, x, y): return _reduce(comb, s.piv.get((x, y), {}))
from quivermutation import procedure as pr, arrowPaths as ap, mutation, pathAlgebra

def T(p): return tuple(tuple(a) for a in p)
def comb(r): return {T(p): Fraction(c) for p, c in r.items() if c}

def build(arrows, rels):
    A = pathAlgebra.PathAlgebra(); Q = nx.MultiDiGraph()
    for m, (x, y) in enumerate(arrows): Q.add_edge(x, y, key=sum(1 for a in arrows[:m] if a == (x, y)))
    A.quiver = Q
    A.arrowRels = [ap.combination({tuple(p): c for p, c in r.items()}) for r in rels]
    A.rels = [[list(ap.projectPath(p)) for p in r] for r in A.arrowRels]
    return A

def add(d, k, c):
    d[k] = d.get(k, 0) + c
    if d[k] == 0: del d[k]

def substitute(rel, a, repl):
    out = {}
    for p, c in rel.items():
        terms = [((), c)]
        for b in p:
            if b == a: terms = [(t + q, d * e) for t, d in terms for q, e in repl.items()]
            else: terms = [(t + (b,), d) for t, d in terms]
        for t, d in terms: add(out, t, d)
    return out

def own_note(rels):
    """The library's Note choice rule (first relation with a one-arrow path, its smallest such path).
    Returns (substitution map arrow -> final replacement, deleted arrows, number of self-referential steps)."""
    rels = [comb(r) for r in rels if r]; sub = {}; selfref = 0
    while True:
        for idx, rel in enumerate(rels):
            singles = sorted(p for p in rel if len(p) == 1)
            if not singles: continue
            a = singles[0][0]; c = rel[singles[0]]
            repl = {p: -d / c for p, d in rel.items() if p != singles[0]}
            if any(a in p for p in repl): return sub, None, selfref + 1
            sub = {b: substitute(v, a, repl) for b, v in sub.items()}; sub[a] = repl
            rels = [r2 for r2 in (substitute(o, a, repl) for o in rels[:idx] + rels[idx + 1:]) if r2]
            break
        else:
            return sub, set(sub), selfref

WALKCAP = 1500
MINIMAL = False
class Alarm(Exception): pass
def _alarm(*_): raise Alarm()

def through_k_cycle(Qp, k):
    return any(k in c and len(c) > 1 for c in nx.strongly_connected_components(Qp))

def shape(Q, rels, k, Qp, Rp):
    outA, outR = ap.arrowsOutOf(Q, k), [r for r in rels if ap.source(r) == k]
    ins, outs = list(Qp.in_edges(k, keys=True)), list(Qp.out_edges(k, keys=True))
    ok = len(ins) == len(outA) and len(outs) == len(outR)
    ok &= nx.is_directed_acyclic_graph(Qp.subgraph([v for v in Qp.nodes if v != k]))
    # step-5 relations: one with exactly one path through k of the form (flip, rbar), per (flip, rbar) pair
    pairs = set()
    for r in Rp:
        for p in r:
            if len(p) == 2 and p[0][1] == k and p[1][0] == k: pairs.add((T(p)[0], T(p)[1]))
    ok &= len(pairs) == len(ins) * len(outs)
    return ok

def npaths(Qp, k, W):
    n, fr = 0, [((e,), int(e[1] != k)) for e in Qp.edges(keys=True)]
    while fr and n <= WALKCAP:
        n += len(fr)
        fr = [(p + (e,), w + int(e[1] != k)) for p, w in fr for e in Qp.out_edges(p[-1][1], keys=True)
              if w + int(e[1] != k) <= W]
    return n

def exact(Qp, Rp, M, k):
    """kQ'/(I' + weight >= M) and a witness that weight-M paths lie in I' modulo weight >= M + 3."""
    e, big = WCyc(Qp, Rp, M, k), WCyc(Qp, Rp, M + 1, k)
    survivors = sum(1 for (x, y), ps in big.P.items() for p in ps if big.wt(p) == M and big.nf({p: 1}, x, y))
    stable = all(e.dim(x, y) == big.dim(x, y) for x in e.V for y in e.V)
    return e, survivors, stable

def cartan_ok(Q, rels, k, e_par, e_child):
    V = sorted(Q.nodes); ix = {v: n for n, v in enumerate(V)}; s = len(V)
    C = [[e_par.dim(x, y) for y in V] for x in V]
    R = [[int(a == b) for b in range(s)] for a in range(s)]; R[ix[k]] = [0] * s; R[ix[k]][ix[k]] = -1
    for _t, h, _kk in ap.arrowsOutOf(Q, k): R[ix[k]][ix[h]] += 1
    RC = [[sum(R[a][m] * C[m][b] for m in range(s)) for b in range(s)] for a in range(s)]
    RCR = [[sum(RC[a][m] * R[b][m] for m in range(s)) for b in range(s)] for a in range(s)]
    return all(RCR[ix[x]][ix[y]] == e_child.dim(x, y) for x in V for y in V)

def step(A, k, out, tag='', verbose=False, controls=True):
    Q, rels = A.quiver, pr.relationsFrom(A)
    Qp, Rp = pr.mutateAtVertex(Q, rels, k)
    if not through_k_cycle(Qp, k): out['child without a cycle through i*'] += 1; return
    out['cyclic-through-i* children'] += 1
    lam = nx.dag_longest_path_length(Q); M = lam + 2
    out[('SHAPE', shape(Q, rels, k, Qp, Rp))] += 1
    walks = npaths(Qp, k, M + 1)
    if walks > WALKCAP: out['BOUND skipped (size)'] += 1; e = None
    else:
        e, surv, stable = exact(Qp, Rp, M, k)
        out[('BOUND: length-M paths surviving', surv)] += 1
        out[('BOUND: dims stable M..M+1', stable)] += 1
        lmax = max((len(p) for ps in e.B.values() for p in ps), default=0)
        out[('longest nonzero path (length) / weight bound M', '%d/%d' % (lmax, M))] += 1
        par = Cyc(Q, rels, lam + 2)
        out[('dims = R C R^T (exact, pre-child)', cartan_ok(Q, rels, k, par, e))] += 1
    sub, deleted, selfref = own_note(Rp)
    out[('NOTE self-referential replacement', selfref)] += 1
    old = signal.signal(signal.SIGALRM, _alarm); signal.alarm(20)
    try:
        Qc, Rc = pr.reduce(Qp, Rp); hang = False
    except Alarm:
        hang = True
    finally:
        signal.alarm(0); signal.signal(signal.SIGALRM, old)
    out[('library reduce hung (20 s)', hang)] += 1
    if hang or deleted is None:
        print('!!', tag, 'selfref', selfref, 'hang', hang, flush=True); return
    same = set(T(Qc.edges(keys=True))) == set(T(Qp.edges(keys=True))) - deleted
    out[('NOTE: own deleted arrows = library deleted arrows', same)] += 1
    if e is not None and same:
        post = WCyc(Qc, Rc, M, k)
        img_ok = True
        for r in Rp:
            r = comb(r); img = {}
            for p, c in r.items():
                v = {p: c}
                for a, repl in sub.items(): v = substitute(v, a, repl)
                for q, d in v.items(): add(img, q, d)
            if img:
                x, y = next(iter(r))[0][0], next(iter(r))[-1][1]
                if post.nf(img, x, y): img_ok = False
        dims = all(post.dim(x, y) == e.dim(x, y) for x in e.V for y in e.V)
        out[('CERT f(pre rels)=0 in post and equal exact dims', img_ok and dims)] += 1
    if verbose: print(tag, 'M', M, 'selfref', selfref, flush=True)
    if controls and e is not None:
        # DROP5: remove one step-5 relation on a cycle through k
        scc = next(c for c in nx.strongly_connected_components(Qp) if k in c)
        for n, r in enumerate(Rp):
            twos = [p for p in r if len(p) == 2 and p[0][1] == k and p[1][0] == k]
            if twos and twos[0][0][0] in scc and twos[0][1][1] in scc:
                R2 = Rp[:n] + Rp[n + 1:]
                e2, surv2, stable2 = exact(Qp, R2, M, k)
                out[('DROP5 control: length-M paths survive (NO = bound fails)', surv2 > 0)] += 1
                break

def hand():
    out = collections.Counter(); t0 = time.time()
    e = lambda x, y, kk=0: (x, y, kk)
    # referee r150 cyclic child: a 1->2, a' 1->3, g 2->4, d 4->3, I = (a g), i = 1
    A = build([(1, 2), (1, 3), (2, 4), (4, 3)], [{(e(1, 2), e(2, 4)): 1}])
    print('referee cyclic gate', mutation.mutationIsPossibleAtVertex(A, 1)); step(A, 1, out, 'cyclic@1', True)
    # SELF control: a planted self-referential Note set must be flagged
    a, b, c = (1, 2, 0), (2, 1, 0), (1, 2, 1)
    sub, deleted, selfref = own_note([{(a,): 1, (a, b, c): -1}])
    print('SELF control (planted a = a b c): self-reference flagged', selfref == 1 and deleted is None)
    report(out, t0)

def report(out, t0):
    for kk, v in sorted(out.items(), key=str): print('  %6d  %s' % (v, kk))
    print('time %.0f s' % (time.time() - t0), flush=True)

def random_parents(nr, seed, maxv):
    """Acyclic parents biased to cycles through i*: vertex 0 has 2-3 arrows out, relations out of 0 end at vertices
    from which a target of an arrow out of 0 is reachable when possible; relations of mixed length (monomial,
    two- and three-term, lengths 2-4, redundant ones such as r.gamma allowed)."""
    rnd = random.Random(seed); out = collections.Counter(); t0 = time.time()
    print('random: %d draws, seed %d, <= %d vertices' % (nr, seed, maxv))
    for draw in range(nr):
        n = rnd.randint(4, maxv); arrows = [(0, rnd.randrange(1, n)) for _ in range(rnd.randint(2, 3))]
        for _ in range(n + rnd.randint(0, 3)):
            x = rnd.randrange(n - 1); arrows.append((x, rnd.randrange(x + 1, n)))
        A0 = build(arrows, [])
        E = T(A0.quiver.edges(keys=True)); allp = [(a,) for a in E]; fr = list(allp)
        while fr:
            fr = [p + (a,) for p in fr for a in E if a[0] == p[-1][1] and len(p) < 4]; allp += fr
        long = [p for p in allp if len(p) >= 2]
        if not long: continue
        rels = []
        for _ in range(rnd.randint(1, 4)):
            src0 = [p for p in long if p[0][0] == 0]
            p = rnd.choice(src0 if src0 and rnd.random() < 0.7 else long)
            par = [q for q in long if q != p and q[0][0] == p[0][0] and q[-1][1] == p[-1][1]]
            rnd.shuffle(par); m = rnd.choice((0, 1, 1, 2))
            rels.append({p: 1, **{q: rnd.choice((1, -1, 2)) for q in par[:m]}})
        A = build(arrows, rels)
        if MINIMAL: A = pr.toPathAlgebra(*pr.reduce(A.quiver, pr.relationsFrom(A)))   # minimal generators, as the search has
        if MINIMAL and not nx.is_directed_acyclic_graph(A.quiver): continue
        for k in sorted(A.quiver.nodes):
            try:
                if not mutation.mutationIsPossibleAtVertex(A, k): continue
                out['gate-admitted'] += 1; step(A, k, out, 'draw%d @%d' % (draw, k))
            except Exception as ex:
                out[('error', type(ex).__name__, str(ex)[:60])] += 1
                print('!! draw %d @%d %s: arrows %s rels %s' % (draw, k, type(ex).__name__, arrows,
                      [{tuple((a[0], a[1], a[2]) for a in p): c for p, c in r.items()} for r in rels]), flush=True)
    report(out, t0)

def case():
    """Claim (c): a non-minimal acyclic parent whose cyclic child gets a self-referential Note (seed 1, draw 290)."""
    e = lambda x, y, kk=0: (x, y, kk)
    arrows = [(0, 1), (0, 1), (0, 5), (4, 5), (0, 2), (1, 2), (2, 4), (1, 3), (2, 5)]
    a0, a1, c, d, f, h, ee = e(0, 1), e(0, 1, 1), e(0, 2), e(1, 2), e(2, 4), e(2, 5), e(4, 5)
    rels = [{(c, f): 1, (a0, d, f): 2, (a1, d, f): 2}, {(a1, d, f): 1, (c, f): -1, (a0, d, f): 1},
            {(a1, d, f, ee): 1, (c, f, ee): -1, (a0, d, h): -1}, {(a0, d): 1, (a1, d): 1}]
    A = build(arrows, rels); Q, R = A.quiver, pr.relationsFrom(A)
    print('gate', mutation.mutationIsPossibleAtVertex(A, 0))
    Qp, Rp = pr.mutateAtVertex(Q, R, 0); print('cycle through 0*', through_k_cycle(Qp, 0))
    print('own Note self-referential steps', own_note(Rp)[2])
    try: pr.reduce(Qp, Rp); print('reduce returned')
    except pr.SelfReferentialNoteError as ex: print('reduce raised SelfReferentialNoteError:', ex)
    Qm, Rm = pr.reduce(Q, R); print('minimal parent: %d relations (was 4)' % len(Rm))
    Qp, Rp = pr.mutateAtVertex(Qm, Rm, 0); print('minimal parent: self-ref', own_note(Rp)[2]); pr.reduce(Qp, Rp)
    print('minimal parent: reduce returned')

def head_procedure():
    """quivermutation/procedure.py as committed at HEAD (before the round-153 guard), loaded as a sibling module."""
    import subprocess, importlib.util, types
    src = subprocess.run(['git', 'show', 'HEAD:quivermutation/procedure.py'], capture_output=True, text=True,
                         check=True).stdout
    mod = types.ModuleType('quivermutation._head_procedure'); mod.__package__ = 'quivermutation'
    mod.__file__ = 'HEAD:quivermutation/procedure.py'
    exec(compile(src, mod.__file__, 'exec'), mod.__dict__)
    return mod

def heads():
    """Referee item 2: HEAD's reduce (no guard) on both self-referential children, 30 s alarm each; and the
    referee's a, x, y example, where HEAD's drop is right and the guard now decides it exactly."""
    hp = head_procedure(); e = lambda x, y, kk=0: (x, y, kk)
    insts = {
        'seed 1 draw 290 (case c)': ([(0, 1), (0, 1), (0, 5), (4, 5), (0, 2), (1, 2), (2, 4), (1, 3), (2, 5)],
            [{(e(0, 2), e(2, 4)): 1, (e(0, 1), e(1, 2), e(2, 4)): 2, (e(0, 1, 1), e(1, 2), e(2, 4)): 2},
             {(e(0, 1, 1), e(1, 2), e(2, 4)): 1, (e(0, 2), e(2, 4)): -1, (e(0, 1), e(1, 2), e(2, 4)): 1},
             {(e(0, 1, 1), e(1, 2), e(2, 4), e(4, 5)): 1, (e(0, 2), e(2, 4), e(4, 5)): -1, (e(0, 1), e(1, 2), e(2, 5)): -1},
             {(e(0, 1), e(1, 2)): 1, (e(0, 1, 1), e(1, 2)): 1}]),
        'seed 2 draw 258': ([(0, 4), (0, 1), (1, 4), (1, 3), (3, 4), (4, 5), (2, 4), (0, 4), (4, 5), (2, 3)],
            [{(e(0, 1), e(1, 4), e(4, 5, 1)): 1, (e(0, 4), e(4, 5, 1)): 2},
             {(e(0, 1), e(1, 4), e(4, 5)): 1, (e(0, 4), e(4, 5, 1)): 1},
             {(e(0, 1), e(1, 3)): 1},
             {(e(0, 1), e(1, 4)): 1, (e(0, 1), e(1, 3), e(3, 4)): 1}])}
    for name, (arrows, rels) in insts.items():
        A = build(arrows, rels); Q, R = A.quiver, pr.relationsFrom(A)
        Qp, Rp = pr.mutateAtVertex(Q, R, 0)
        print(name, '| gate', mutation.mutationIsPossibleAtVertex(A, 0), '| cycle through 0*', through_k_cycle(Qp, 0),
              '| own Note self-ref', own_note(Rp)[2], flush=True)
        try: pr.reduce(Qp, Rp); print('   guarded reduce returned')
        except pr.SelfReferentialNoteError as ex: print('   guarded reduce raised SelfReferentialNoteError')
        old = signal.signal(signal.SIGALRM, _alarm); signal.alarm(30); t = time.time()
        try: hp.reduce(Qp, Rp); print('   HEAD reduce returned after %.0f s' % (time.time() - t))
        except Alarm: print('   HEAD reduce still running at the 30 s alarm (hang)')
        finally: signal.alarm(0); signal.signal(signal.SIGALRM, old)
        Qm, Rm = pr.reduce(Q, R); Qp, Rp = pr.mutateAtVertex(Qm, Rm, 0)
        print('   reduce(parent) first: %d relations (was %d), self-ref %d' % (len(Rm), len(R), own_note(Rp)[2]))
        pr.reduce(Qp, Rp); print('   guarded reduce on that child returned', flush=True)
    # referee's example: a 1->2, x 2->3, y 3->2, I = (a - a x y, x y x); a = a (xy)^2 in I, so A = kQ/(a, xyx)
    Q = nx.MultiDiGraph(); a, x, y = e(1, 2), e(2, 3), e(3, 2)
    for arr in (a, x, y): Q.add_edge(*arr)
    rels = [ap.combination([((a,), 1), ((a, x, y), -1)]), ap.combination([((x, y, x), 1)])]
    for tag, mod in (('HEAD', hp), ('guarded', pr)):
        Qr, Rr = mod.reduce(Q, rels)
        print('a,x,y example, %s reduce: arrows %s, relations %s' % (tag, sorted(Qr.edges()), ap.projectToPathSets(Rr)))
    try: pr.reduce(Q, [ap.combination([((a,), 1), ((a, e(2, 1), a), -1)])]); print('a = a b a: returned')
    except pr.SelfReferentialNoteError: print('a = a b a alone: guarded reduce raised (the old drop was wrong here)')

if __name__ == '__main__':
    m = sys.argv[1]; args = [a for a in sys.argv[2:] if not a.startswith('--')]
    opt = dict(a[2:].split('=') for a in sys.argv if a.startswith('--') and '=' in a)
    WALKCAP = int(opt.get('walkcap', WALKCAP)); MINIMAL = '--minimal' in sys.argv
    if m == 'hand': hand()
    elif m == 'case': case()
    elif m == 'heads': heads()
    elif m == 'random': random_parents(int(args[0]) if args else 50, int(opt.get('seed', 153)), int(opt.get('maxv', 6)))
