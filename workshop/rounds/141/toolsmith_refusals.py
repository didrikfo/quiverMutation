"""Round 141 (toolsmith): the owed refusals in the gate and the tilting test, measured.

(a) `mutation.isTiltingAtVertex` returns False when some relation has `arrowPaths.isIllegalRelation` True (E-351).
(b) `procedure.isMutable` (the gate) and `isTiltingAtVertex` return False when an oriented cycle lies upstream of the
    vertex (`arrowPaths.hasCycleUpstream`; E-329, R-018).
"OLD" below = the same library code with both refusals switched off (the predicates patched to False), which is exactly
the code before this round (the refusals are the only change).

  seeds               : E-351 abd + cd (Hom engine 129/theorist_jsilt.py), E-329's bag, round 127's seed, a legal 3-cycle.
  sweep N MAXA LREL   : 127/toolsmith_cycgate.py's monomial cyclic parents, but EVERY (side, vertex) with an out-arrow
                        (also D(i) cyclic); OLD/NEW gate and J against the exact gate, by where the cycle is.
  glue NL [--long]    : the same on 127's glued LNA + 2-cycle family (--long: length-4 glue relations, 175 wrong before).
  count N [K]         : how often a refusal fires (a) in fm.derivedOrbits(N) (the F-041 pair list) and (b) in the F-041
                        meet (search.meetingPoints(A, B, 3, alsoDual=True)) off and with refuseNonTilting on, for every pair
                        (or K evenly spaced pairs); joined counts.
  regress             : 137/toolsmith_t10walk.py regress (E-318, E-323 refused with the option on; seeds 514, 3277).
  time N              : per-call cost of the gate and the test, OLD vs NEW, at every vertex of every LNA of length N.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/141/toolsmith_refusals.py seeds"""
import sys, time, warnings, collections, contextlib, importlib.util, copy
sys.path.insert(0, '.'); sys.path.insert(0, 'tests')
warnings.simplefilter('ignore')
from quivermutation import arrowPaths as ap, procedure, mutation, search, nakayama as nk, freeMoves as fm, lnaMoves as lm

def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

_UP, _ILL = ap.hasCycleUpstream, ap.isIllegalRelation
FIRE = collections.Counter()

@contextlib.contextmanager
def old():
    ap.hasCycleUpstream = lambda q, v: False; ap.isIllegalRelation = lambda q, r: False
    try: yield
    finally: ap.hasCycleUpstream, ap.isIllegalRelation = _UP, _ILL

def gate(A, v, use_old=False):
    if use_old:
        with old(): return mutation.mutationIsPossibleAtVertex(A, v)
    return mutation.mutationIsPossibleAtVertex(A, v)

def tilt(A, v, use_old=False):
    if use_old:
        with old(): return mutation.isTiltingAtVertex(A, v)
    return mutation.isTiltingAtVertex(A, v)

# ------------------------------------------------------------------ counters (installed only by `count`)
def install_counters():
    def up(q, v):
        r = _UP(q, v); FIRE['upstream checks'] += 1; FIRE['upstream TRUE'] += bool(r); return r
    ap.hasCycleUpstream = up
    orig = mutation.isTiltingAtVertex
    def tl(A, v):
        FIRE['tilt calls'] += 1
        if any(_ILL(A.quiver, r) for r in procedure.relationsFrom(A)): FIRE['illegal TRUE in tilt'] += 1
        r = orig(A, v); FIRE['tilt False'] += not r; return r
    mutation.isTiltingAtVertex = tl          # search.py looks it up by attribute

# ------------------------------------------------------------------ seeds
def seeds():
    J = load('jsilt', 'workshop/rounds/129/theorist_jsilt.py')
    E = [(1, 2), (2, 3), (3, 5), (4, 3)]
    for name, R in (('joint abd+cd', [{(0, 1, 2): 1, (3, 2): 1}]), ('split abd, cd', [{(0, 1, 2): 1}, {(3, 2): 1}])):
        A = J.build(E, R); ch = None
        hom = J.test(A, 3, ch)['tilting'] if name.startswith('split') else None
        print('[E-351] %-14s at 3: illegal %s | tilt OLD %s NEW %s | gate OLD %s NEW %s | Hom tilting %s'
              % (name, [_ILL(A.quiver, r) for r in procedure.relationsFrom(A)], tilt(A, 3, True), tilt(A, 3),
                 gate(A, 3, True), gate(A, 3), hom if hom is not None else '(same ideal as split; E-351: False)'))
    from helpers import path_algebra
    C = load('cycgate', 'workshop/rounds/127/toolsmith_cycgate.py')
    for tag, arrows, rels, i in (
            ('E-329 bag', {'x1': (1, 2), 'x2': (2, 3), 'a': (4, 5), 'b': (5, 4), 'g': (5, 1)}, [('a', 'b'), ('b', 'a', 'g', 'x1')], 1),
            ('r127 seed', {'p': (1, 2), 'q': (2, 1), 'r': (1, 3), 's': (3, 4)}, [('p', 'q'), ('r', 's')], 3),
            ('legal 3-cycle', {'a': (4, 5), 'b': (5, 6), 'c': (6, 4), 'g': (4, 1), 'x1': (1, 2), 'x2': (2, 3)}, [('c', 'a'), ('x1', 'x2')], 1)):
        ps = C.nonzero_paths(arrows, rels); ex = C.exact_gate(arrows, rels, ps, i)[0]
        names = sorted(arrows); vp = lambda p: [arrows[p[0]][0]] + [arrows[a][1] for a in p]
        A = path_algebra([list(arrows[a]) for a in names], [[vp(r)] for r in rels])
        print('[%s] at %d: upstream cycle %s, illegal %s | exact gate %s | gate OLD %s NEW %s | tilt OLD %s NEW %s'
              % (tag, i, _UP(A.quiver, i), any(_ILL(A.quiver, r) for r in procedure.relationsFrom(A)), ex,
                 gate(A, i, True), gate(A, i), tilt(A, i, True), tilt(A, i)))

# ------------------------------------------------------------------ sweeps against the exact gate
def tally_instance(T, C, n, ar, rl, ps, i, fam):
    ex = C.exact_gate(ar, rl, ps, i)[0]
    names = sorted(ar); vp = lambda p: [ar[p[0]][0]] + [ar[a][1] for a in p]
    from helpers import path_algebra
    A = path_algebra([list(ar[a]) for a in names], [[vp(r)] for r in rl])
    up = _UP(A.quiver, i); down = C.has_cycle(C.reach(n, ar, i), ar)
    ill = any(_ILL(A.quiver, r) for r in procedure.relationsFrom(A))
    cat = ('up' if up else '') + ('down' if down else '') or 'elsewhere'
    cat += '/illegal' if ill else '/legal'
    g0, g1, t0, t1 = gate(A, i, True), gate(A, i), tilt(A, i, True), tilt(A, i)
    T[cat]['inst'] += 1; T[cat]['exact True'] += ex
    T[cat]['OLD gate over-admits'] += g0 and not ex; T[cat]['NEW gate over-admits'] += g1 and not ex
    T[cat]['OLD gate under'] += ex and not g0; T[cat]['NEW gate refuses exact-True'] += ex and not g1
    T[cat]['OLD tilt over'] += t0 and not ex; T[cat]['NEW tilt over'] += t1 and not ex
    T[cat]['OLD tilt under'] += ex and not t0; T[cat]['NEW tilt refuses exact-True'] += ex and not t1
    if g1 and not ex and len(fam) < 5: fam.append((C.fmt(ar, rl), i, cat))

def report(T, fam, head, t):
    print(head, '(%.0f s)' % t)
    for cat in sorted(T): print('  %-18s' % cat, dict(T[cat]))
    print('  NEW gate over-admissions left:', sum(T[c]['NEW gate over-admits'] for c in T), fam,
          '| NEW tilt over-admissions left:', sum(T[c]['NEW tilt over'] for c in T))

def sweep(n, MAXA, LREL):
    C = load('cycgate', 'workshop/rounds/127/toolsmith_cycgate.py'); T = collections.defaultdict(collections.Counter); fam = []
    t = time.time()
    for arrows, rels, paths in C.enumerate_parents(n, MAXA, LREL):
        for side in ('A', 'Aop'):
            ar, rl = (arrows, rels) if side == 'A' else C.opposite(arrows, rels)
            ps = paths if side == 'A' else [tuple(reversed(p)) for p in paths]
            for i in range(1, n + 1):
                if any(s == i for s, _ in ar.values()): tally_instance(T, C, n, ar, rl, ps, i, fam)
    report(T, fam, '[SWEEP n=%d arrows<=%d rel length<=%d, all (side, vertex) with an out-arrow]' % (n, MAXA, LREL), time.time() - t)

def glue(NL, long):
    C = load('cycgate', 'workshop/rounds/127/toolsmith_cycgate.py'); T = collections.defaultdict(collections.Counter); fam = []
    t = time.time()
    for n, arrows, rels, paths in C.glue_parents(NL, long=long):
        for side in ('A', 'Aop'):
            ar, rl = (arrows, rels) if side == 'A' else C.opposite(arrows, rels)
            ps = paths if side == 'A' else [tuple(reversed(p)) for p in paths]
            for i in range(1, n + 1):
                if any(s == i for s, _ in ar.values()): tally_instance(T, C, n, ar, rl, ps, i, fam)
    report(T, fam, '[GLUE nL<=%d%s, all (side, vertex)]' % (NL, ' long' if long else ''), time.time() - t)

# ------------------------------------------------------------------ F-041 regression
def count(N, K=None):
    F = load('f041', 'workshop/rounds/130/toolsmith_f041refuse.py')     # patches isTiltingAtVertex with its own counter; harmless
    install_counters()
    t = time.time(); lnas, where, P = F.orbitsAndPairs(N)
    print('[ORBITS n=%d] %d LNAs, %d orbits, %d F-041 pairs; fired: %s (%.0f s)'
          % (N, len(lnas), len(set(where.values())), len(P), dict(FIRE), time.time() - t), flush=True)
    idx = range(len(P)) if K is None else sorted({round(j * (len(P) - 1) / max(1, K - 1)) for j in range(K)})
    joined = {False: 0, True: 0}; FIRE.clear(); t = time.time()
    for j in idx:
        a, b = P[j]
        for flag in (False, True):
            X, Y = (nk.LinearNakayamaAlgebra(N, list(x)) for x in (a, b))
            m = search.meetingPoints(X, Y, 3, alsoDual=True, refuseNonTilting=flag)
            joined[flag] += bool(m)
    print('[F-041 n=%d] pairs %d of %d: joined off %d, on %d; fired: %s (%.0f s)'
          % (N, len(idx), len(P), joined[False], joined[True], dict(FIRE), time.time() - t), flush=True)

def regress():
    sys.argv = ['x', 'regress']; W = load('t10walk', 'workshop/rounds/137/toolsmith_t10walk.py'); W.regress()

def timing(N):
    algs = [nk.LinearNakayamaAlgebra(N, list(r)) for r in fm.allLNAs(N)] if hasattr(fm, 'allLNAs') else None
    if algs is None:
        lnas, _, _ = load('f041', 'workshop/rounds/130/toolsmith_f041refuse.py').orbitsAndPairs(N)
        algs = [nk.LinearNakayamaAlgebra(N, list(r)) for r in lnas]
    calls = [(A, v) for A in algs for v in A.quiver.nodes]
    for name, f in (('gate', gate), ('tilt', tilt)):
        res = {}
        for use_old in (True, False, True, False):
            t = time.time(); out = [f(A, v, use_old) for A, v in calls]; res.setdefault(use_old, []).append(time.time() - t)
            res[('v', use_old)] = out
        print('[TIME n=%d] %s: %d calls; OLD %.2f/%.2f s, NEW %.2f/%.2f s; answers identical %s'
              % (N, name, len(calls), *res[True], *res[False], res[('v', True)] == res[('v', False)]), flush=True)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'seeds': seeds()
    elif a[0] == 'sweep': sweep(int(a[1]), int(a[2]), int(a[3]))
    elif a[0] == 'glue': glue(int(a[1]), '--long' in a)
    elif a[0] == 'count': count(int(a[1]), int(a[2]) if len(a) > 2 else None)
    elif a[0] == 'regress': regress()
    elif a[0] == 'time': timing(int(a[1]))
