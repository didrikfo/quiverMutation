"""Round 147 (toolsmith): T10 / H-032 at n = 12 with `refuseNonTilting` on, depth 6 -- sizing, shards, components.

Same walk, node identity, join rules and ball files as round 141's experimentalist_h032.py (E-361), which this imports
(group census, comp, keyGraph).  Two speed-ups, neither changes a node, a key or a verdict:
  * library (quivermutation/arrowPaths.py, round 147): `allPathsBetween` memoised for the duration of one `cartanMatrix`
    call (idealSpanningSet asked the same vertex pairs ~15 times per entry);
  * here: `invariants.integerCartanMatrix` memoised on the exact presentation (sorted nodes, arrows with keys, relations
    with coefficients), so the guard's Cartan is reused by the visitor's SNF and by revisits; the visitor's SNF is taken on
    the walked node A, not on dual(A) (C + C^T is transpose-invariant, and Cartan(dual A) = Cartan(A)^T).

modes (repository root; ball pickles to $H032OUT, default /tmp/toolsmith147; JSON lines appended to LOG below):
  plan D [CAP]          ($T10TAIL=1,1,20 restricts to one SNF class) predicted secs per ball at depth D from round 141's depth-(D-1), -(D-2) records x measured speed factor;
                        shards packed (longest first) so that each is <= CAP predicted seconds (default 420)
  shard D K [CAP]       run the balls of shard K of `plan D CAP` (existing pickles skipped: a killed shard resumes)
  ball NAME SIDE D on|off [N]   one ball (N = 12 default)
  regress D [K M]       re-run round 141's depth-D balls (slice M of K) and compare nodes/cross/lnaHits/refusals to its jsonl
  comp D                components (iso rule) from the depth-D pickles, n = 12, flag on (round 141's comp)
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/147/toolsmith_t10d12.py plan 6
"""
import sys, os, json, time, copy, pickle, collections
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/141')
os.environ.setdefault('H032OUT', '/tmp/toolsmith147')
import experimentalist_h032 as e141
from quivermutation import search, mutation, pathAlgebra, fingerprint, invariants, procedure
from quivermutation import nakayama as nk

OUT = e141.OUT
LOG = 'workshop/rounds/147/toolsmith_t10d12_balls.jsonl'
OLD = 'workshop/rounds/141/experimentalist_balls12.jsonl'
SPEED = 0.43   # measured (round 147 regress 4: 883 s vs 2054 s) new/old secs ratio, depth-4 n = 12 balls, 3 jobs on 4 cores; used by `plan` only

_cartan = invariants.integerCartanMatrix
_memo = {}; _stats = collections.Counter()
def presKey(A):
    q = A.quiver; rels = procedure.relationsFrom(A)
    return (tuple(sorted(q.nodes)), tuple(sorted(q.edges(keys=True))),
            tuple(sorted(tuple(sorted(r.items())) for r in rels)))
def cartanMemo(A):
    k = presKey(A)
    if k in _memo: _stats['hit'] += 1; return [row[:] for row in _memo[k]]
    _stats['miss'] += 1; C = _cartan(A); _memo[k] = [row[:] for row in C]; return C
invariants.integerCartanMatrix = cartanMemo   # coxeterKey looks it up in the module, so the guard uses the memo too

def ball(n, name, side, D, flag, snf0=None, log=True):
    os.makedirs(OUT, exist_ok=True); _memo.clear(); _stats.clear()
    L = nk.LinearNakayamaAlgebra.fromClassName(name)
    s = pathAlgebra.dualPathAlgebra(L) if side == 'dual' else L
    snf0 = snf0 or e141.snfOf(L)
    keys = {}; lnas = set(); none = [0]; refusals = []; visits = [0]
    tilt = mutation.isTiltingAtVertex
    def spy(a, v):
        t = tilt(a, v)
        if not t:   # record the refused step: key kept? SNF of the would-be child is not computed here (gate order)
            refusals.append(v)
        return t
    def visit(A, path):
        visits[0] += 1
        B = pathAlgebra.dualPathAlgebra(A) if side == 'dual' else A
        k = fingerprint.canonicalKey(B)
        if k is None: none[0] += 1; return
        if k in keys: return
        nm = e141.lnaName(B); keys[k] = (e141.snfOf(A) == snf0, len(path))   # SNF(C + C^T) of A = of dual(A)
        if nm: lnas.add(nm)
    mutation.isTiltingAtVertex = spy; t0 = time.time()
    try:
        search.mutationSearchDepthFirst(copy.deepcopy(s), D, printOutput=False, visitor=visit, visited=fingerprint.Visited(),
                                        refuseNonTilting=(flag == 'on'))
    finally: mutation.isTiltingAtVertex = tilt
    secs = round(time.time() - t0, 1)
    pickle.dump(dict(keys=keys, lnas=lnas), open(e141.fpath(n, name, side, D, flag), 'wb'))
    rec = dict(n=n, name=name, side=side, D=D, flag=flag, nodes=len(keys), cross=sum(1 for c, _ in keys.values() if not c),
               noKey=none[0], visits=visits[0], lnaHits=sorted(lnas - {name}), nonTiltingCalls=len(refusals), secs=secs,
               cartanHits=_stats['hit'], cartanMiss=_stats['miss'], md5=e141.MD5)
    print(json.dumps(rec), flush=True)
    if log:
        with open(LOG, 'a') as f: f.write(json.dumps(rec) + '\n')
    return rec

def old():
    R = [json.loads(l) for l in open(OLD)]
    return {(r['name'], r['side'], r['D']): r for r in R}

def plan(D, cap=420, quiet=False):
    O = old(); G = e141.group(12); est = {}
    if os.environ.get('T10TAIL'):   # e.g. T10TAIL=1,1,20: only that SNF class
        G = {k: v for k, v in G.items() if ','.join(map(str, v[-3:])) == os.environ['T10TAIL']}
    N = {(r['name'], r['side'], r['D']): r for r in map(json.loads, open(LOG)) if r['flag'] == 'on' and r['n'] == 12} \
        if os.path.exists(LOG) else {}
    def secs(nm, side, d):   # in new-code seconds: this round's record if there is one, else round 141's x SPEED
        return N[(nm, side, d)]['secs'] if (nm, side, d) in N else SPEED * O[(nm, side, d)]['secs']
    for nm in sorted(G):
        for side in ('root', 'dual'):
            a, b = secs(nm, side, D - 1), secs(nm, side, D - 2)
            est[(nm, side)] = a * (a / b)   # per-ball growth ratio of the last level
    order = sorted(est, key=lambda x: -est[x]); shards = []
    for x in order:   # first fit decreasing into bins of `cap` predicted seconds
        for sh in shards:
            if sum(est[y] for y in sh) + est[x] <= cap: sh.append(x); break
        else: shards.append([x])
    if not quiet:
        tot = sum(est.values())
        print('n = 12 group of 47, %d balls at depth %d (flag on); predicted %.0f CPU-s (old code %.0f), max ball %.0f s; '
              '%d shards of <= %d s predicted' % (len(est), D, tot, tot / SPEED, max(est.values()), len(shards), cap))
        for i, sh in enumerate(shards):
            print('  shard %2d  %4.0f s  %s' % (i, sum(est[y] for y in sh), ' '.join('%s:%s' % y for y in sh)))
    return shards, G

def shard(D, K, cap=420):
    shards, G = plan(D, cap, quiet=True)
    for nm, side in shards[K]:
        if not os.path.exists(e141.fpath(12, nm, side, D, 'on')): ball(12, nm, side, D, 'on', G[nm])

def regress(D, K=1, M=0):
    O = old(); G = e141.group(12); bad = 0; n = 0
    for j, nm in enumerate(sorted(G)):
        if j % K != M: continue
        for side in ('root', 'dual'):
            r = ball(12, nm, side, D, 'on', G[nm], log=False); o = O[(nm, side, D)]; n += 1
            diff = [f for f in ('nodes', 'cross', 'noKey', 'visits', 'lnaHits', 'nonTiltingCalls') if r[f] != o[f]]
            if diff: bad += 1; print('DIFF', nm, side, diff, flush=True)
            print('REG %s %s old %.1f new %.1f' % (nm, side, o['secs'], r['secs']), flush=True)
    print('regress D=%d slice %d/%d: %d balls, %d differ' % (D, M, K, n, bad))

def refusing(D):
    """(name, side, on-secs) of the n = 12 depth-D flag-on balls in LOG where the refusal fired, longest first.
    (n = 12 filter added after review: the n = 11 control record made onoff report offMissing 1 and would enter offshard.)"""
    R = [json.loads(l) for l in open(LOG)]
    return sorted({(r['name'], r['side']): r['secs'] for r in R if r['n'] == 12 and r['D'] == D and r['flag'] == 'on'
                   and r['nonTiltingCalls']}.items(), key=lambda x: -x[1])

def offshard(D, K, cap=420):
    """the same balls with the flag OFF, packed into shards of <= cap seconds (by their on-time); skip existing pickles."""
    shards = []
    for x, s in refusing(D):
        for sh in shards:
            if sum(t for _, t in sh) + s <= cap: sh.append((x, s)); break
        else: shards.append([(x, s)])
    print('%d refusing balls, %d off-shards' % (sum(map(len, shards)), len(shards)), flush=True)
    if K < len(shards):
        G = e141.group(12)
        for (nm, side), _ in shards[K]:
            if not os.path.exists(e141.fpath(12, nm, side, D, 'off')): ball(12, nm, side, D, 'off', G[nm])

def onoff(D):
    """for every refusing ball with both pickles: nodes only in the off ball (L = what the refusal removes), how many of them
    change SNF(C + C^T) (cross), and whether the on and off LNA hits differ."""
    tot = collections.Counter()
    for (nm, side), _ in refusing(D):
        pf, pn = e141.fpath(12, nm, side, D, 'off'), e141.fpath(12, nm, side, D, 'on')
        if not os.path.exists(pf): tot['offMissing'] += 1; continue
        f, o = pickle.load(open(pf, 'rb')), pickle.load(open(pn, 'rb'))
        extra = set(f['keys']) - set(o['keys']); lost = set(o['keys']) - set(f['keys'])
        cross = sum(1 for k in extra if not f['keys'][k][0])
        tot['balls'] += 1; tot['extra'] += len(extra); tot['extraCross'] += cross; tot['onOnly'] += len(lost)
        tot['lnaDiff'] += (f['lnas'] != o['lnas'])
        if extra or lost or f['lnas'] != o['lnas']:
            print(nm, side, 'extra', len(extra), 'cross', cross, 'onOnly', len(lost), 'lnas off-on', sorted(f['lnas'] - o['lnas']))
    print(json.dumps(dict(D=D, **tot)))

def whyjoin(D):
    """the isomorphic (not labelled-equal) meetings between labelled components at depth D: the two LNAs, sides, the depth of
    the meeting node in each ball, and an independent re-check that the two presentations are isomorphic (keyGraph with
    coefficients, networkx VF2 with node and edge labels)."""
    import networkx as nx
    from networkx.algorithms.isomorphism import categorical_node_match, categorical_edge_match
    G = e141.group(12); names = sorted(G); par = {x: x for x in names}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    owner = {}; where = {}
    for nm in names:
        for side in ('root', 'dual'):
            b = pickle.load(open(e141.fpath(12, nm, side, D, 'on'), 'rb'))
            for o in b['lnas']:
                if o in par: par[f(o)] = f(nm)
            for k, (_, d) in b['keys'].items():
                where.setdefault(k, (nm, side, d))
                if k in owner: par[f(owner[k])] = f(nm)
                else: owner[k] = nm
    byHash = collections.defaultdict(list)
    for k, nm in owner.items():
        byHash[nx.weisfeiler_lehman_graph_hash(e141.keyGraph(k, True), node_attr='t', edge_attr='t', iterations=4)].append(k)
    nm_, em_ = categorical_node_match('t', None), categorical_edge_match('t', None); n = 0
    for v in byHash.values():
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                a, b = where[v[i]], where[v[j]]
                if f(a[0]) == f(b[0]): continue
                if nx.is_isomorphic(e141.keyGraph(v[i], True), e141.keyGraph(v[j], True), node_match=nm_, edge_match=em_):
                    n += 1; print('isoMeet', G[a[0]][-3:], a, b, 'arrows', sum(m for *_, m in v[i][0]), 'rels', len(v[i][1]))
                    par[f(a[0])] = f(b[0])
    print('isoMeets joining labelled components: %d' % n)

def _relabel(k, s):
    edges, rels = k
    return (tuple(sorted((s(a), s(b), m) for a, b, m in edges)),
            tuple(sorted(tuple(sorted((tuple((s(a), s(b), i) for a, b, i in path), c) for path, c in rel)) for rel in rels)))
def plant(D):
    """planted joins in copies of the depth-D pickles (round 141's relabelling plant, at n = 12): a node of SRC's root ball,
    vertices renamed v -> 13 - v (labelled key new), added to 0040033030's root ball; then comp (iso rule).
      x: SRC 3003304000 (tail 1,1,12) into 0040033030 (1,1,20) -- expect crossJoins >= 1
      y: SRC 3033040000 into 0040033030 (both 1,1,20, different components) -- expect 1,1,20 components 3 -> 2, crossJoins 0"""
    import glob, shutil
    base = OUT
    for tag, src in (('x', '3003304000'), ('y', '3033040000')):
        d = os.path.join(base, 'plant_' + tag); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        for g in glob.glob(os.path.join(base, 'n12_*_d%d_on.pkl' % D)): shutil.copy(g, d)
        e141.OUT = d
        S = pickle.load(open(e141.fpath(12, src, 'root', D, 'on'), 'rb'))
        k = sorted(S['keys'], key=repr)[len(S['keys']) // 2]; k2 = _relabel(k, lambda v: 13 - v)
        fdst = e141.fpath(12, '0040033030', 'root', D, 'on'); B = pickle.load(open(fdst, 'rb'))
        assert k2 != k and all(k2 not in pickle.load(open(g, 'rb'))['keys'] for g in glob.glob(d + '/*.pkl'))
        B['keys'][k2] = (tag == 'y', D); pickle.dump(B, open(fdst, 'wb'))
        print('plant (%s) %s -> 0040033030:' % (tag, src), flush=True); e141.comp(12, D, 'on', True)
    e141.OUT = base

def keyAlgebra(k):
    """(MultiDiGraph, relations) from a canonical key (edges (a, b, multiplicity); relation terms name arrows by edge key)."""
    import networkx as nx
    edges, rels = k; q = nx.MultiDiGraph(); named = collections.defaultdict(set)
    for rel in rels:
        for path, c in rel:
            for (a, b, i) in path: named[(a, b)].add(i)
    for (a, b, m) in edges:
        q.add_node(a); q.add_node(b); ids = sorted(named[(a, b)], key=repr)
        for i in ids + [('pad', j) for j in range(m - len(ids))]: q.add_edge(a, b, key=i)
    return q, [dict(rel) for rel in rels]

def crossinfo(D):
    """the cross-SNF nodes of the depth-D flag-OFF balls: depth reached, acyclic?, SNF(C + C^T) tail, Coxeter key = root's?"""
    import networkx as nx
    from quivermutation import arrowPaths as ap
    for (nm, side), _ in refusing(D):
        pf = e141.fpath(12, nm, side, D, 'off')
        if not os.path.exists(pf): continue
        f = pickle.load(open(pf, 'rb'))
        L = nk.LinearNakayamaAlgebra.fromClassName(nm); k0 = invariants.coxeterKey(L); s0 = e141.snfOf(L)
        for k, (inc, d) in f['keys'].items():
            if inc: continue
            q, rels = keyAlgebra(k); C = ap.cartanMatrix(q, rels, exact=True)
            import sympy as sp
            from sympy.matrices.normalforms import smith_normal_form
            S = smith_normal_form(sp.Matrix([[C[i][j] + C[j][i] for j in range(len(C))] for i in range(len(C))]), domain=sp.ZZ)
            snf = tuple(sorted(abs(int(S[i, i])) for i in range(len(C))))
            print(nm, side, 'depth', d, 'acyclic', nx.is_directed_acyclic_graph(q), 'arrows', q.number_of_edges(),
                  'rels', len(rels), 'monomial', ap.isMonomial(rels), 'snf tail', snf[-3:], 'root tail', s0[-3:],
                  'key kept', invariants.coxeterCoefficients(C) == k0)

if __name__ == '__main__':
    A = sys.argv[1:]
    if A[0] == 'plan': plan(int(A[1]), int(A[2]) if len(A) > 2 else 420)
    elif A[0] == 'shard': shard(int(A[1]), int(A[2]), int(A[3]) if len(A) > 3 else 420)
    elif A[0] == 'ball': ball(int(A[5]) if len(A) > 5 else 12, A[1], A[2], int(A[3]), A[4], log=True)
    elif A[0] == 'regress': regress(int(A[1]), *(int(x) for x in A[2:4]))
    elif A[0] == 'comp': e141.comp(12, int(A[1]), 'on', '--labelled' not in A, [x for x in A[2:] if ':' in x])
    elif A[0] == 'offshard': offshard(int(A[1]), int(A[2]), int(A[3]) if len(A) > 3 else 420)
    elif A[0] == 'onoff': onoff(int(A[1]))
    elif A[0] == 'whyjoin': whyjoin(int(A[1]))
    elif A[0] == 'plant': plant(int(A[1]))
    elif A[0] == 'crossinfo': crossinfo(int(A[1]))
