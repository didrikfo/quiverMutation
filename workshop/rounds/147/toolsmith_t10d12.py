"""Round 147 (toolsmith): T10 / H-032 at n = 12 with `refuseNonTilting` on, depth 6 -- sizing, shards, components.

Same walk, node identity, join rules and ball files as round 141's experimentalist_h032.py (E-361), which this imports
(group census, comp, keyGraph).  Two speed-ups, neither changes a node, a key or a verdict:
  * library (quivermutation/arrowPaths.py, round 147): `allPathsBetween` memoised for the duration of one `cartanMatrix`
    call (idealSpanningSet asked the same vertex pairs ~15 times per entry);
  * here: `invariants.integerCartanMatrix` memoised on the exact presentation (sorted nodes, arrows with keys, relations
    with coefficients), so the guard's Cartan is reused by the visitor's SNF and by revisits; the visitor's SNF is taken on
    the walked node A, not on dual(A) (C + C^T is transpose-invariant, and Cartan(dual A) = Cartan(A)^T).

modes (repository root; ball pickles to $H032OUT, default /tmp/toolsmith147; JSON lines appended to LOG below):
  plan D [CAP]          predicted secs per ball at depth D from round 141's depth-(D-1), -(D-2) records x measured speed factor;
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
SPEED = 0.40   # measured new/old secs ratio, depth-5 n = 12 balls (see submission); used by `plan` only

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
    for nm in sorted(G):
        for side in ('root', 'dual'):
            a, b = O.get((nm, side, D - 1)), O.get((nm, side, D - 2))
            est[(nm, side)] = SPEED * a['secs'] * (a['secs'] / b['secs'])   # per-ball growth ratio of the last level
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

if __name__ == '__main__':
    A = sys.argv[1:]
    if A[0] == 'plan': plan(int(A[1]), int(A[2]) if len(A) > 2 else 420)
    elif A[0] == 'shard': shard(int(A[1]), int(A[2]), int(A[3]) if len(A) > 3 else 420)
    elif A[0] == 'ball': ball(int(A[5]) if len(A) > 5 else 12, A[1], A[2], int(A[3]), A[4], log=True)
    elif A[0] == 'regress': regress(int(A[1]), *(int(x) for x in A[2:4]))
    elif A[0] == 'comp': e141.comp(12, int(A[1]), 'on', True, [x for x in A[2:] if ':' in x])
