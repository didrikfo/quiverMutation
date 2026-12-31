"""Round 169 (skeptic, answer to referee): LNAs near the children of the crossing plants, by MIXED F/R walks of J = 0 steps.

  skeptic_mixed.py bfs I [SECS [DEPTH]]  breadth-first from the child of the I-th crossing plant (order of skeptic_list12.py, from 0), child in its
      TRUE orientation (stored parents are opposite for an R step), nodes up to `canonicalKey`, both F and R at every node, J != 0 refused by
      `isTiltingAtVertex`.  Every LNA found is replayed with own `jdim` = 0 and battery unchanged at each step.
  skeptic_mixed.py pure [DEPTH]  what skeptic_list12.py's column searched (F-only from child and from its opposite), names in the true orientation.
  skeptic_mixed.py bat  own key and battery on the stored plants: det(C + kC^T) = chi(k), chi = own key; and the sign ambiguity.
"""
import sys, json, glob, time
sys.path.insert(0, 'workshop/rounds/169'); from skeptic_plant12 import *
import theorist_jsilt as TJ
from quivermutation import fingerprint
N = 12
def name(L):
    r = {}
    for p in search._renumberedLine(L).rels: r[p[0][0]] = p[0][-1] - p[0][0]
    return ''.join(str(r.get(i, 0)) for i in range(1, N - 1))
def isline(A):
    Q = A.quiver; return Q.number_of_edges() == N - 1 and all(Q.in_degree(v) < 2 and Q.out_degree(v) < 2 for v in Q)
def crossings():
    R = []
    for f in sorted(glob.glob(HERE + 'skeptic_census_12_*.jsonl')):
        R += [r for r in map(json.loads, list(open(f))[1:]) if r['cross']]
    return R
def truechild(r):
    X = child(TJ.deser(r['parent']), r['v']); return X if r['path'][-1][0] == 'F' else op(X)
def step(A, s, own=False):
    X = A if s[0] == 'F' else op(A); v = int(s[1:])
    if own: assert mutation.mutationIsPossibleAtVertex(X, v) and Alg(X).jdim(v) == 0
    B = child(X, v); return B if s[0] == 'F' or B is None else op(B)
def replay(A, path):
    b = bat(Alg(A).cart())
    for s in path:
        A = step(A, s, True); assert bat(Alg(A).cart()) == b
    return name(A)
def bfs(i, secs, D):
    r = crossings()[i]; A = truechild(r); t0 = time.time(); seenk = {repr(fingerprint.canonicalKey(A))}; lay = [((), A)]; got = {}; exp = 0; stop = False
    print(i, r['lna'], ' '.join(r['path']), 'J', r['J'], r['s0'], '->', r['s1'], flush=True)
    for d in range(1, D + 1):
        new = []
        for p, B in lay:
            if time.time() - t0 > secs: stop = True; break
            exp += 1
            for side, X in (('F', B), ('R', op(B))):
                for v in sorted(X.quiver.nodes):
                    if not X.quiver.out_degree(v) or not mutation.mutationIsPossibleAtVertex(X, v) or not mutation.isTiltingAtVertex(X, v): continue
                    c = child(X, v)
                    if c is None: continue
                    c = c if side == 'F' else op(c); k = repr(fingerprint.canonicalKey(c))
                    if k in seenk: continue
                    seenk.add(k); q = p + (side + str(v),); new.append((q, c))
                    if isline(c):
                        n = name(c)
                        if n not in got:
                            assert replay(A, q) == n; got[n] = q
                            print('   LNA', n, ' '.join(q), 'tail', snf_t(Alg(c).cart()), '%.0f s' % (time.time() - t0), flush=True)
        print('  depth', d, 'PARTIAL' if stop else 'complete', 'types', len(seenk), 'expanded', exp, 'LNAs', len(got), '%.0f s' % (time.time() - t0), flush=True)
        if stop or not new: break
        lay = new
def pure(D):
    done = set()
    for i, r in enumerate(crossings()):
        A = truechild(r); out = {}
        for side, X in (('F', A), ('R', op(A))):
            got = []
            with contextlib.redirect_stdout(io.StringIO()):
                search.mutationSearchDepthFirst(copy.deepcopy(X), D, printOutput=False, collected=got, visited=fingerprint.Visited(), refuseNonTilting=True)
            out[side] = sorted({name(g[0] if side == 'F' else op(g[0])) for g in got})
        print(i, r['lna'], 'last step', r['path'][-1], r['s0'][1], '->', r['s1'][1], 'pure F:', out['F'], 'pure R:', out['R'], flush=True)
def batt():
    n = 0
    for f in sorted(glob.glob(HERE + 'skeptic_census_12_*.jsonl')):
        for r in map(json.loads, list(open(f))[1:]):
            for A in (TJ.deser(r['parent']), child(TJ.deser(r['parent']), r['v'])):
                C = Alg(A).cart(); c = key(C); assert c == c[::-1]
                for k, s in zip(KS, bat(C)):
                    d = 1
                    for x in s: d *= x
                    assert d == abs(sum(a * k ** (N - j) for j, a in enumerate(c))); n += 1
    print('prod of SNF(C + kC^T) = |chi(k)|, chi self-reciprocal:', n, 'checks')
if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'bfs': bfs(int(a[1]), float(a[2]) if len(a) > 2 else 480, int(a[3]) if len(a) > 3 else 9)
    elif a[0] == 'pure': pure(int(a[1]) if len(a) > 1 else 4)
    elif a[0] == 'bat': batt()
