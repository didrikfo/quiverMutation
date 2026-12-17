"""Round 157 (toolsmith), T5 / H-023 (T10 link): E-392's depth-4 steps re-run with the J condition beside the certificate.

At every gate-admitted F step (A, k) of E-392's walk (same roots, same walk, same dedup as
155/experimentalist_d4cert.py, imported unchanged) this records
  cert   toolsmith_lemmah.certify (round 154, unchanged): library child ~= End(T), label-preserving (Step 4)
  J, S   Fosse's hypothesis Hom(P_k*[1], Lambda) = J (+) S_k, own engine (149/toolsmith_si.fosse, unchanged) (Step 3)
  lib    mutation.isTiltingAtVertex (library code, independent of the own engine; E-351: = [J = 0] on acyclic legal)
and the combined verdict  FULL = cert YES and J = 0 and S = 0  (tilting complex T with End(T) = the library child).
A J != 0 step (or an own/library disagreement) is printed in full.

  controls  E-357's 16 steps (n = 11; b6 F7 and a6 F8 have J = 1, truth: not tilting, SNF changes) and E-080 (J != 0):
            FULL must be NO there and YES at the 14 J = 0 steps.
  hits      E-390's 12 depth-4 'other' hit children.
  ball N NR SEED LO HI [--depth D] [--plan]   as experimentalist_d4cert.py ball (no plants).
  exits     n = 12 control: E-379's 4 recorded flag-off exit walks (7 F steps; step 7 has J = 1).
  n12 D LO HI [--tail T] [--plan]   key-kept steps of the library search (key guard on, refuseNonTilting off) from the
            94 balls (47 LNAs of the n = 12 key group x root/dual), depth D, balls LO..HI-1 (--tail 20: 14-class only).
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py controls
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py ball 10 400 155 0 50
"""
import sys, time, random, collections, warnings
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/155'); sys.path.insert(0, 'workshop/rounds/154')
sys.path.insert(0, 'workshop/rounds/153'); sys.path.insert(0, 'workshop/rounds/149')
warnings.simplefilter('ignore')
import networkx as nx
import toolsmith_lemmah as TL                     # certify, nolib (round 154, unchanged)
import toolsmith_si as SI                         # fosse (round 149, unchanged)
import experimentalist_d4cert as X4               # HITS, root (round 155, unchanged)
import experimentalist_bprime as BP
from experimentalist_bprime import E
from quivermutation import procedure as pr, mutation, nakayama as nk

def judge(A, k, out, label, d='-', kind=None, ch=None, show=False):
    Q, rels = A.quiver, pr.relationsFrom(A)
    if ch is None: ch = TL.J.child_of(A, k)
    if ch is None: out[(d, 'child illegal (child_of None)')] += 1; return None
    t0 = time.time(); r = TL.certify(Q, rels, k, ch.quiver, pr.relationsFrom(ch)); t1 = time.time()
    f = SI.fosse(A, k); lib = mutation.isTiltingAtVertex(A, k); t2 = time.time()
    out['time cert'] += t1 - t0; out['time J'] += t2 - t1
    if kind is None:
        acyc = nx.is_directed_acyclic_graph(ch.quiver)
        kind = 'acyclic' if acyc else 'cyclic child'
        if acyc and BP.is_other(*E.child_data(ch)): kind = 'other'
    full = 'YES' if (r['verdict'] == 'YES' and f['J'] == 0 and f['S'] == 0) else 'NO'
    out[(d, kind, 'cert ' + r['verdict'], 'J=0' if f['J'] == 0 else 'J!=0', 'S=0' if f['S'] == 0 else 'S!=0',
         'lib tilting %s' % lib, 'FULL ' + full)] += 1
    odd = f['J'] != 0 or f['S'] != 0 or lib != (f['J'] == 0) or r['verdict'] != 'YES'
    if show or odd:
        print('  %s %s F%d: cert %s (%s) J %d S %d isTilting %s -> FULL %s' % (
            label, d, k, r['verdict'], r.get('why', ''), f['J'], f['S'], lib, full), flush=True)
    return ch

def controls():
    import toolsmith_endt357 as R143
    out = collections.Counter(); t0 = time.time()
    for w in ('b', 'a'):
        for d, mv, A, k, ch in R143.steps(w): judge(A, k, out, 'E-357 %s%d %s' % (w, d, mv), 'ctl', 'E-357', show=True)
    import toolsmith_homj0 as H
    sq = [(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)]; C80 = H.TH.build(sq, [{(0, 2, 4): 1, (1, 3, 4): -1}])
    print('E-080 gate @4:', mutation.mutationIsPossibleAtVertex(C80, 4))
    judge(C80, 4, out, 'E-080', 'ctl', 'E-080', show=True)
    TL.report(out, t0)

def hits():
    out = collections.Counter(); t0 = time.time()
    for name, mvs in X4.HITS:
        A = X4.root(name); mv = [int(x) for x in mvs.split('F')[1:]]
        for k in mv[:-1]: A = TL.J.child_of(A, k)
        judge(A, mv[-1], out, '%s %s' % (name, mvs), 'd4', 'E-390 hit', show=True)
    TL.report(out, t0)

def ball(n, nr, seed, lo, hi, depth, plan):
    """E-392's walk, copied from experimentalist_d4cert.ball (same roots, dedup, order), with judge() at each step."""
    L = nk.LinearNakayamaAlgebra.allOfLength(n)
    excl = set(random.Random(154).sample(range(len(L)), {10: 25, 11: 15}.get(n, 0)))
    rng = random.Random(seed); idx = [i for i in sorted(rng.sample(range(len(L)), nr + len(excl))) if i not in excl][:nr]
    roots = idx[lo:hi]
    print('n = %d, %d LNAs total, sample %d (seed %d), roots %d..%d: %s' % (n, len(L), nr, seed, lo, hi, roots), flush=True)
    out = collections.Counter(); t0 = time.time()
    def key_of(A):
        return (tuple(sorted(A.quiver.nodes)), tuple(sorted(A.quiver.edges(keys=True))),
                tuple(sorted(tuple(sorted(dict(r).items())) for r in pr.relationsFrom(A))))
    for li in roots:
        seenA = {}; seenStep = set()
        def go(A, d, tg):
            kA = key_of(A)
            if seenA.get(kA, 99) <= d: return
            seenA[kA] = d
            for k in sorted(A.quiver.nodes):
                if not mutation.mutationIsPossibleAtVertex(A, k): continue
                out[('steps (walk)', 'd%d' % d)] += 1
                if plan and d == depth: continue
                ch = TL.J.child_of(A, k)
                if (kA, k) not in seenStep and not plan:
                    seenStep.add((kA, k))
                    judge(A, k, out, 'LNA%d %s' % (li, tg), 'd%d' % d, ch=ch) if ch is not None else \
                        out.__setitem__(('d%d' % d, 'child illegal'), out[('d%d' % d, 'child illegal')] + 1)
                if ch is not None and nx.is_directed_acyclic_graph(ch.quiver) and d < depth: go(ch, d + 1, tg + 'F%d' % k)
        go(L[li], 1, '')
    TL.report(out, t0)

def exits():
    """n = 12 positive control: E-379's 4 recorded flag-off walks out of 3040500030 / 3050040030 (7 F steps each,
    149/toolsmith_exit_paths.jsonl); truth: steps 1-6 J = 0, step 7 J = 1 (SNF (1,1,20) -> (1,1,12))."""
    import json
    sys.path.insert(0, 'workshop/rounds/141'); import experimentalist_h032 as e141
    from quivermutation import pathAlgebra
    out = collections.Counter(); t0 = time.time()
    for line in open('workshop/rounds/149/toolsmith_exit_paths.jsonl'):
        r = json.loads(line); X = nk.LinearNakayamaAlgebra.fromClassName(r['name'])
        if r['side'] == 'dual': X = pathAlgebra.dualPathAlgebra(X)
        for d, st in enumerate(r['path'], 1):
            k = int(st[1:]); ch = TL.J.child_of(X, k)
            judge(X, k, out, '%s %s %s' % (r['name'], r['side'], ' '.join(r['path'][:d])), 'd%d' % d, 'exit walk', ch=ch,
                  show=(d == len(r['path'])))
            if d == len(r['path']): print('     SNF tail %s -> %s' % (e141.snfOf(X)[-3:], e141.snfOf(ch)[-3:]), flush=True)
            X = ch
    TL.report(out, t0)

def n12(D, lo, hi, plan=False, tail=None):
    """key-kept steps at n = 12: the library search (Coxeter-key guard on, `refuseNonTilting` OFF = default, visited
    dedup, as E-376's flag-off balls) from the 47 LNAs of the n = 12 key group (E-314), root and dual side (94 balls,
    sorted by (name, side); balls LO..HI-1).  Every step the walk takes into a node it shows the visitor is judged once
    per ball: parent = the node the visitor saw at path[:-1], child = child_of(parent, k), checked to have the same
    arrows and relations as the node the search reached."""
    import copy, os
    sys.path.insert(0, 'workshop/rounds/141')
    os.environ.setdefault('H032OUT', '/tmp/toolsmith157')
    import experimentalist_h032 as e141
    from quivermutation import search, pathAlgebra, fingerprint
    G = e141.group(12)
    balls = [(nm, sd) for nm in sorted(G) for sd in ('root', 'dual') if tail is None or G[nm][-1] == tail][lo:hi]
    out = collections.Counter(); t0 = time.time()
    def pres(A): return (sorted(A.quiver.edges(keys=True)), sorted(tuple(sorted(dict(r).items())) for r in pr.relationsFrom(A)))
    for nm, sd in balls:
        L = nk.LinearNakayamaAlgebra.fromClassName(nm); s = pathAlgebra.dualPathAlgebra(L) if sd == 'dual' else L
        snf0 = e141.snfOf(L); at = {}; seen = set(); t1 = time.time(); nst = [0]
        def visit(A, path):
            p = tuple(path); A = copy.deepcopy(A); at[p] = A
            if not p: return
            par = at[p[:-1]]; k = p[-1]
            kp = (repr(pres(par)), k)
            if kp in seen: return
            seen.add(kp); nst[0] += 1; d = 'd%d' % len(p)
            out[('steps (walk)', d)] += 1
            if plan: return
            ch = TL.J.child_of(par, k)
            if ch is None or pres(ch) != pres(A): out[(d, 'child differs from search node')] += 1; print('  DIFF', nm, sd, p, flush=True); return
            judge(par, k, out, '%s %s %s' % (nm, sd, ''.join('F%d' % v for v in p[:-1])), d, ch=ch)
            if e141.snfOf(A) != snf0: out[(d, 'SNF(C+C^T) changed')] += 1; print('  SNF change', nm, sd, p, flush=True)
        search.mutationSearchDepthFirst(copy.deepcopy(s), D, printOutput=False, visitor=visit, visited=fingerprint.Visited())
        print('%s %s: %d distinct steps, %.0f s' % (nm, sd, nst[0], time.time() - t1), flush=True)
    TL.report(out, t0)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'controls': controls()
    elif a[0] == 'hits': hits()
    elif a[0] == 'exits': exits()
    elif a[0] == 'n12': n12(int(a[1]), int(a[2]), int(a[3]), '--plan' in a, int(a[a.index('--tail') + 1]) if '--tail' in a else None)
    elif a[0] == 'ball':
        pos = [x for i, x in enumerate(a[1:]) if not x.startswith('--') and (i == 0 or not a[i].startswith('--'))]
        opt = lambda nm, df: int(a[a.index(nm) + 1]) if nm in a else df
        ball(int(pos[0]), int(pos[1]), int(pos[2]), int(pos[3]), int(pos[4]), opt('--depth', 4), '--plan' in a)
