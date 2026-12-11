"""Experimentalist, round 151 (T5 / H-023): depth-3 F ball out of every LNA of length n, every gate-admitted step with an
acyclic legal child checked by the round-149 skeptic's per-link tests (rounds/149/skeptic_ball2.py, imported unchanged):
own J vs library, SNF(C + C^T) and Coxeter polynomial of parent and child, child ~ End(T)^op on the Own engine
(iso_checked: Cartan, irr, Groebner, associativity), and the rigidity class `rig()` of the child (schurian H_2, single
diamond with its number of free classes, or 'other').
New against skeptic_ball2: depth 3; literal dedup (a labelled algebra already expanded in this shard is not expanded
again; a (parent, k) step already checked is not checked again); in-ball planted wrong ideals (round-143 KILL / IDENT /
DROP family, same quiver and same Cartan matrix, `R143.plants`) on a seeded sample of the J = 0 steps, scored against
the factorisation profile (profile differs => truth NO for a label-preserving iso); fixed controls (--controls).
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py controls
  timeout 10m .venv/bin/python -W ignore workshop/rounds/151/experimentalist_ball3.py N [lo hi] [--plan] [--depth D]
          [--check-from d] [--plant-every K] [--verdict]
  --check-from d : run the per-link checks only on steps at depth >= d (default 1); shallower steps are walked only.
  --plant-every K: plants on every K-th J = 0 checked step (default 25; 0 = none), at most 2 plants per step.
  --verdict      : tally plants by the full iso_checked verdict (which stage said NO), not just NO / ISO (round-151 review item 4).
"""
import sys, time, collections, warnings, random
sys.path.insert(0, 'workshop/rounds/145'); sys.path.insert(0, 'workshop/rounds/149'); sys.path.insert(0, '.')
warnings.simplefilter('ignore')
import networkx as nx
import skeptic_ball2 as B
import toolsmith_ownendt as T
from toolsmith_ownendt import E, H, J, R143, OwnEndT, own_cartan, iso_checked
from quivermutation import nakayama as nk, mutation, procedure

def key_of(A):
    nodes = sorted(A.quiver.nodes); arrows = [(x, y, kk) for x, y, kk in A.quiver.edges(keys=True)]
    rels = [dict(r) for r in procedure.relationsFrom(A)]
    return (tuple(nodes), tuple(sorted(arrows)), tuple(sorted(tuple(sorted(r.items())) for r in rels)))

PLANT_EVERY = 25; NCHK = [0]; FULLV = [False]   # --verdict: tally the plants by iso_checked's stage (NO:cartan / irr / groebner ...)

def check(A, k, tag, out):
    """the skeptic's step() logic, plus plants; returns the child or None."""
    ch = J.child_of(A, k)
    if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): out['skip(illegal or cyclic child)'] += 1; return None
    Jo = H.own_verdict(A, k)['own_Hm1']; lib = mutation.isTiltingAtVertex(A, k)
    nodes, arrows, rels = E.child_data(ch)
    ip = B.invariants(own_cartan(A), nodes); ic = B.invariants(own_cartan(ch), nodes)
    row = dict(J=Jo, lib=lib, inv='same' if ip == ic else 'DIFF(cox %s snf %s)' % (ip[0] == ic[0], ip[1] == ic[1]))
    flag = (Jo == 0) != lib or Jo != 0 or row['inv'] != 'same'
    if Jo == 0:
        with T.nolib(): Eo = OwnEndT(A, k).table().rad()
        row['iso'] = iso_checked(Eo, nodes, arrows, rels, 60); row['rig'] = B.rig(nodes, arrows, rels)
        flag = flag or row['iso'] != 'ISO' or 'NONRIGID' in row['rig']
        out[('rig', row['rig'].replace(' NONRIGID?', ''))] += 1
        NCHK[0] += 1
        if PLANT_EVERY and NCHK[0] % PLANT_EVERY == 0:
            PE = R143.profile_E(Eo)
            for kind, R2 in R143.plants(nodes, arrows, rels, cap=2):
                pr = 'profNO' if R143.profile_alg(nodes, arrows, R2) != PE else 'profEQ'
                with T.nolib(): v = iso_checked(Eo, nodes, arrows, R2, 60)
                out[('plant', kind.split('+')[0], pr, v.split('(')[0] if FULLV[0] else v.split(':')[0])] += 1
                if pr == 'profNO' and v == 'ISO': print('PLANT-MISS', tag, kind, flush=True)
    out[('J=0' if Jo == 0 else 'J!=0', 'lib %s' % lib, 'inv ' + row['inv'], row.get('iso', '-'))] += 1
    if flag: print('FLAG', tag, row, flush=True)
    return ch

def walk(n, lo, hi, depth, check_from, plan):
    L = nk.LinearNakayamaAlgebra.allOfLength(n); hi = min(hi, len(L))
    out = collections.Counter(); seenA = {}; seenStep = set(); t0 = time.time()
    def go(A, d, tag):           # A is at depth d - 1; expand its steps (depth d)
        kA = key_of(A)
        if seenA.get(kA, 99) <= d: out['dup algebra (not re-expanded)'] += 1; return
        seenA[kA] = d
        for k in sorted(A.quiver.nodes):
            if not mutation.mutationIsPossibleAtVertex(A, k): continue
            out['depth%d steps (walk)' % d] += 1
            if plan and d == depth: continue
            sk = (kA, k)
            if d >= check_from and sk not in seenStep and not plan:
                seenStep.add(sk); out['depth%d steps checked' % d] += 1
                ch = check(A, k, '%s F%d' % (tag, k), out)
            else:
                ch = J.child_of(A, k)
                if ch is not None and not nx.is_directed_acyclic_graph(ch.quiver): ch = None
            if ch is not None and d < depth: go(ch, d + 1, '%s F%d' % (tag, k))
    for idx in range(lo, hi):
        go(L[idx], 1, 'LNA%d' % idx)
    print('n = %d, LNAs %d..%d of %d, depth %d, checks from depth %d, plant every %d, time %.0f s'
          % (n, lo, hi, len(L), depth, check_from, PLANT_EVERY, time.time() - t0))
    for kk, v in sorted(out.items(), key=str): print('  ', v, kk)

def controls():
    out = collections.Counter()
    # C1  E-080: abde = acde, mutate at 4 (J != 0 known)
    sq = [(1, 2), (1, 3), (2, 4), (3, 4), (4, 5)]; C80 = H.TH.build(sq, [{(0, 2, 4): 1, (1, 3, 4): -1}])
    print('C1 E-080 @4: gate', mutation.mutationIsPossibleAtVertex(C80, 4), flush=True)
    check(C80, 4, 'C1 E-080', out)
    # C2  E-357 b6 F7 and a6 F8 (n = 11, J = 1, SNF changes)
    for w, dd in (('b', 6), ('a', 6)):
        for d, mv, A, k, ch in R143.steps(w):
            if d == dd: print('C2 %s%d %s: gate' % (w, d, mv), mutation.mutationIsPossibleAtVertex(A, k), flush=True); check(A, k, 'C2 %s%d' % (w, d), out)
    # C3  a4 F3 child: 2 free classes (E-377 / skeptic r149: two isoclasses with the child's Cartan + profile)
    for d, mv, A, k, ch in R143.steps('a'):
        if d == 4: print('C3 rig(a4 child) =', B.rig(*E.child_data(ch)), '(expect diamond affine free=2 NONRIGID?)', flush=True)
        if d == 5: print('C3b rig(a5 child) =', B.rig(*E.child_data(ch)), '(expect diamond torus free=1)', flush=True)
    # C4  J = 0, S_0 != 0 plant (aba, bab) on 0 <-> 1 (skeptic_si 'hand'): the gate must refuse
    import skeptic_si as SI
    from experimentalist_lemma import Alg, lhs_rhs
    arr = {'a': (0, 1), 'b': (1, 0)}; rels = [{('a', 'b', 'a'): 1}, {('b', 'a', 'b'): 1}]
    A = Alg(2, arr, rels, 4); l, r, S, _ = lhs_rhs(A, 0); Q, R = SI.lib(2, arr, rels, 4, A)
    print('C4 (aba, bab) @0: J =', r - S, 'S =', S, 'gate =', procedure.isMutable(Q, R, 0),
          'gate(allowCycleAbove) =', procedure.isMutable(Q, R, 0, allowCycleAbove=True), '(expect J 0, S 1, gate False)')
    for kk, v in sorted(out.items(), key=str): print('  ', v, kk)

if __name__ == '__main__':
    if sys.argv[1] == 'controls': controls(); sys.exit()
    n = int(sys.argv[1]); a = sys.argv[2:]
    opt = lambda name, dflt: int(a[a.index(name) + 1]) if name in a else dflt
    FULLV[0] = '--verdict' in a
    depth = opt('--depth', 3); cf = opt('--check-from', 1); PLANT_EVERY = opt('--plant-every', 25)
    pos = [x for i, x in enumerate(a) if not x.startswith('--') and (i == 0 or not a[i - 1].startswith('--'))]
    lo, hi = (int(pos[0]), int(pos[1])) if pos else (0, 10 ** 9)
    walk(n, lo, hi, depth, cf, '--plan' in a)
