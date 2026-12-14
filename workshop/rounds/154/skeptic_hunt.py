"""Skeptic, round 154: hunt for a NATURAL held-out B'-type child (a gate-admitted F step whose library child has a
same-Cartan, same-profile, non-isomorphic degeneration), outside E-387's sample: random LNAs, deeper balls, n >= 10.
Screen per distinct non-schurian acyclic child (no End(T), no iso): skeptic_degen.degenerations (flat limits
in_w(g I)), kept if profile equal and delta = dim Der_E differs (certified non-iso). Also reported: single-diamond
children with >= 2 free line classes (skeptic_lines.analyse; a4's mechanism).
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_hunt.py N NLNA DEPTH SEED [--tries K] [--lna CLASSNAME]
"""
import sys, time, random, collections, warnings
sys.path.insert(0, 'workshop/rounds/154'); sys.path.insert(0, 'workshop/rounds/153')
warnings.simplefilter('ignore')
import networkx as nx
import skeptic_degen as D
from skeptic_degen import XB, SL, E, R143, derE
from quivermutation import nakayama as nk, mutation

def screen(nodes, arrows, rels, tries, rng):
    P0 = R143.profile_alg(nodes, arrows, rels); d0 = None; hits = []; nd = 0
    for how, R2 in D.degenerations(nodes, arrows, rels, tries, rng):
        nd += 1
        if R143.profile_alg(nodes, arrows, R2) != P0: continue
        if d0 is None: d0 = derE(nodes, arrows, rels)
        d = derE(nodes, arrows, R2)
        hits.append((how, d, d0, R2))
    return nd, hits

def main():
    a = sys.argv[1:]; n, nl, depth, seed = map(int, a[:4])
    tries = int(a[a.index('--tries') + 1]) if '--tries' in a else 40
    D.SPARSE[0] = True
    L = nk.LinearNakayamaAlgebra.allOfLength(n); rng = random.Random(seed)
    if '--lna' in a:
        name = a[a.index('--lna') + 1]; roots = [(name, nk.LinearNakayamaAlgebra.fromClassName(name))]
    else:
        idx = sorted(rng.sample(range(len(L)), min(nl, len(L)))); roots = [(i, L[i]) for i in idx]
    t0 = time.time(); seenC = set(); tally = collections.Counter()
    def go(A, d, moves, li, seenA):
        kA = XB.key_of(A)
        if seenA.get(kA, 99) <= d: return
        seenA[kA] = d
        for k in sorted(A.quiver.nodes):
            if not mutation.mutationIsPossibleAtVertex(A, k): continue
            ch = XB.J.child_of(A, k)
            if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): continue
            tally['steps d%d' % d] += 1
            kc = XB.key_of(ch)
            if kc not in seenC:
                seenC.add(kc)
                nodes, arrows, rels = E.child_data(ch)
                Al = SL.Alg(nodes, arrows, rels); mx = max(len(v) for v in Al.P.values())
                if mx >= 2:
                    kind = 'other'
                    if mx == 2:
                        try:
                            info = SL.analyse(nodes, arrows, rels)[6]; free = sum(1 for c in info if not c['marked'])
                            kind = 'diamond free=%d' % free
                        except AssertionError: pass
                    tally['children ' + kind] += 1
                    nd, hits = screen(nodes, arrows, rels, tries, random.Random(hash(kc) % 10 ** 9))
                    tally['degenerations'] += nd; tally['same-profile degenerations'] += len(hits)
                    cert = [h for h in hits if h[1] != h[2]]
                    if kind.startswith('diamond free=') and int(kind.split('=')[1]) >= 2 or cert:
                        print('HIT %s LNA %s moves %s  %s  same-profile degenerations %d, certified non-iso %d  %s'
                              % ('n%d' % n, li, ''.join('F%d' % m for m in moves + [k]), kind, len(hits), len(cert),
                                 [(h[0], h[1], h[2]) for h in cert[:2]]), flush=True)
                        tally['HIT children (' + kind + ', certified %s)' % bool(cert)] += 1
                else: tally['children schurian'] += 1
            if d < depth: go(ch, d + 1, moves + [k], li, seenA)
    for li, A in roots:
        go(A, 1, [], li, {})
    print('n = %d, %d roots (seed %d), depth %d, tries %d, %.0f s' % (n, len(roots), seed, depth, tries, time.time() - t0))
    for kk, v in sorted(tally.items(), key=str): print('  ', v, kk)

if __name__ == '__main__':
    main()
