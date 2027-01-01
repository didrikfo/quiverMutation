"""Round 170 (scholar): when can `procedure.reduce` raise SelfReferentialNoteError after an accepted step at a CYCLIC parent?
Lemma N' (scholar.md): never, if no oriented cycle lies upstream of i or in D(i) and no relation out of i is in the ideal of the others.
Tallies (side, cycle upstream?, gate, a relation out of i redundant?, ok|raises).  No End(T) test here: that is E-404's.
usage (repository root): timeout 10m .venv/bin/python -W ignore workshop/rounds/170/scholar_notecheck.py {planted | random DRAWS SEED}"""
import sys, random, collections, time
sys.path.insert(0, '.')
import networkx as nx
from quivermutation import procedure as pr, arrowPaths as ap

def quiver(arrows):
    Q = nx.MultiDiGraph(); Q.add_nodes_from({v for a in arrows for v in a[:2]})
    for x, y in arrows: Q.add_edge(x, y)
    return Q

def redundant_out(Q, R, i):
    """Paths from i stay in the acyclic D(i), so isInIdeal is exact for relations that start at i."""
    return any(ap.source(r) == i and ap.isInIdeal(Q, R[:j] + R[j + 1:], r) for j, r in enumerate(R))

def step(Q, R, i):
    """One F step; None if the library refuses it."""
    if not Q.out_degree(i) or Q.has_edge(i, i): return None
    try: Qc, Rc = pr.mutateAtVertex(Q, R, i)
    except pr.CyclicDescendantsError: return None
    key = ('cycle upstream' if ap.hasCycleUpstream(Q, i) else 'no cycle upstream',
           'gate' if pr.isMutable(Q, R, i) else 'no gate', 'redundant out of i' if redundant_out(Q, R, i) else 'irredundant out of i')
    try: pr.reduce(Qc, Rc)
    except pr.SelfReferentialNoteError: return key + ('raises',)
    return key + ('ok',)

def rand_parent(rnd):
    m = rnd.randint(4, 6); arrows = []                       # acyclic core 0..m-1, 2-cycle m <-> m+1, arrows between them at random
    for _ in range(m + rnd.randint(0, 3)):
        x = rnd.randrange(m - 1); arrows.append((x, rnd.randrange(x + 1, m)))
    for _ in range(rnd.randint(1, 3)):
        c, w = rnd.randrange(m), m + rnd.randrange(2); arrows.append((c, w) if rnd.random() < .5 else (w, c))
    arrows += [(m, m + 1), (m + 1, m)]
    Q = quiver(arrows); Ed = sorted(Q.edges(keys=True)); fr = [(a,) for a in Ed]; long = []
    for _ in range(3):
        fr = [p + (a,) for p in fr for a in Ed if a[0] == p[-1][1]]; long += fr
    R = []
    for _ in range(rnd.randint(2, 5)):
        p = rnd.choice(long); par = [q for q in long if q != p and (q[0][0], q[-1][1]) == (p[0][0], p[-1][1])]
        r = {p: 1}
        for q in rnd.sample(par, min(len(par), rnd.choice((0, 1, 1, 2)))): r[q] = rnd.choice((1, -1, 2))
        R.append(r)
    R += [{p: 1} for p in long if len(p) == 3 and all(v >= m for a in p for v in a[:2])]   # the 2-cycle is nilpotent
    if rnd.random() < .5:                                    # a planted redundant combination
        r = rnd.choice(R); ext = [a for a in Ed if a[0] == next(iter(r))[-1][1]]
        if ext: a = rnd.choice(ext); R.append({p + (a,): c for p, c in r.items()})
    return Q, pr.normalise(R)

def planted():
    e = lambda x, y, k=0: (x, y, k)
    a0, a1, c, d, f, g, h, ee = e(0, 1), e(0, 1, 1), e(0, 2), e(1, 2), e(2, 4), e(1, 3), e(2, 5), e(4, 5)
    base = [(0, 1), (0, 1), (0, 5), (4, 5), (0, 2), (1, 2), (2, 4), (1, 3), (2, 5)]
    R = [{(c, f): 1, (a0, d, f): 2, (a1, d, f): 2}, {(a1, d, f): 1, (c, f): -1, (a0, d, f): 1},
         {(a1, d, f, ee): 1, (c, f, ee): -1, (a0, d, h): -1}, {(a0, d): 1, (a1, d): 1}]
    print('E-386 (c), acyclic, @0:', step(quiver(base), R, 0))
    Q = quiver(base + [(6, 7), (7, 6), (7, 5)]); cyc = [{(e(6, 7), e(7, 6)): 1}, {(e(7, 6), e(6, 7)): 1}]
    print('E-386 (c) + 6<->7 -> 5 (cyclic, connected), @0:', step(Q, R + cyc, 0))
    R1 = R[1:]
    print('same with r1 (redundant) deleted, @0:', step(Q, R1 + cyc, 0))
    # E-211: gate yes, mutateAtVertex refuses
    Q = quiver([(1, 2), (2, 3), (3, 4), (4, 3)]); R = [{(e(1, 2), e(2, 3)): 1}, {(e(2, 3), e(3, 4), e(4, 3)): 1}, {(e(4, 3), e(3, 4)): 1}]
    print('E-211 @1: gate', pr.isMutable(Q, R, 1), '; library step:', step(Q, R, 1) or 'refused')

def run(draws, seed):
    rnd = random.Random('scholar170:%d' % seed); out = collections.Counter(); t = time.time()
    for _ in range(draws):
        Q, R = rand_parent(rnd)
        for side, (P, S) in (('F', (Q, R)), ('R', pr._opposite(Q, R))):      # an R step is the F step of the opposite, read back
            for i in sorted(P.nodes):
                k = step(P, S, i)
                out[(side,) + (k or ('refused or sink',))] += 1
                if k and k[0] == 'no cycle upstream' and k[2].startswith('irr') and k[3] == 'raises': print('REFUTES', i, list(P.edges), S)
    print('draws %d seed %d, %.0f s' % (draws, seed, time.time() - t))
    for k, v in sorted(out.items()): print('%7d  %s' % (v, ' | '.join(k)))

if __name__ == '__main__':
    planted() if sys.argv[1] == 'planted' else run(int(sys.argv[2]), int(sys.argv[3]))
