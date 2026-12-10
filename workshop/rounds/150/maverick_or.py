"""Round 150, maverick: Fosse's printed example (2112.08129v2 l. 280-298) through the library.

The parent (traversal order): a:1>2, b:2>3, g:3>4, e:3>5, d:4>6, z:5>6, h:6>7;
I = (ab, gd + ez, dh, zh)  [Fosse: beta alpha, delta gamma + zeta eps, eta delta, (eta zeta)].
Mutate at i = 3.  Prints: gate, J (paths j ~> 3 killed by every arrow out of 3), the reduced child,
its Cartan matrix, and the comparison with HAND = dim Hom(T_y, T_x) of the Okuyama-Rickard complex
T = (+)_{x != 3} P_x (+) cocone(P4 (+) P5 -> P3), computed by hand in maverick.md.
Controls: (P1) the child with its step-7 relation h.R dropped (truth: NOT End(T));
(P2) Fosse's printed signs (d + R g* = 0, z + R e* = 0), an isomorphic presentation (truth: same End(T)).
"""
import networkx as nx

from quivermutation import arrowPaths as ap
from quivermutation import procedure

A = lambda t, h: (t, h, 0)
q = nx.MultiDiGraph()
q.add_nodes_from(range(1, 8))
for t, h in [(1, 2), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6), (6, 7)]:
    q.add_edge(t, h)
rels = [ap.combination([((A(1, 2), A(2, 3)), 1)]),
        ap.combination([((A(3, 4), A(4, 6)), 1), ((A(3, 5), A(5, 6)), 1)]),
        ap.combination([((A(4, 6), A(6, 7)), 1)]),
        ap.combination([((A(5, 6), A(6, 7)), 1)])]

print("gate at 3:", procedure.isMutable(q, rels, 3))
# J: for j != 3, nonzero paths j ~> 3 whose composite with every arrow out of 3 is in I.
J = []
for j in (1, 2):
    for p in ap.allPathsBetween(q, j, 3):
        c = ap.combination([(p, 1)])
        if ap.isInIdeal(q, rels, c):
            continue
        if all(ap.isInIdeal(q, rels, ap.combination([(p + (al,), 1)])) for al in ap.arrowsOutOf(q, 3)):
            J.append(p)
print("J paths:", J)

nq, nr = procedure.mutateAtVertex(q, rels, 3)
cq, cr = procedure.reduce(nq, nr)
print("child arrows:", sorted((t, h) for t, h, _ in ap.arrowsOf(cq)))
for r in cr:
    print("  relation:", {tuple((a[0], a[1]) for a in p): c for p, c in r.items()})

V = [1, 2, 4, 5, 3, 6, 7]          # 3 is the label of 3* in the child
# HAND[x][y] = dim Hom(T_y, T_x) = number of independent paths x ~> y in End(T) (traversal order)
HAND = {1: {1: 1, 2: 1},
        2: {2: 1, 4: 1, 5: 1, 3: 1, 6: 1},
        4: {4: 1, 3: 1, 6: 1},
        5: {5: 1, 3: 1, 6: 1},
        3: {3: 1, 6: 1},
        6: {6: 1, 7: 1},
        7: {7: 1}}


def table(quiver, relations):
    C = ap.cartanMatrix(quiver, relations)          # C[j][i] = dim e_j A e_i = paths i ~> j
    idx = {v: k for k, v in enumerate(sorted(quiver.nodes))}
    return {x: {y: C[idx[y]][idx[x]] for y in V if C[idx[y]][idx[x]]} for x in V}


def verdict(name, quiver, relations):
    t = table(quiver, relations)
    diff = [(x, y, t[x].get(y, 0), HAND[x].get(y, 0)) for x in V for y in V
            if t[x].get(y, 0) != HAND[x].get(y, 0)]
    print("%-34s %s %s" % (name, "MATCH" if not diff else "NO", diff if diff else ""))


verdict("library child vs hand End(T):", cq, cr)

# P1: drop the step-7 relation (the one of length 2 out of 3* to 7).
p1 = [r for r in cr if not any(p[0][0] == 3 and p[-1][1] == 7 for p in r)]
verdict("P1 step-7 relation dropped:", cq, p1)

# P2: Fosse's printed presentation, signs as printed, before the Note (d, z still arrows).
fq = nx.MultiDiGraph()
fq.add_nodes_from([1, 2, 3, 4, 5, 6, 7])
for t, h in [(1, 2), (2, 4), (2, 5), (4, 3), (5, 3), (3, 6), (4, 6), (5, 6), (6, 7)]:
    fq.add_edge(t, h)
R, gs, es = A(3, 6), A(4, 3), A(5, 3)
fr = [ap.combination([((A(2, 4), gs), 1), ((A(2, 5), es), 1)]),       # step 4
      ap.combination([((A(4, 6),), 1), ((gs, R), 1)]),                  # step 5, printed sign
      ap.combination([((A(5, 6),), 1), ((es, R), 1)]),
      ap.combination([((A(1, 2), A(2, 4)), 1)]),                        # step 6
      ap.combination([((A(1, 2), A(2, 5)), 1)]),
      ap.combination([((A(4, 6), A(6, 7)), 1)]),                        # carried
      ap.combination([((A(5, 6), A(6, 7)), 1)]),
      ap.combination([((R, A(6, 7)), 1)])]                              # step 7
pq, pr = procedure.reduce(fq, fr)
verdict("P2 Fosse printed (signs as printed):", pq, pr)
print("P2 arrows:", sorted((t, h) for t, h, _ in ap.arrowsOf(pq)), "relations:", len(pr))
