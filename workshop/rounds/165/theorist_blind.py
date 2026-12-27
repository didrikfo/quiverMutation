"""Round 165 theorist: fully blind certificate search at given simples: every p1 <= P1, every degree with a nonzero Hom, both directions, cone return
searched for p2 <= P2.  Also the growth of nu^k S.  usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_blind.py STRING(,-sep) S,S,.. P1 P2"""
import sys, random
A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/165"); import theorist_scan as W; K = W.K
al = K.A(A[0].split(",")); rng = random.Random(1); P1, P2 = int(A[2]), int(A[3])
for i in map(int, A[1].split(",")):
    S = K.simple(al, i); O = [S]; hits = []; tried = 0; ends = []
    for k in range(1, max(P1, 73)): O.append(K.nu(al, O[-1]))
    for k in (24, 48, 72): ends.append((k, W.size(O[k]), min(O[k][0]), max(O[k][0])))
    for p1 in range(1, P1 + 1):
        to = W.mult(O[p1], i); fr = W.mult(O[p1 - 1], i)
        for q1 in sorted(set(to) | set(fr)):
            T = K.shift(O[p1], -q1)
            for d, h in (("->S", to.get(q1, 0)), ("S->", fr.get(q1, 0))):
                if not h: continue
                tried += 1; C = K.cone(al, T, S, K.hom(al, T, S, rng)) if d == "->S" else K.cone(al, S, T, K.hom(al, S, T, rng)); Y = C
                for p2 in range(1, P2 + 1):
                    Y = K.nu(al, Y)
                    if W.size(Y) > 150 + 2 * W.size(C): break
                    q2 = W.returns(al, C, Y, rng)
                    if q2 is not None: hits.append(((p1, q1), d, (p2, q2))); break
    print("%s S%d: %d maps tried, certificates %s | (k, #terms, lowest, highest degree) %s" % (A[0].replace(",", ""), i, tried, hits, ends), flush=True)
