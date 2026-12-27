"""Round 165 theorist: algebras whose simples do not all return although Phi has ONE maximal index i: is there a certificate T = nu^p1[-q1] with
q1/p1 = 1 + 2/i and a cone of a second slope?  Both directions; the cone's return is searched blind for p2 <= CAP (default 40).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_oneidx.py STRING(,-separated) i [CAP]"""
import sys, random, collections
A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/165"); import theorist_scan as W; K = W.K
rel, i0, cap = A[0].split(","), int(A[1]), int(A[2]) if len(A) > 2 else 40
al = K.A(rel); rng = random.Random(1); out = []; tot = collections.Counter(); cones = collections.Counter()
p0 = W.halfperiod(i0); q0 = p0 + (1 if i0 % 2 == 0 else 2)
for i in range(1, al.n + 1):
    S = K.simple(al, i); O = [S]; ret = None
    for k in range(1, 2 * p0 + 1):
        O.append(K.nu(al, O[-1])); q = W.returns(al, S, O[-1], rng)
        if q is not None and ret is None: ret = (k, q)
    if ret: out.append("S%d returns %s" % (i, ret)); continue
    for m in (1, 2):
        T = K.shift(O[m * p0], -m * q0); a = W.mult(T, i); b = {-t: x for t, x in W.mult(K.shift(O[m * p0 - 1], -m * q0), i).items()}
        for d, h in (("->S", a.get(0, 0)), ("S->", b.get(0, 0))):
            hit = None
            if h:
                C = K.cone(al, T, S, K.hom(al, T, S, rng)) if d == "->S" else K.cone(al, S, T, K.hom(al, S, T, rng)); Y = C
                for p2 in range(1, cap + 1):
                    Y = K.nu(al, Y); q2 = W.returns(al, C, Y, rng)
                    if q2 is not None: hit = (p2, q2); break
                    if W.size(Y) > 600: break
            tot[(m * p0, m * q0), d, "h=%d" % h if h < 2 else "h>1", "cone returns" if hit else "no" if h else "Hom = 0"] += 1
            if hit: cones[(m * p0, m * q0), d, hit] += 1
print("".join(rel), "index", i0, "|", "; ".join(out))
for C in (tot, cones):
    for k in sorted(C, key=str): print("   ", *k, "x%d" % C[k])
