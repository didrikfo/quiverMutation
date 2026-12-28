"""Round 166 theorist: an exact counterexample to (R) as stated in round 165, at 3033030 (n = 9, Phi of order 8).  X = S1, T = nu^p1[-q1] with
p1 = 1, 3: Hom^*(X, TX) = k in degree 0, Hom^*(TX, X) = 0, C = cone(X -> TX) exceptional, [nu^8 C] = [C] in K0.  C is never nu-periodic: Hom^* to the
periodic uniserials [1,2] (slope 5/4) and [3,4] (slope 1) is nonzero for both, which Lemma O (E-393) forbids for a periodic C.  Controls: the two uniserials
return, are Hom^*-orthogonal to each other, and the same test on them says 'one slope only'.  Exact given the map (h = 1: unique up to scalar).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/theorist_rno.py       # seconds"""
import sys, random
sys.argv = ["x", "-", "-"]; sys.path.insert(0, "workshop/rounds/166"); import theorist_rtest as R; K, W = R.K, R.W
rng = random.Random(1); al = K.A("3033030"); S = K.simple(al, 1); Y = {"[1,2]": R.uni(al, 1, 2), "[3,4]": R.uni(al, 3, 4)}
for k, U in Y.items(): print(k, "returns", R.ret(al, U, 20, rng), "Hom^* to the two:", [R.dimhom(al, U, V) for V in Y.values()])
cl = lambda X: W.cls(X, al.n)
for p1 in (1, 3):
    N = K.pw(al, S, p1); g = R.dimhom(al, S, N); q1 = next(iter(g)); T = K.shift(N, q1); assert R.dimhom(al, S, T) == {0: 1} and not R.dimhom(al, T, S)
    C = K.cone(al, S, T, K.hom(al, S, T, rng)); sz = []; Z = C
    for k in range(1, 161):
        Z = K.nu(al, Z)
        if k == 8: fixed = cl(Z) == cl(C)
        if k in (8, 40, 80, 160): sz.append(W.size(Z))
    print("p1 = %d, q1 = %d: End^* C = %s; [nu^8 C] = [C]: %s; Hom^*(C, [1,2]) = %s, Hom^*(C, [3,4]) = %s; terms of nu^k C at k = 8, 40, 80, 160: %s" % (
        p1, -q1, R.dimhom(al, C, C), fixed, R.dimhom(al, C, Y["[1,2]"]), R.dimhom(al, C, Y["[3,4]"]), sz))
print("-- the same at LNAs with TWO maximal indices, T = nu^p1[-q1], p1 a half period, cone class fixed only at the common period")
for rel, (x, y), p1, Q in (("56055044030", (1, 1), 6, 24), ("44055003400", (1, 1), 6, 24), ("22403450000", (4, 4), 5, 60)):
    al = K.A(rel); X = R.uni(al, x, y); N = K.pw(al, X, p1); g = R.dimhom(al, X, N); assert list(g.values()) == [1] and not R.dimhom(al, N, X)
    q1 = next(iter(g)); C = K.cone(al, X, K.shift(N, q1), K.hom(al, X, K.shift(N, q1), rng)); out = {}
    for a in range(1, al.n + 1):
        for b in range(a, al.n + 1):
            if not al.ok[a, b]: continue
            U = R.uni(al, a, b); r = R.ret(al, U, 14, rng)
            if r and r != "big" and (h := R.dimhom(al, C, U)): out.setdefault("%d/%d" % (r[1] // __import__("math").gcd(*r), r[0] // __import__("math").gcd(*r)), "Hom^*(C, [%d,%d]) = %s" % (a, b, h))
    print("%s X = [%d,%d], p1 = %d, q1 = %d: End^* C = %s; [nu^%d C] = [C]: %s; nonzero Homs to returning uniserials, by slope: %s" % (
        rel, x, y, p1, -q1, R.dimhom(al, C, C), Q, cl(K.pw(al, C, Q)) == cl(C), out))
