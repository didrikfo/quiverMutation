"""Round 171 theorist: are the row-b orbits found in different runs the same?  K0 test on the smallest members printed by theorist_orbits.py (read from theorist_distinct.out), plus
the row-b objects of the draw over F_32003 (60, seed 6): two classes are joined if one is +-nu^j of the other, |j| <= 400.  Different K0-orbits => different nu-orbits; the converse is not proved.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/171/theorist_classes.py REL"""
import sys, io, contextlib, re, ast
rel = sys.argv[1]; sys.argv = ["x", rel, "12,14", "11,13", "6,7", "11", "0", "--prime", "32003", "--seed", "6"]; sys.path.insert(0, "workshop/rounds/169")
with contextlib.redirect_stdout(io.StringIO()): import theorist_half as H
H.NR = 60; H.rng.seed(6); n = H.n; items = []; cur = None
import sympy
def vec(T):
    """dimension vector of a complex of intervals"""
    v = [0] * (n + 1)
    for t, L in T.items():
        for a, b in L:
            for x in range(a, b + 1): v[x] += (-1) ** (t % 2)
    return tuple(v[1:])
P = sympy.Matrix([[int(i <= x <= H.alg.U[i]) for i in range(1, n + 1)] for x in range(1, n + 1)]); I = sympy.Matrix([[int(H.alg.L[i] <= x <= i) for i in range(1, n + 1)] for x in range(1, n + 1)])
N = I * P.inv(); N1 = N.inv()                                     # nu P_i = I_i
for line in open("workshop/rounds/171/theorist_distinct.out"):
    if line.startswith("REL"): cur = line.split()[1]
    m = re.match(r"\s+row-b orbit: (o = \d+) (\{.*\})", line)
    if m and cur == rel: items.append(("walk, " + m[1], vec(ast.literal_eval(m[2]))))
for kind, X in H.objects():
    if H.homs(X, X) != {0: 1}: continue
    S = H.T(X, H.TH)
    if H.homs(S, X) != {0: 1} or H.homs(X, S) or H.iso(H.T(X, H.T1), X) or H.iso(H.T(X, H.T2), X): continue
    items.append(("F_32003 draw, o = %d" % H.homs(S, H.T(X, H.T2)).get(1, 0), vec(X.T)))
orb = []
for name, v in items:
    for s, names in orb:
        if v in s: names.append(name); break
    else:
        s = set()
        for M in (N, N1):
            w = sympy.Matrix(v)
            for _ in range(401): s |= {tuple(w), tuple(-w)}; w = M * w
        orb.append((s, [name]))
print("REL %s: %d row-b objects, %d K0-orbits" % (rel, len(items), len(orb)))
for s, names in orb: print("   size %d:" % len(s), {k: names.count(k) for k in sorted(set(names))})
