"""Referee item 1 check (round 157): the f(Phi) projection replacing the K0 slope sentence in claim (2).
  .venv/bin/python workshop/rounds/157/maverick_fphi.py [REL]   (default 77777777700000 = N_16(7))
Checks, exactly over Q: (a) Phi^84 = id on K0 (so K0 alone cannot exclude any piece from slope 7/6 at (84,98));
(b) for every family uniserial z touching Phi_2: f(Phi) z = f(-1) z_2, f = prod of the family's other pieces;
(c) pieces are chi-orthogonal between different k (so chi(y, z_2) = chi(y_2, z_2)).
"""
import sys, itertools, sympy as sp
sys.path.insert(0, 'workshop/rounds/157')
from maverick_offline import setup, families

rel = sys.argv[1] if len(sys.argv) > 1 else '77777777700000'
S = setup(rel); Phi, G, n = S['Phi'], S['G'], S['n']
print("REL", rel, "I =", S['I'], "M =", S['M'])
print("(a) Phi^84 == I:", Phi ** 84 == sp.eye(n), "; Phi^42 == I:", Phi ** 42 == sp.eye(n))
x = sp.Symbol('x')
def polyat(f, A):
    R = sp.zeros(n, n)
    for c in sp.Poly(f, x).all_coeffs(): R = R * A + c * sp.eye(n)
    return R
fam = families(S)
for m, L in fam.items():
    others = [k for k in S['I'] if k != 2 and m % k == 0]   # family's pieces besides Phi_2
    f = sp.prod([sp.cyclotomic_poly(k, x) for k in others]); fP = polyat(f, Phi); c = f.subs(x, -1)
    ok = tot = 0
    for (_, v, _) in L:
        comp = S['comps'](v)
        if 2 not in comp: continue
        tot += 1; ok += (fP * v == c * comp[2])
    print("(b) family %d: f = prod Phi_k, k in %s, f(-1) = %s; f(Phi) z == f(-1) z_2 on %d/%d Phi_2-touchers" % (m, others, c, ok, tot))
bad = tot = 0
for a, b in itertools.permutations(S['I'], 2):
    for u in S['pieces'][a]['basis']:
        for w in S['pieces'][b]['basis']:
            tot += 1; bad += (u.T * G * w)[0] != 0
print("(c) cross-piece chi on basis pairs: %d, nonzero: %d" % (tot, bad))
