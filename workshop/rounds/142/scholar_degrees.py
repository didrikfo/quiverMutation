"""Round 142 scholar: do the two nu-shift families of F-058 / E-355 sit at the relation degrees of the Fuchsian
complete intersection (LdlP math/0611532v1 Table 2, Poincare-series column)?

Model (pre-stated, a retrodiction on recorded data): on family i, tau^{d_i} ~ [2], so nu^m X ~ X[m + 2m/d_i]
(nu = tau[1]).  For a hypersurface (one relation of degree d) this is Lenzing 1909.10362v1 Prop 3.9.
Checks per algebra: (1) predicted shifts {m + 2m/d_i} == recorded shifts; (2) Phi_{d_i} divides the Coxeter
polynomial; (3) order of Phi == lcm(d_1, d_2).  Controls: every algebra is also tested against the degrees of
every OTHER CI type of LdlP Table 2 (must say NO), and hypersurface controls against their single degree.
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/142/scholar_degrees.py"""
import sys, os, math
import sympy as sp
sys.path.insert(0, os.getcwd())
from quivermutation.nakayama import LinearNakayamaAlgebra

x = sp.symbols('x')

def N(n, r):
    return "%d" % r * (n - r) + "0" * (r - 2) if r < 10 else None

def coxeter(name):
    A = LinearNakayamaAlgebra.fromClassName(name)
    ks, n = A.kupischSeries(), A.length
    C = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, i + ks[i]):
            C[i, j] = 1
    Phi = -C.T * C.inv()
    return Phi, sp.Poly(Phi.charpoly(x).as_expr(), x)

def order(Phi, cap=1000):
    M, I = Phi, sp.eye(Phi.shape[0])
    for k in range(1, cap + 1):
        if M == I:
            return k
        M = M * Phi
    return None

def divides(d, poly):
    return sp.rem(poly, sp.Poly(sp.cyclotomic_poly(d, x), x)).is_zero

# recorded data: name -> (Fuchsian type or None, m, recorded shifts at nu^m, source)
REC = {
    'N_15(3)': (N(15, 3), (2, 3, 10), 144, {160, 162}, 'E-346 / rounds/135/maverick.md l. 19'),
    'N_15(8)': (N(15, 8), (2, 3, 10), 144, {160, 162}, 'E-346 / rounds/135/maverick.md l. 19'),
    'N_14(4)': (N(14, 4), (2, 5, 7), 132, {154, 156}, 'E-355'),
    'N_14(6)': (N(14, 6), (2, 5, 7), 132, {154, 156}, 'E-355'),
    'N_14(5)': (N(14, 5), (2, 6, 6), 60, {70, 72}, 'rounds/135/maverick.md l. 29'),
    '050404400': ('050404400', None, 48, {56, 60}, 'E-355 (p,r)=(8,2)/(6,1); shifts rounds/135 l. 19'),
    '040404000': ('040404000', None, 72, {80, 90}, 'E-355 (9,1)/(4,1)'),
    '45050400': ('45050400', None, 84, {98, 108}, 'E-355 (7,2)/(6,1)'),
}
# LdlP Table 2 (math/0611532v1 l. 1498-1535): CI types with their relation degrees (Poincare-series column)
CI = {(2, 3, 10): (16, 18), (2, 4, 8): (12, 14), (2, 5, 7): (11, 12), (2, 6, 6): (10, 12)}
HYP = {'N_14(3)': (N(14, 3), (2, 3, 9), 24, {26}), 'N_11(4)': (N(11, 4), (2, 4, 5), 15, {16})}

def shifts(m, degs):
    return {m + 2 * m // d for d in degs} if all((2 * m) % d == 0 for d in degs) else None

for key, (name, typ, m, rec, src) in REC.items():
    Phi, cp = coxeter(name)
    o = order(Phi)
    # degrees implied by the recorded shifts: s = m + 2m/d  =>  d = 2m/(s - m)
    implied = tuple(sorted(sp.Rational(2 * m, s - m) for s in rec))
    line = "%-10s %-14s m=%3d ord(Phi)=%s rec=%s implied d=%s" % (key, name, m, o, sorted(rec), implied)
    if all(d.q == 1 for d in implied):
        di = [int(d) for d in implied]
        line += " Phi_d|chi:%s lcm=%d" % ([divides(d, cp) for d in di], math.lcm(*di))
    if typ:
        pred = shifts(m, CI[typ])
        line += " | LdlP %s degs %s -> pred %s %s" % (typ, CI[typ], sorted(pred) if pred else None,
                                                     'MATCH' if pred == rec else 'NO MATCH')
        others = [(t, shifts(m, dg)) for t, dg in CI.items() if t != typ]
        line += " | controls(other types) %s" % ['NO' if s != rec else 'MATCH?' for t, s in others]
    print(line)
for key, (name, typ, m, rec) in HYP.items():
    Phi, cp = coxeter(name)
    d = {(2, 3, 9): 24, (2, 4, 5): 30}[typ]   # LdlP Table 2 single relation degree
    print("%-10s hypersurface %s deg %d m=%d ord(Phi)=%s rec=%s pred=%s" % (key, typ, d, m, order(Phi), sorted(rec),
          sorted({m + sp.Rational(2 * m, d)})))

# --- referee round (R142 review, required items 1-3) ---
print("\n# (a) distinct wrong-type tests and the competing rule 'family degrees = two largest cyclotomic indices of chi'")
distinct = set()
for key, (name, typ, m, rec, src) in REC.items():
    if typ:
        for t, dg in CI.items():
            if t != typ:
                distinct.add((m, frozenset(rec), dg))
print("wrong-type tests: %d listed, %d distinct (m, shifts, degrees)" %
      (sum(len(CI) - 1 for v in REC.values() if v[1]), len(distinct)))
for (m, rec, dg) in sorted(distinct, key=lambda z: (z[0], z[2])):
    bad = [d for d in dg if (2 * m) % d]
    print("  m=%3d rec=%s wrong degs %s: degree(s) not dividing 2m: %s" % (m, sorted(rec), dg, bad))

def cyclo_indices(cp):
    out = []
    for f, e in sp.factor_list(cp.as_expr())[1]:
        for d in range(1, 400):
            if sp.Poly(f, x) == sp.Poly(sp.cyclotomic_poly(d, x), x):
                out += [d] * e
                break
        else:
            out.append(None)
    return out

for key, (name, typ, m, rec, src) in REC.items():
    Phi, cp = coxeter(name)
    idx = cyclo_indices(cp)
    top2 = tuple(sorted(set(i for i in idx if i))[-2:])
    implied = tuple(sorted(int(sp.Rational(2 * m, s - m)) for s in rec))
    print("%-10s cyclotomic indices %s  two largest %s  implied d %s  rule %s  LdlP %s" %
          (key, sorted(i for i in idx if i), top2, implied, 'YES' if top2 == implied else 'NO',
           CI.get(typ, '--')))

print("\n# (3) N_16(8): K_0 argument")
Phi, cp = coxeter(N(16, 8))
fl = sp.factor_list(cp.as_expr())[1]
print("chi(N_16(8)) =", cp.as_expr())
print("irreducible over Q:", len(fl) == 1 and fl[0][1] == 1,
      " cyclotomic:", cyclo_indices(cp) != [None],
      " rho = %.6f" % max(abs(r) for r in sp.Poly(cp, x).nroots()))
print("=> Phi has no root-of-unity eigenvalue; nu^m X ~ X[s] gives Phi^m[X] = (-1)^s [X], so [X] = 0")
