"""Round 167 theorist: Lemma K of theorist.md.  If D^b(A) ~ stable CM^Z R, R a codim-2 graded CI (isolated singularity), Serre functor (a)[e], a != 0,
slopes e + 2a/d_i, then with d = max(d_1, d_2) every primitive d-th root of 1 is an eigenvalue of (1) on K0; nu = (-1)^e (1)^a there.  So
phi(d) <= multiplicity in nu of the eigenvalues of the order of (+-)lambda^a.  Lists every (a, e; d_1, d_2) this allows, |e| <= 60, |a| <= 5000.
usage (repo root): .venv/bin/python workshop/rounds/167/theorist_model.py      # seconds"""
import sys, collections
from fractions import Fraction as Fr
from math import gcd
from sympy import totient
sys.path.insert(0, "workshop/rounds/165"); from theorist_k0sel import cartans, phi, charpolys, indices
neg = lambda m: 2 * m if m % 2 else (m // 2 if m % 4 == 2 else m)          # order of -z for z of order m
ROWS = [("N_15(3) CI known", "3333333333330", "9/8 10/9"), ("N_15(8) CI known", "8888888000000", "9/8 10/9"), ("N_14(4) LMR conj", "444444444400", "13/11 7/6"),
        ("N_14(5) LMR conj", "555555555000", "7/6 6/5"), ("N_14(6) LMR conj", "666666660000", "13/11 7/6"), ("N_14(7)", "777777700000", "8/7 10/9"),
        ("N_16(7)", "77777777700000", "7/6 8/7"), ("N_17(6)", "666666666660000", "5/4 11/9"), ("0033440400", "0033440400", "6/5 10/9"),
        ("00334403330", "00334403330", "6/5 8/7"), ("0044055000", "0044055000", "6/5 10/9")]
for name, rel, sl in ROWS:
    r = tuple(map(int, rel)); s1, s2 = map(Fr, sl.split()); nu = collections.Counter()
    for m in indices(charpolys(phi(cartans([r], len(r) + 2)))[0]): nu[neg(m)] += int(totient(m))
    good, seen = [], collections.Counter()
    for e in range(-60, 61):
        for a in range(-5000, 5001):
            if a == 0 or (s1 - e) * a <= 0 or (s2 - e) * a <= 0: continue
            d1, d2 = 2 * a / (s1 - e), 2 * a / (s2 - e)
            if d1.denominator > 1 or d2.denominator > 1: continue
            seen[a > 0] += 1; d = int(max(d1, d2)); o = d // gcd(d, abs(a)); o = neg(o) if e % 2 else o
            if totient(d) <= nu[o]: good.append("(%d)[%d], d = %d, %d" % (a, e, d1, d2))
    print("%-17s slopes %s, orders on K0 (with dimension) %s: integral candidates a > 0: %d, a < 0: %d; allowed: %s" % (name, sl, dict(sorted(nu.items())), seen[True], seen[False], good or "none"), flush=True)
