"""Round 166 theorist: cyclotomic factors (with multiplicity) of the characteristic polynomial of nu on K0 (Phi = -nu up to transpose) at the two-family LNAs.
Used in Proposition S, last item: Serre functor (a)[2], a < 0, would force every factor of index divisible by 12 to have multiplicity >= 3 at N_16(7).
usage (repo root): .venv/bin/python workshop/rounds/166/theorist_mult.py      # seconds"""
import sys, numpy as np, sympy as sp
sys.path.insert(0, "workshop/rounds/165"); from theorist_k0sel import cartans, phi, charpolys, x
for rel in ("77777777700000", "47777777700000", "555555555000", "777777700000"):
    r = tuple(map(int, rel)); F = -phi(cartans([r], len(r) + 2)); out = []
    for f, m in sp.factor_list(sp.Poly([int(c) for c in charpolys(F)[0]], x).as_expr())[1]:
        out.append((next((k for k in range(1, 400) if sp.totient(k) == sp.degree(f) and sp.cyclotomic_poly(k, x) == f), str(f)), m))
    print(rel, "nu on K0: (cyclotomic index, multiplicity)", sorted(out))
