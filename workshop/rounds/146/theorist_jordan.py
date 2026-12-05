"""Round 146 theorist (referee item 2): ranks of ker(Phi+1)^k, k = 1..3, for C_a, C_b of the 223 plant, both Coxeter
conventions.  rank ker(Phi+1) = rank ker(Phi+1)^3 means Phi = -1 on K (no Jordan block), so C|K is symmetric.
usage (repo root): .venv/bin/python workshop/rounds/146/theorist_jordan.py   (about 1 s)"""
import json, sympy as sp
d = json.load(open("workshop/rounds/143/skeptic_plant223.json")); Ca = sp.Matrix(d["Ca"]); Cb = sp.Matrix(d["planted"][0])
n = Ca.shape[0]; I = sp.eye(n)
for nm, C in (("C_a", Ca), ("C_b", Cb)):
    for lab, P in (("-C^-T C", -C.T.inv() * C), ("-C^-1 C^T", -C.inv() * C.T)):
        print(nm, lab, "dim ker (Phi+1)^k, k=1,2,3:", [n - ((P + I) ** k).rank() for k in (1, 2, 3)],
              "| exponent of (x+1) in chi:", sp.roots(P.charpoly().as_expr()).get(-1, 0))
