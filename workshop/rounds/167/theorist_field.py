"""Round 167 theorist: exact K0 at N_16(7).  At which simples is [S_i] fixed up to sign by Phi^7 or Phi^12?  (theorist.md, field of "no model with a > 0")
usage (repo root): .venv/bin/python workshop/rounds/167/theorist_field.py"""
import sympy as sp
def phi(n, l):                                            # N_n(l): P_i has the factors i .. min(i + l - 1, n)
    C = sp.Matrix(n, n, lambda s, i: 1 if int(i) <= int(s) < int(i) + l else 0); return C.T * C.inv()
for n, l, ps in ((16, 7, (7, 12)), (14, 6, (6, 11, 12))):
    F = phi(n, l); o = next(k for k in range(1, 400) if F**k == sp.eye(n)); print("N_%d(%d): order of Phi %d; simples with [S] fixed up to sign: %s" % (n, l, o, {p: [i + 1 for i in range(n) if (F**p)[:, i] in (sp.eye(n)[:, i], -sp.eye(n)[:, i])] for p in ps}))
import sys; sys.path.insert(0, "workshop/rounds/163"); sys.argv = ["x", "--Q"]; import theorist_sk as K     # both orders over Q; round 163 ran the first only
K.run("7" * 9 + "00000", (12, 14), (7, 8), True); K.run("7" * 9 + "00000", (7, 8), (12, 14), True); K.run("7" * 9 + "00000", (7, 8), (12, 14), False)
