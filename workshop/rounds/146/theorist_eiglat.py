"""Round 146 theorist: an exact, elementary separating invariant for same-q_S pairs -- the eigenlattices of Phi.

Lemma.  If R in GL_n(Z), R^T C_a R = C_b (hence R Phi_b = Phi_a R), then for every monic integer factor f of chi,
R maps K_f(b) = ker f(Phi_b) cap Z^n isomorphically onto K_f(a), and (K_f, C|K_f, Phi|K_f) are isometric.
(Phi_a R v = R Phi_b v, so f(Phi_a) R v = R f(Phi_b) v; R and R^-1 are integral and the K_f are saturated.)
For f = x + 1, C|K_f is symmetric: B(y, x) = -B(x, Phi y) = B(x, y).  For any f, S|K_f (S = C + C^T) is symmetric.
So the isometry class of the integral lattice (K_f, S|K_f) is an invariant of equivariant Z-congruence; when S|K_f is
definite it is compared here by its theta series (vector counts by norm), which is necessary, not sufficient, for YES.

usage (repo root): .venv/bin/python -W ignore workshop/rounds/146/theorist_eiglat.py   (about 10 s)"""
import sys, json, itertools, collections
import numpy as np, sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp
sys.path.insert(0, "workshop/rounds/139")
import theorist_zcong as TZ

x = sp.symbols('x')

def satkernel(M):
    D, U, V = smith_normal_decomp(M, domain=sp.ZZ)          # D = U M V
    r = sum(1 for i in range(min(D.shape)) if D[i, i] != 0)
    return V[:, r:]

def theta(G, top):
    """counts of nonzero integer vectors by norm v^T G v <= top (G positive definite), via Fincke-Pohst."""
    Gf = np.array(G.tolist(), dtype=float)
    vs = TZ.short_vectors(Gf, top + 0.5)
    c = collections.Counter()
    Gi = np.array(G.tolist(), dtype=object)
    for v in vs:
        q = int(np.array(v, dtype=object).dot(Gi).dot(np.array(v, dtype=object)))
        if q <= top: c[q] += 2
    return tuple(sorted(c.items()))

def blocks(C):
    P = TZ.phi(C); n = C.shape[0]; S = C + C.T; out = []
    for g, m in sp.factor_list(P.charpoly(x).as_expr())[1]:
        M = sp.zeros(n)
        for c in sp.Poly(g ** m, x).all_coeffs(): M = M * P + c * sp.eye(n)
        K = satkernel(M); G = K.T * S * K; GC = K.T * C * K
        ev = np.linalg.eigvalsh(np.array(G.tolist(), dtype=float))
        sig = (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
        out.append(dict(f=str(g ** m), rank=K.shape[1], detS=G.det(), sig=sig, G=G, GC=GC))
    return out

def compare(name, Ca, Cb, top=12):
    print("==", name, "| det S", (Ca + Ca.T).det(), "| q_S equal", TZ.qS_hist(Ca + Ca.T) == TZ.qS_hist(Cb + Cb.T))
    for ba, bb in zip(blocks(Ca), blocks(Cb)):
        assert ba["f"] == bb["f"]
        line = "  %-55s rank %d  det S|K %s / %s  sig %s" % (ba["f"], ba["rank"], ba["detS"], bb["detS"], ba["sig"])
        if ba["sig"][1] == 0 or ba["sig"][0] == 0:
            sgn = 1 if ba["sig"][1] == 0 else -1
            ta, tb = theta(sgn * ba["G"], top), theta(sgn * bb["G"], top)
            line += "  theta(S|K, <= %d): %s  %s" % (top, "EQUAL" if ta == tb else "DIFFER", "" if ta == tb else "\n      a %s\n      b %s" % (ta, tb))
        else: line += "  indefinite: not compared"
        print(line)
        if ba["f"] == "x + 1" or ba["f"].startswith("(x + 1)"): print("      C|K(x+1): a", ba["GC"].tolist(), " b", bb["GC"].tolist())

if __name__ == "__main__":
    d = json.load(open("workshop/rounds/143/skeptic_plant223.json")); Ca = sp.Matrix(d["Ca"]); Cb = sp.Matrix(d["planted"][0])
    compare("223 plant (E-366 (3))", Ca, Cb)
    sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/146"); import theorist_local as TL
    compare("control: q_S plant at the same base (truth NO by q_S)", Ca, TL.qs_control(Ca))
    import random
    random.seed(146); U = sp.eye(11)
    for _ in range(6):
        i, j = random.sample(range(11), 2); E = sp.eye(11); E[i, j] = random.choice([-1, 1]); U = U * E
    compare("control: C_a vs disguise U^T C_a U (truth YES)", Ca, U.T * Ca * U)
    g1, g2 = (2, 2, 2, 3, 0, 2, 3, 0, 3, 0), (2, 2, 3, 0, 3, 0, 2, 2, 3, 0)
    compare("n = 12 group-of-140 pair (E-269 search-only NO)", TZ.cartan(12, g1), TZ.cartan(12, g2))
