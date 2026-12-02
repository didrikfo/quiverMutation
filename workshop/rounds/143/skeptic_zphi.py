"""Round 143 skeptic: q_S-independent Cartan-level invariants for F-055's NO side (H-024), and a planted pair.

Every invariant here is preserved by a Phi-equivariant Z-congruence (P in GL_n(Z), P^T C_b P = C_a, P Phi_a = Phi_b P),
by elementary algebra only (no Nikulin):
  M(f)   = SNF of f(Phi) for f an irreducible factor power of chi(Phi)    (Z[x]-module invariant; needs only P Phi_a = Phi_b P)
  K(f)   = Gram of S on the saturated lattice ker f(Phi)^e : SNF + q-histogram   (needs P to be an isometry AND equivariant)
  glue   = SNF of Z^n / (sum of the K(f))                                 (module invariant)
Coarse data = (key, signature, SNF(S), q_S histogram).  A pair with equal coarse data and a different fine invariant is
NOT Phi-equivariantly Z-congruent, hence (Ladkani chain, E-272/E-308) not derived equivalent -- a NO that uses neither q_S nor
Nikulin 1.13.3.

usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py census N        # LNAs of one n, all key groups
  timeout 10m .venv/bin/python -W ignore workshop/rounds/143/skeptic_zphi.py plant SEED TRIES # planted non-LNA pairs, n = 11
"""
import sys, collections, itertools, time, random
from fractions import Fraction
import numpy as np, sympy as sp
sys.path.insert(0, "workshop/rounds/139")
import theorist_zcong as TZ                      # cartan, phi, signature, qS_hist, zcong (E-356 rebuild)
from quivermutation import coxeterTables as ct
from quivermutation.quipuForms import quipuForAlmostSeparateLNA
x = sp.symbols("x")

def snf_diag(M):
    """Invariant factors (absolute, sorted, 1s dropped, zeros kept as 0) of an integer matrix, pure-int elimination."""
    A = [list(map(int, r)) for r in M]; m = len(A); n = len(A[0]) if m else 0; out = []; t = 0
    while t < min(m, n):
        piv = [(abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n) if A[i][j]]
        if not piv: break
        _, i, j = min(piv); A[t], A[i] = A[i], A[t]
        for r in A: r[t], r[j] = r[j], r[t]
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                q = A[i][t] // A[t][t]
                if q: A[i] = [a - q * b for a, b in zip(A[i], A[t])]
                if A[i][t]: done = False
            for j in range(t + 1, n):
                q = A[t][j] // A[t][t]
                if q:
                    for r in A: r[j] -= q * r[t]
                if A[t][j]: done = False
            if not done:
                piv = [(abs(A[i][t]), i, t) for i in range(t, m) if A[i][t]] + [(abs(A[t][j]), t, j) for j in range(t, n) if A[t][j]]
                _, i, j = min(piv); A[t], A[i] = A[i], A[t]
                for r in A: r[t], r[j] = r[j], r[t]
            else:   # divisibility: if some entry of the rest is not divisible by the pivot, add its row and continue
                bad = [i for i in range(t + 1, m) for j in range(t + 1, n) if A[i][j] % A[t][t]]
                if bad: A[t] = [a + b for a, b in zip(A[t], A[bad[0]])]; done = False
        out.append(abs(A[t][t])); t += 1
    out += [0] * (min(m, n) - t)
    return tuple(sorted(d for d in out if d != 1))

def polyM(f, P):
    c = sp.Poly(f, x).all_coeffs(); n = P.shape[0]; R = sp.zeros(n, n)
    for a in c: R = R * P + int(a) * sp.eye(n)
    return R

def sat_kernel(A):
    """Z-basis (columns) of the saturated lattice ker A cap Z^n."""
    ns = A.nullspace()
    B = sp.Matrix.hstack(*[v * sp.ilcm(*[e.q for e in v]) for v in ns])
    # saturate: columns of B span a sublattice of ker; saturation = Q-span cap Z^n via Hermite of B^T
    from sympy.matrices.normalforms import smith_normal_decomp
    D, U, V = smith_normal_decomp(B, domain=sp.ZZ)   # D = U B V; saturated basis = first k columns of U^-1 scaled
    k = B.shape[1]; Ui = U.inv()
    return Ui[:, :k]

def qhist(G):
    G = sp.Matrix(G); n = G.shape[0]
    if G.det() == 0: return ("degenerate", snf_diag(G.tolist()))
    sn, h = TZ.qS_hist(G) if all(G[i, i] % 2 == 0 for i in range(n)) else (snf_diag(G.tolist()), "odd")
    return (sn, h)

def fine(C):
    P = TZ.phi(C); S = C + C.T; chi = sp.factor_list(P.charpoly(x).as_expr())[1]
    mod, pieces, Ks = [], [], []
    for f, e in sorted(chi, key=lambda t: str(t[0])):
        cof = sp.prod([g ** d for g, d in chi if g != f])
        mod.append((str(f), e, tuple(snf_diag(polyM(f ** k, P).tolist()) for k in range(1, e + 1)), snf_diag(polyM(cof, P).tolist())))
        K = sat_kernel(polyM(f ** e, P)); Ks.append(K)
        pieces.append((str(f), qhist(K.T * S * K)))
    glue = snf_diag(sp.Matrix.hstack(*Ks).tolist())
    return tuple(mod), tuple(pieces), glue

def coarse(C):
    S = C + C.T; return (TZ.signature(S), snf_diag(S.tolist()))

def census(N, lo=0, hi=10 ** 9):
    keys = ct.lnaKeys(N); groups = collections.defaultdict(list)
    for rl, k in keys.items(): groups[k].append(tuple(rl))
    t0 = time.time(); nsplit = nfine = 0
    for gi, (k, mem) in enumerate(sorted(groups.items(), key=lambda kv: (len(kv[1]), kv[0]))):
        if not lo <= gi < hi: continue
        by = collections.defaultdict(list); Cs = {}
        for rl in mem:
            Cs[rl] = TZ.cartan(N, rl); by[coarse(Cs[rl])].append(rl)
        for cd, rls in by.items():
            if len(rls) < 2: continue
            F = {rl: fine(Cs[rl]) for rl in rls}; quip = {rl: quipuForAlmostSeparateLNA(N, list(rl)) for rl in rls}
            detS = abs(int((Cs[rls[0]] + Cs[rls[0]].T).det()))
            Q = {rl: (TZ.qS_hist(Cs[rl] + Cs[rl].T) if 0 < detS <= 2000 else ("singular" if detS == 0 else "skip")) for rl in rls}
            cls = collections.defaultdict(list)
            for rl in rls: cls[(Q[rl], F[rl])].append(rl)
            byq = collections.defaultdict(list)
            for (qh, fv), v in cls.items(): byq[qh].append(v)
            for qh, parts in byq.items():
                if len(parts) > 1:
                    nfine += 1
                    print("FINE SPLIT inside one q_S class: g%d groupsize %d coarse %s |detS| %d parts %s" % (gi, len(mem), cd, detS,
                          [(len(v), v[0], sorted({str(quip[r]) for r in v})) for v in parts]), flush=True)
            print("CLASS g%d groupsize %d coarse %s |detS| %d members %d qS-classes %d fine-classes %d quipus %s %.0fs" % (gi, len(mem), cd, detS, len(rls),
                  len(byq), len(cls), dict(collections.Counter("none" if q is None else "Q%d" % (hash(str(q)) % 997) for q in quip.values())), time.time() - t0), flush=True)
    print("done", N, lo, hi, "fine splits inside a q_S class", nfine, "%.0fs" % (time.time() - t0))

if __name__ == "__main__":
    if sys.argv[1] == "census": census(*[int(a) for a in sys.argv[2:5]])
