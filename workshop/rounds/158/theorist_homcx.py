"""Round 158 theorist: Lemma O (E-393) at complex level, at algebras of global dimension 3-6.

Hom_D(X, Z[m]) for bounded complexes of projectives X, Z (rounds/135 maverick_nu2 representation: interval types
+ scalar matrices of standard maps) is H^m of the Hom complex  C^m = prod_t Hom(X^t, Z^{t+m}),
delta f = d_Z f - (-1)^m f d_X.  Hom(P_a, P_b) is 0 or spanned by the standard map; composites of standard maps are
standard or 0.

Validation (each must hold before the Lemma O table is trusted):
  V1  Hom(P_v, Z[m]) = dim H^m(Z)_v   (against maverick_nu2.cohom), every v, m, every Z used below;
  V2  Serre duality  dim Hom(X, Z[m]) = dim Hom(Z, nu X[-m])  on sampled pairs (uses the nu code; independent of V1).
  --plant drops the f o d_X term of delta (delta^2 may fail to vanish; dims change): V2 must then fail.
  (A sign-rule plant is no control: the two sign conventions give isomorphic Hom complexes.)

Lemma O table: for each algebra, family representatives (D's K0 families, as in rounds/155 theorist_ext.families),
objects nu^r Y for r = 0..R (complexes, not modules for r > 0); all cross-family pairs (both orders) must have
Hom^* = 0; same-family pairs are the control (Hom^* != 0 is seen) and we record the largest |m| with Hom != 0,
to show degrees beyond 2 are exercised.

Usage (repo root):
  timeout 10m .venv/bin/python workshop/rounds/158/theorist_homcx.py REL R NREP [--plant]
"""
import sys, time
import numpy as np

sys.path.insert(0, "workshop/rounds/155")
_argv = sys.argv; sys.argv = ["x"]
import theorist_ext as T  # noqa: E402
sys.argv = _argv
NU = T.NU
PLANT = "--plant" in sys.argv


def hom_complex_dims(X, Z, P=NU["P"]):
    """{m: dim Hom_D(X, Z[m])} for all m with C^m != 0"""
    std = NU["std_ok"]
    xd, zd = X.degs(), Z.degs()
    if not xd or not zd: return {}
    ms = range(zd[0] - xd[-1] - 1, zd[-1] - xd[0] + 2)

    def basis(m):
        return [(t, a, b) for t in xd for a, s in enumerate(X.T[t]) for b, u in enumerate(Z.T.get(t + m, []))
                if std(s, u)]
    B = {m: basis(m) for m in ms}
    idx = {m: {e: i for i, e in enumerate(B[m])} for m in ms}

    def delta(m):
        if m + 1 not in B: return np.zeros((0, len(B[m])), dtype=np.int64)
        M = np.zeros((len(B[m + 1]), len(B[m])), dtype=np.int64)
        sgn = 0 if PLANT else (-1) ** m      # plant: drop the f o d_X term (a wrong Hom complex)
        for j, (t, a, b) in enumerate(B[m]):
            # d_Z o f : Z^{t+m}_b -> Z^{t+m+1}_c
            if t + m + 1 in Z.T and Z.T[t + m + 1]:
                DZ = Z.mat(t + m)
                for c in np.nonzero(DZ[:, b])[0]:
                    key = (t, a, int(c))
                    if key in idx[m + 1]: M[idx[m + 1][key], j] = (M[idx[m + 1][key], j] + DZ[c, b]) % P
            # - (-1)^m f o d_X : X^{t-1}_e -> X^t_a -> Z^{t+m}_b, lands in C^{m+1} at (t-1, e, b)
            if t - 1 in X.T and X.T[t - 1]:
                DX = X.mat(t - 1)
                for e in np.nonzero(DX[a, :])[0]:
                    key = (t - 1, int(e), b)
                    if key in idx[m + 1]: M[idx[m + 1][key], j] = (M[idx[m + 1][key], j] - sgn * DX[a, e]) % P
        return M
    D = {m: delta(m) for m in ms}
    rk = {m: (NU["rank"](D[m]) if D[m].size else 0) for m in ms}
    out = {}
    for m in ms:
        h = len(B[m]) - rk[m] - rk.get(m - 1, 0)
        if h: out[m] = h
    return out


def proj_cx(alg, v):
    X = NU["Cx"](); X.T[0] = [alg.proj(v)]; return X


def v1(alg, Z):
    H = NU["cohom"](Z)
    for v in range(1, alg.n + 1):
        h = hom_complex_dims(proj_cx(alg, v), Z)
        want = {t: d for (w, t), d in H.items() if w == v}
        if h != want: return False
    return True


def run(rel, R, nrep):
    t0 = time.time()
    n, C, M, fam, other = T.families(rel)
    alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    pd = [len(T.resolution_tops(alg, (i, i))) - 1 for i in range(1, alg.n + 1)]
    keys = sorted(fam)
    print("REL %s n=%d gldim=%d families %s (sizes %s) plant=%s" % (rel, alg.n, max(pd), keys,
          [len(fam[k]) for k in keys], PLANT), flush=True)
    objs = {}      # family key -> list of (name, complex)
    for k in keys:
        objs[k] = []
        for u in fam[k][:nrep]:
            X = NU["minimise"](NU["replace"](NU["stalk"](u), alg))
            for r in range(R + 1):
                objs[k].append(("nu^%d U%d-%d" % (r, u[0], u[1]), X))
                X = NU["nu"](X)
    allobj = [(k, nm, X) for k in keys for nm, X in objs[k]]
    bad_v1 = sum(not v1(alg, X) for _, _, X in allobj)
    # V2 on sampled pairs: Hom(X, Z[m]) = Hom(Z, nu X[-m])
    bad_v2 = 0; nv2 = 0
    for (k1, n1, X) in allobj[::3]:
        nX = NU["nu"](X)
        for (k2, n2, Z) in allobj[1::4]:
            a = hom_complex_dims(X, Z); b = hom_complex_dims(Z, nX)
            nv2 += 1
            if a != {-m: d for m, d in b.items()}: bad_v2 += 1
    print("  validation: V1 failures %d of %d objects; V2 (Serre) failures %d of %d pairs" % (
        bad_v1, len(allobj), bad_v2, nv2), flush=True)
    cross = cross_nz = same = same_nz = 0; maxdeg = 0; hi_same = 0
    for (k1, n1, X) in allobj:
        for (k2, n2, Z) in allobj:
            h = hom_complex_dims(X, Z)
            if k1 != k2:
                cross += 1; cross_nz += bool(h)
                if h: print("  CROSS NONZERO", n1, n2, h)
            else:
                same += 1; same_nz += bool(h)
                if h:
                    maxdeg = max(maxdeg, max(abs(m) for m in h))
                    hi_same += any(abs(m) >= 3 for m in h)
    print("  cross-family pairs %d, Hom^* != 0: %d | same-family pairs %d, Hom^* != 0: %d, of which with a"
          " nonzero degree |m| >= 3: %d; max |m| seen %d   (%.0fs)" % (cross, cross_nz, same, same_nz, hi_same,
                                                                     maxdeg, time.time() - t0), flush=True)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    run(a[0], int(a[1]), int(a[2]))
