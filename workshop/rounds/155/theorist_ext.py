"""Round 155 theorist: Hom-level (not chi) check of Lemma O and Lemma W for uniserials of a linear Nakayama algebra.

Ext between uniserials.  Uniserial X = [a, e] (top a, socle e, arrows v -> v+1, P_a = [a, U_a], as in rounds/135
maverick_nu2).  Minimal projective resolution: P_{b_0} <- P_{b_1} <- ... with b_0 = a, Omega^1 = [e + 1, U_a],
Omega^{j+1} = [U_{b_{j-1}} + 1, U_{b_j}]; each b_j is the top of Omega^j.  Hom(P_b, Y) = Y_b (dim 0/1) and the
induced map Hom(P_{b_j}, Y) -> Hom(P_{b_{j+1}}, Y) is an isomorphism whenever both sides are nonzero (b_j < b_{j+1}
both in Y's interval; the path b_j -> b_{j+1} acts nonzero on Y).  So Ext^j(X, Y) != 0 iff h_j = 1, h_{j-1} = 0
(or j = 0), h_{j+1} = 0, where h_j = [b_j in Y].  Hom_D(X, Y[j]) = Ext^j(X, Y).
Self-check: sum_j (-1)^j dim Ext^j(X, Y) must equal the K0 form [X]^T C^{-1} [Y] or its transpose on every pair.

Modes (repo root):
  .venv/bin/python workshop/rounds/155/theorist_ext.py orth REL [REL ...]
      Lemma O at Hom level on all cross-family pairs (families: D's K0 families, rounds/154 maverick_pieces);
      same-family pairs as control; which families each non-family uniserial has Hom^* != 0 to (both directions).
  timeout 10m .venv/bin/python workshop/rounds/155/theorist_ext.py window REL K a-e [a-e ...]
      Lemma W against the nu code (rounds/135 maverick_nu2): first return (p, q) of one member of each family, then
      for each listed X and each Ext witness Hom(X, Y[t]) != 0 or Hom(Y, X[t]) != 0, check that nu^{pj} X has
      cohomology in the predicted degree window for every pj <= K.  --plant shifts the predicted window by +5
      (must then fail somewhere).
"""
import sys
import sympy as sp

sys.path.insert(0, "workshop/rounds/154")
from maverick_pieces import analyse  # noqa: E402

src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)


def resolution_tops(alg, X):
    a, e = X
    tops = [a]
    prev_end, top = alg.U[a], e + 1           # Omega^1 = [e+1, U_a]
    while top <= prev_end:
        tops.append(top)
        top, prev_end = prev_end + 1, alg.U[top]
    return tops


def ext(alg, X, Y):
    """{j: 1} for the nonzero Ext^j(X, Y)"""
    c, f = Y
    b = resolution_tops(alg, X)
    h = [1 if c <= x <= f else 0 for x in b] + [0]
    return {j for j in range(len(b)) if h[j] and (j == 0 or not h[j - 1]) and not h[j + 1]}


def families(rel):
    n, C, Phi, I, M, pieces, rows = analyse(rel)
    fam, other = {}, []
    for (u, p0, comp) in rows:
        Ds = [d for d in M if p0 is not None and d % p0[0] == 0]
        (fam.setdefault(Ds[0], []) if len(Ds) == 1 else other).append(u)
    return n, C, M, fam, other


def orth(rel):
    n, C, M, fam, other = families(rel)
    alg = NU["Alg"](rel)
    Ci = C.inv()
    vec = lambda u: sp.Matrix([1 if u[0] <= i + 1 <= u[1] else 0 for i in range(n)])
    unis = [(x, e) for x in range(1, n + 1) for e in range(x, alg.U[x] + 1)]
    g = max(len(resolution_tops(alg, X)) - 1 for X in unis)
    bad = 0
    for X in unis:
        for Y in unis:
            e = sum((-1) ** j for j in ext(alg, X, Y))
            k1, k2 = (vec(X).T * Ci * vec(Y))[0], (vec(Y).T * Ci * vec(X))[0]
            bad += (e != k1)
    keys = sorted(fam)
    cross = nzc = 0
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            for x in fam[a]:
                for y in fam[b]:
                    cross += 2
                    nzc += bool(ext(alg, x, y)) + bool(ext(alg, y, x))
    same = sum(1 for d in keys for x in fam[d] for y in fam[d] if ext(alg, x, y))
    same_tot = sum(len(fam[d]) ** 2 for d in keys)
    print("REL %s n=%d gldim=%d M=%s families %s; chi(Ext) != x^T C^-1 y on %d of %d pairs" % (
        rel, n, g, M, {d: len(fam[d]) for d in keys}, bad, len(unis) ** 2))
    print("  Lemma O at Hom level: Hom^* != 0 on %d of %d cross-family ordered pairs; same-family %d of %d" % (
        nzc, cross, same, same_tot))
    hit = {}
    for u in other:
        h = tuple(d for d in keys if any(ext(alg, u, y) or ext(alg, y, u) for y in fam[d]))
        hit.setdefault(h, []).append(u)
    for h, L in sorted(hit.items()):
        print("  non-family, Hom^* != 0 to families %-10s: %3d  %s" % (
            list(h), len(L), "Lemma W applies" if len(h) == len(keys) >= 2 else "silent: " + str(["U%d-%d" % u for u in L[:8]])))
    return nzc


def window(rel, K, Xs, plant=False):
    n, C, M, fam, other = families(rel)
    alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    unis = [(x, e) for x in range(1, n + 1) for e in range(x, alg.U[x] + 1)]
    g = max(len(resolution_tops(alg, X)) - 1 for X in unis)

    def orbit(X, kmax):
        Z = NU["minimise"](NU["replace"](NU["stalk"](X), alg)); out = {0: {0}}
        for k in range(1, kmax + 1):
            Z = NU["nu"](Z); out[k] = {t for (_, t) in NU["cohom"](Z)}
        return out

    def first_return(X, kmax):
        Z = NU["minimise"](NU["replace"](NU["stalk"](X), alg))
        for k in range(1, kmax + 1):
            Z = NU["nu"](Z); H = NU["cohom"](Z); ts = {t for (_, t) in H}
            if len(ts) == 1 and H == {(v, list(ts)[0]): 1 for v in range(X[0], X[1] + 1)}:
                return k, -list(ts)[0]
        return None

    rate = {}
    for d in sorted(fam):
        pq = first_return(fam[d][0], K)
        rate[d] = pq
        print("REL %s gldim %d family %d: U%d-%d first return (p, q) = %s" % (rel, g, d, *fam[d][0], pq), flush=True)
    off = 5 if plant else 0
    for X in Xs:
        degs = orbit(X, K)
        ok = tot = 0
        for d in sorted(fam):
            if rate[d] is None: continue
            p, q = rate[d]
            for Y in fam[d]:
                for t in ext(alg, X, Y):      # Hom(X, Y[t]) != 0 -> nu^{pj} X has H^deg != 0, deg in [-(t+qj), -(t+qj)+g]
                    for j in range(1, K // p + 1):
                        lo = -(t + q * j) + off
                        tot += 1; ok += any(lo <= s <= lo + g for s in degs[p * j])
                for t in ext(alg, Y, X):      # Hom(Y, X[t]) != 0 -> deg in [t - qj - g, t - qj]
                    for j in range(1, K // p + 1):
                        hi = t - q * j + off
                        tot += 1; ok += any(hi - g <= s <= hi for s in degs[p * j])
        w = [max(degs[k]) - min(degs[k]) for k in sorted(degs)]
        print("  X = U%d-%d: Lemma W windows hit %d of %d (k <= %d); width at k = 0, K/2, K: %d %d %d" % (
            X[0], X[1], ok, tot, K, w[0], w[K // 2], w[K]), flush=True)


def envelope(rel, K, pq):
    """Lemma U certificate: m(a) = min_i lo(nu^a S_i), Mx(a) = max_i hi(nu^a S_i) (cohomological degrees).
    pq = [(p_f, q_f), (p_s, q_s)].  Certificate at a: m(a) >= -s_max a and Mx(a) <= -s_min a."""
    from fractions import Fraction as Fr
    alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    sl = sorted(Fr(q, p) for p, q in pq); smin, smax = sl[0], sl[-1]
    Z = {i: NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)) for i in range(1, alg.n + 1)}
    print("REL %s n=%d slopes %s, %s; a, m(a) + s_max a, Mx(a) + s_min a (certificate: first >= 0, second <= 0)" % (
        rel, alg.n, smin, smax), flush=True)
    first = {}; ext_lo = []; ext_hi = []
    for a in range(1, K + 1):
        lo, hi = [], []
        for i in Z:
            Z[i] = NU["nu"](Z[i]); ds = {t for (_, t) in NU["cohom"](Z[i])}
            lo.append(min(ds)); hi.append(max(ds))
        cl, ch = min(lo) + smax * a, max(hi) + smin * a
        ext_lo.append(cl); ext_hi.append(ch)
        if cl >= 0 and "lo" not in first: first["lo"] = a
        if ch <= 0 and "hi" not in first: first["hi"] = a
        if a % 5 == 0 or a == K or (cl >= 0 and ch <= 0):
            print("  a=%3d  %8s  %8s%s" % (a, cl, ch, "   CERTIFIED BOTH" if cl >= 0 and ch <= 0 else ""), flush=True)
    print("  first a with lo certificate:", first.get("lo"), " hi certificate:", first.get("hi"))
    print("  over 1 <= a <= %d: m(a) + s_max a in [%s, %s], Mx(a) + s_min a in [%s, %s] (bounded offsets = end law for"
          " the simples, hence by Lemma U a bounded-offset envelope for every object, on this window)" % (
              K, min(ext_lo), max(ext_lo), min(ext_hi), max(ext_hi)))


if __name__ == "__main__":
    a = sys.argv[1:]
    plant = "--plant" in a
    a = [x for x in a if not x.startswith("--")]
    if a[0] == "orth":
        for rel in a[1:]:
            orth(rel)
    elif a[0] == "window":
        rel, K = a[1], int(a[2])
        Xs = [tuple(int(v) for v in s.split("-")) for s in a[3:]]
        window(rel, K, Xs, plant)
    elif a[0] == "envelope":
        rel, K = a[1], int(a[2])
        pq = [tuple(int(v) for v in x.split(",")) for x in a[3:5]]
        envelope(rel, K, pq)
