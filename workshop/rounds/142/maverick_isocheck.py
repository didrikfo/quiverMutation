"""Round 142 maverick: upgrade maverick_tau's dimension-vector stalk test to an isomorphism test.

maverick_tau (r138) calls nu^k X "the uniserial [a,e] in degree t" when H(nu^k X) has dimension 1 at each vertex of
[a,e] in one degree t.  A decomposable module such as [a,c] + [c+1,e] has the same dimension vector (E-353's
caveat).  Here nu^k X is a MINIMAL perfect complex (maverick_nu2.minimise), so if its cohomology is a module H in
degree t it is the minimal projective resolution of H shifted, hence: H is the uniserial [a,e] iff no term sits in
degree > t and the degree-t term is the single projective P_a (projective cover of H).
For every uniserial X and k <= m, every dimension-vector stalk hit is re-tested this way.
Control (must say NO): stalks of decomposable modules [a,c] + [c+1,e] with interval dimension vector, for every
a <= c < e in a projective; positive control: stalks of the uniserials themselves.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/142/maverick_isocheck.py REL m [--prime p]
"""
import sys, time

src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)


def is_uniserial_stalk(Y, H, iv):
    ts = {t for (_, t) in H}
    if len(ts) != 1: return False
    t = ts.pop()
    if any(k > t for k in Y.degs()): return False
    return len(Y.T.get(t, [])) == 1 and Y.T[t][0][0] == iv[0]


def main():
    a = sys.argv[1:]
    if "--prime" in a:
        i = a.index("--prime"); NU["P"] = int(a[i + 1]); del a[i:i + 2]
    rel, m = a[0], int(a[1])
    alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    n, U = alg.n, alg.U
    unis = [(x, e) for x in range(1, n + 1) for e in range(x, U[x] + 1)]
    uset = set(unis)
    print("REL", rel, "n", n, "P", NU["P"], "m", m, flush=True)
    # controls
    pos = neg = negfail = 0
    for iv in unis:
        Y = NU["minimise"](NU["replace"](NU["stalk"](iv), alg)); H = NU["cohom"](Y)
        pos += is_uniserial_stalk(Y, H, iv)
        for c in range(iv[0], iv[1]):
            J = NU["Cx"](); J.T[0] = [(iv[0], c), (c + 1, iv[1])]
            Y = NU["minimise"](NU["replace"](J, alg)); H = NU["cohom"](Y)
            assert H == {(v, 0): 1 for v in range(iv[0], iv[1] + 1)}
            neg += 1; negfail += (not is_uniserial_stalk(Y, H, iv))
    print(f"controls: uniserial stalks accepted {pos} of {len(unis)}; decomposable [a,c]+[c+1,e] rejected {negfail} of {neg}", flush=True)
    t0 = time.time(); hits = ok = 0; bad = []
    for iv in unis:
        X = NU["minimise"](NU["replace"](NU["stalk"](iv), alg))
        for k in range(1, m + 1):
            X = NU["nu"](X); H = NU["cohom"](X)
            ts = {t for (_, t) in H}
            if len(ts) == 1 and all(c == 1 for c in H.values()):
                vs = sorted(v for (v, _) in H)
                if vs == list(range(vs[0], vs[-1] + 1)) and (vs[0], vs[-1]) in uset:
                    hits += 1
                    if is_uniserial_stalk(X, H, (vs[0], vs[-1])): ok += 1
                    else: bad.append((iv, k, (vs[0], vs[-1])))
    print(f"dimension-vector stalk hits (returns and links) {hits}; isomorphic to the uniserial {ok}; not {len(bad)}",
          bad[:10], f"{time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
