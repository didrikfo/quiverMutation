"""Round 165 toolsmith: dim Hom(S_i, nu^p S_i[-q+t]) and dim Hom(nu^p S_i[-q], S_i[t]) at the simples of the nine LNAs of F-061 (H-033).

Reading (no Hom system is solved).  Let M(X; v, m) = number of summands P_v in degree m of the minimal complex of projectives of X.
  into:  Hom(nu^p S_i[-q], S_i[t])  = M(nu^p S_i; i, -(q + t))
  out:   Hom(S_i, nu^p S_i[-q + t]) = M(nu^{p-1} S_i; i, t - q),
because nu turns the minimal projective complex of nu^{p-1} S_i into a minimal injective complex of nu^p S_i, whose copies of I_i count
the maps from S_i.  Two nu codes give M: rounds/135/maverick_nu2.py over F_P, P = 2^31 - 1, and rounds/163/theorist_sk.py (the skeptic's)
over Q in exact fractions.  The second code's P_y is the interval [l(y), y], i.e. given a string it works over the OPPOSITE algebra; it is
therefore fed the opposite string here, with vertices read as v -> n + 1 - v, and its whole minimal complexes are compared.  Every run also asserts
  fingerprint  Kupisch series (dims of P_1..P_n; it determines the LNA) of the string and of both engines' algebra = the literal below
  euler        sum_t (-1)^t dim = Euler form <S_i, nu^p S_i[-q]> computed from the Cartan matrix alone, both directions
  solve        the same dims from the linear system for chain maps mod homotopy (hom0 of rounds/163/theorist_cert.py), every t in a window
  return       at a simple with nu^p S_i = S_i[q]: dims are 1 at t = 0 and 0 elsewhere (S_i exceptional)

usage (repo root):
  .venv/bin/python workshop/rounds/165/toolsmith_hom.py table [NAME ..] [--shard k/m] [--nosolve] [--cert]    default: all nine
  .venv/bin/python workshop/rounds/165/toolsmith_hom.py orth                       theorem-forced zeros (Lemma O, E-393)
  .venv/bin/python workshop/rounds/165/toolsmith_hom.py dual [NAME ..]             second engine over A^op, dims must agree
  .venv/bin/python workshop/rounds/165/toolsmith_hom.py plants                     planted errors, each must be caught
  .venv/bin/python workshop/rounds/165/toolsmith_hom.py mult J [NAME ..]           t = 0 dims at (jp, jq), j <= J, and at the reduced pair
  .venv/bin/python workshop/rounds/165/toolsmith_hom.py lines NAME i TRIES         every map f over small fields, where dim Hom > 1
callable: homDims(name, i, p, q) -> (out, into), dicts {t: dim} without zeros.
--cert: also run Theorem C's one-map test (theorist_cert.test) in both directions and say why it fails.
Exit code 0 = all asserts passed (plants: all caught)."""
import random
import sys
import time

import numpy as np
import sympy as sp

from quivermutation.coxeterTables import lnaCartanMatrix


def kupisch(n, r):
    return [min(r, n - i + 1) for i in range(1, n + 1)]


# name: (string, Kupisch series, (p, q) of f, (p', q') of the cone).  Kupisch: formula for N_n(r); by hand from the relations for the other three
LNAS = {
    "N_14(5)": ("555555555000", kupisch(14, 5), (5, 6), (12, 14)),
    "N_15(3)": ("3333333333330", kupisch(15, 3), (16, 18), (18, 20)),
    "N_15(8)": ("8888888000000", kupisch(15, 8), (9, 10), (8, 9)),
    "N_14(7)": ("777777700000", kupisch(14, 7), (7, 8), (9, 10)),
    "N_16(7)": ("77777777700000", kupisch(16, 7), (12, 14), (7, 8)),
    "N_17(6)": ("666666666660000", kupisch(17, 6), (18, 22), (4, 5)),
    "0033440400": ("0033440400", [5, 4, 3, 3, 4, 4, 5, 4, 4, 3, 2, 1], (5, 6), (9, 10)),
    "00334403330": ("00334403330", [5, 4, 3, 3, 4, 4, 4, 3, 3, 3, 3, 2, 1], (5, 6), (7, 8)),
    "0044055000": ("0044055000", [6, 5, 4, 4, 6, 5, 5, 5, 4, 3, 2, 1], (5, 6), (9, 10)),
}
CI = ("N_14(5)", "N_15(3)", "N_15(8)")


def load(path, name, argv):
    old, sys.argv = sys.argv, argv
    ns = {"__name__": name}
    try:
        exec(compile(open(path).read(), name, "exec"), ns)
    finally:
        sys.argv = old
    return ns


TC = load("workshop/rounds/163/theorist_cert.py", "theorist_cert", ["x"])
NU = TC["NU"]
SK = load("workshop/rounds/163/theorist_sk.py", "theorist_sk", ["x", "--Q"])
assert SK["p"] is None, "second engine is not over Q"


def seriesOf(rel):
    """Kupisch series from the string alone (a digit r at place i: the path i -> i + r is zero)"""
    n = len(rel) + 2
    cut = [(i, i + int(c)) for i, c in enumerate(rel, 1) if c != "0"]
    if any(b > n for _, b in cut):
        raise AssertionError("fingerprint: relation leaves the quiver")
    return [min([n + 1] + [b for a, b in cut if a >= i]) - i for i in range(1, n + 1)]


def opposite(rel):
    """string of A^op with vertices renamed v -> n + 1 - v"""
    n = len(rel) + 2
    out = ["0"] * (n - 2)
    for i, c in enumerate(rel, 1):
        if c != "0" and i + int(c) <= n:
            out[n - i - int(c)] = c                           # i -> i + r becomes n+1-i-r -> n+1-i
    return "".join(out)


class Lna:
    def __init__(self, rel, want):
        self.rel, self.n = rel, len(rel) + 2
        self.alg, self.sk = NU["Alg"](rel), SK["A"](opposite(rel))
        C = np.array(lnaCartanMatrix(self.n, tuple(int(c) for c in rel)), dtype=object)     # column i = [P_i]
        seen = {"string": seriesOf(rel), "nu2": [self.alg.U[i] - i + 1 for i in range(1, self.n + 1)],
                "sk": [int(self.sk.ok[1:self.n + 1, self.n + 1 - i].sum()) for i in range(1, self.n + 1)],
                "Cartan": [int(sum(C[:, i])) for i in range(self.n)]}
        for k, s in seen.items():
            assert s == want, "fingerprint: %s gives %s, expected %s" % (k, s, want)
        inv = np.array(sp.Matrix(C.tolist()).inv().tolist(), dtype=object)
        self.K = C.T.dot(inv)                                 # nu on K0: [P_i] -> [I_i]
        self.E = inv.T                                        # <x, y> = x^T C^{-T} y, since <P_a, y> = y_a
        self.pow = {}

    def use(self):
        NU["ALG"], NU["NV"] = self.alg, self.n

    def nuPow(self, i, k):
        """(complex over F_P, complex over Q) of nu^k S_i"""
        self.use()
        for j in range(k + 1):
            if (i, j) not in self.pow:
                self.pow[i, j] = ((NU["minimise"](NU["replace"](NU["stalk"]((i, i)), self.alg)), SK["simple"](self.sk, self.n + 1 - i)) if j == 0
                                  else (NU["nu"](self.pow[i, j - 1][0]), SK["nu"](self.sk, self.pow[i, j - 1][1])))
        return self.pow[i, k]

    def betti(self, i, k):
        X, Y = self.nuPow(i, k)
        a = {(t[0], m): sum(u == t for u in X.T[m]) for m in X.degs() for t in X.T[m]}
        b = {(self.n + 1 - v, m): ts.count(v) for m, ts in Y[0].items() for v in ts}
        assert a == b, "engines differ at S%d, nu^%d" % (i, k)
        return a

    def dims(self, i, p, q, j=None):
        """({t: dim Hom(S_i, nu^p S_j[-q+t])}, {t: dim Hom(nu^p S_j[-q], S_i[t])}), default j = i"""
        j = i if j is None else j
        out = {m + q: c for (v, m), c in self.betti(j, p - 1).items() if v == i}
        into = {-m - q: c for (v, m), c in self.betti(j, p).items() if v == i}
        y = np.array([int(a == j) for a in range(1, self.n + 1)], dtype=object)
        for _ in range(p):
            y = self.K.dot(y)
        y = (-1) ** q * y                                      # [nu^p S_j[-q]]
        for lab, d, chi in (("out", out, self.E[i - 1].dot(y)), ("into", into, y.dot(self.E[:, i - 1]))):
            got = sum((-1) ** (t % 2) * c for t, c in d.items())
            assert got == chi, "euler: S%d (%d,%d) %s gives %s, Cartan matrix %s" % (i, p, q, lab, got, chi)
        return out, into

    def solve(self, i, p, q, out, into):
        """recompute from chain maps mod homotopy on a window one wider than the support (and t = 0)"""
        X = self.nuPow(i, 0)[0]
        W = TC["shift"](self.nuPow(i, p)[0], -q)
        cells = 0
        for lab, d, A, B in (("out", out, X, W), ("into", into, W, X)):
            ts = list(d) + [0]
            for t in range(min(ts) - 1, max(ts) + 2):
                h = TC["hom0"](A, TC["shift"](B, t))[2]
                assert h == d.get(t, 0), "solve: S%d (%d,%d) %s t=%d: system %d, reading %d" % (i, p, q, lab, t, h, d.get(t, 0))
                cells += 1
        return cells

    def returns(self, i, p, q):
        """nu^p S_i ~ S_i[q], by dims of cohomology (a stalk with dim S_i is S_i)"""
        X = self.nuPow(i, p)[0]
        return NU["cohom"](X) == {(i, -q): 1}


_cache = {}


def lna(name):
    if name not in _cache:
        _cache[name] = Lna(*LNAS[name][:2])
    return _cache[name]


def homDims(name, i, p, q):
    return lna(name).dims(i, p, q)


def fmt(d):
    return "{" + " ".join("%d:%d" % (t, d[t]) for t in sorted(d)) + "}"


def table(names, shard, solve, cert):
    k, m = shard
    total = nonret = cells = work = 0
    zero = {}
    for name in names:
        rel, _, f1, f2 = LNAS[name]
        A = lna(name)
        todo = [i for i in range(1, A.n + 1) if (work + i - 1) % m == k]
        work += A.n
        t0 = time.time()
        print("== %s %s n=%d dims P %s" % (name, rel, A.n, ",".join(map(str, LNAS[name][1]))))
        for i in todo:
            total += 1
            ret = [f for f in (f1, f2) if A.returns(i, *f)]
            nonret += not ret
            row = []
            for a, (f, g) in enumerate(((f1, f2), (f2, f1))):
                out, into = A.dims(i, *f)
                if f in ret:
                    assert out == into == {0: 1}, "return: S%d %s %s" % (i, out, into)
                if solve:
                    cells += A.solve(i, *f, out, into)
                why = ["", ""]
                if cert:
                    A.use()
                    for b, (back, d) in enumerate(((True, out), (False, into))):
                        yes, h, _, _ = TC["test"](A.nuPow(i, 0)[0], f, g, random.Random(1), back=back)
                        assert h == d.get(0, 0), "cert: dim Hom"
                        why[b] = "YES" if yes else "NO(Hom=0)" if h == 0 else "NO(cone)" if h == 1 else "no f found(dim %d)" % h
                        c = (name, "f" if a == 0 else "f'", "out" if b == 0 else "into", why[b])
                        zero[c] = zero.get(c, 0) + (not ret)
                row.append("%s S->nu^p %d %s%s | nu^p->S %d %s%s" % (f, out.get(0, 0), fmt(out), " " + why[0] if cert else "", into.get(0, 0), fmt(into), " " + why[1] if cert else ""))
                for lab, d in (("out", out), ("into", into)):
                    key = (name, "f" if a == 0 else "f'", lab, "dim %d" % d.get(0, 0))
                    zero[key] = zero.get(key, 0) + (not ret)
            print("S%-2d %s  %s" % (i, "ret%s" % (ret[0],) if ret else "-", "  ||  ".join(row)), flush=True)
        print("   %d simples, %.0f s" % (len(todo), time.time() - t0))
    print("SUMMARY over non-returning simples")
    for name in names:
        for a, f in (("f", LNAS[name][2]), ("f'", LNAS[name][3])):
            for lab in ("out", "into"):
                print("  %-12s %-8s %-4s %s" % (name, f, lab, "  ".join("%s: %d" % (c[3], v) for c, v in sorted(zero.items()) if c[:3] == (name, a, lab) and v)))
    print("simples %d, non-returning %d; system-vs-reading cells %d, 0 mismatches; fingerprint, euler, two engines: ok" % (total, nonret, cells))
    return 0


def orth():
    """Lemma O (E-393): nu-periodic objects of different slopes have no maps in any degree, whatever power of nu is applied"""
    tot = bad = same = 0
    for name, (_, _, f1, f2) in LNAS.items():
        A = lna(name)
        R = {f: [i for i in range(1, A.n + 1) if A.returns(i, *f)] for f in (f1, f2)}
        print("%-12s returning simples: %s" % (name, "; ".join("%s %s" % (f, v) for f, v in R.items())))
        for f, g in ((f1, f2), (f2, f1)):
            for i in R[f]:
                for j in R[g]:
                    for p in range(1, g[0] + 1):
                        out, into = A.dims(i, p, 0, j)
                        tot += 1
                        bad += bool(out or into)
                for j in R[f]:                                 # the same reading must not be zero for lack of trying
                    same += any(any(A.dims(i, p, 0, j)) for p in range(1, f[0] + 1))
    print("cross-slope (S_i, nu^p S_j): %d cases, nonzero in some degree: %d (must be 0); same-slope pairs with a nonzero Hom: %d" % (tot, bad, same))
    return 0 if tot and not bad and same else 1


def dual(names):
    """second engine on the string itself (= over A^op): D gives Hom_{A^op}(S, nu^p S[m]) = Hom_A(S, nu^p S[m]), so the dims must agree"""
    n = 0
    for name in names:
        rel, _, f1, f2 = LNAS[name]
        A, B = lna(name), SK["A"](rel)
        for i in range(1, A.n + 1):
            X = SK["simple"](B, i)
            for k in range(1, max(f1[0], f2[0]) + 1):
                Y = SK["nu"](B, X)
                got = tuple({s * m: ts.count(i) for m, ts in Z[0].items() if i in ts} for s, Z in ((1, X), (-1, Y)))
                assert got == A.dims(i, k, 0), (name, i, k, got, A.dims(i, k, 0))
                n, X = n + 1, Y
    print("A^op against A: %d (S_i, k), both directions, all degrees: 0 differ" % n)
    return 0


def plants():
    res = []

    def expect(label, tag, fn):
        try:
            fn()
            got = "NOT CAUGHT"
        except AssertionError as e:
            got = str(e) or "engine's own assert"
        ok = tag in got if tag else got != "NOT CAUGHT"
        res.append(ok)
        return ok, got

    # (a) every one-digit misspelling that is another algebra
    for name, (rel, want, _, _) in LNAS.items():
        miss = distinct = same = 0
        for k in range(len(rel)):
            for c in "023456789":
                r2 = rel[:k] + c + rel[k + 1:]
                if c == rel[k]:
                    continue
                try:
                    if seriesOf(r2) == want:
                        same += 1                               # redundant relation: the same algebra
                        continue
                except AssertionError:
                    pass
                distinct += 1
                miss += not expect(name, "fingerprint", lambda: Lna(r2, want))[0]
        print("misspelling %-12s other algebras (or illegal) %d, not refused %d; same algebra under another string %d" % (name, distinct, miss, same))
    # (b) the two strings E-406 ran by mistake
    for name, r2 in (("N_16(7)", "66666666666000"), ("N_17(6)", "777777777000000")):
        print("E-406 string %s as %s:" % (r2, name), expect(name, "fingerprint", lambda: Lna(r2, LNAS[name][1])))
    # (c) wrong nu in the first engine, second engine switched off.  trunc, long, kup die in that engine's own asserts (they say nothing about
    # the checks here); id (nu := identity, a genuine functor) passes them and must be caught by the Cartan matrix
    def alone(A):
        def betti(i, k):
            X = A.nuPow(i, k)[0]
            return {(t[0], m): sum(u == t for u in X.T[m]) for m in X.degs() for t in X.T[m]}
        return betti
    for plant, tag in (("trunc", None), ("long", None), ("kup", None), ("id", "euler")):
        n = 0
        for name, (rel, want, f1, f2) in LNAS.items():
            A = Lna(rel, want)
            A.betti = alone(A)
            NU["PLANT"] = plant
            try:
                n += expect(name, tag, lambda: [A.dims(i, *f1) for i in range(1, A.n + 1)])[0]
            finally:
                NU["PLANT"] = False
        print("nu plant %-5s: caught by %s at %d/9" % (plant, tag or "the engine itself", n))
    # (c') one spurious cancelling pair P_i in degrees m, m + 1 (a complex not minimised): invisible to Euler, must be caught by the system
    n = 0
    for name, (rel, want, f1, f2) in LNAS.items():
        A = Lna(rel, want)
        good = alone(A)

        def padded(i, k):
            b = dict(good(i, k))
            m = min(m for _, m in b)
            for d in (m, m + 1):
                b[i, d] = b.get((i, d), 0) + 1
            return b
        A.betti = padded
        n += expect(name, "solve", lambda: [A.solve(i, *f1, *A.dims(i, *f1)) for i in range(1, A.n + 1)])[0]
    print("pair plant    : passes euler, caught by solve at %d/9" % n)
    # (d) the reading taken at the wrong power (nu^p for nu^{p-1}), and (e) q shifted by 2, which the Euler form cannot see
    for lab, tag in (("power", "euler"), ("q+2", "solve")):
        n = 0
        for name, (rel, want, f1, f2) in LNAS.items():
            A = lna(name)

            def bad():
                for i in range(1, A.n + 1):
                    if lab == "power":
                        out, into = A.dims(i, f1[0] + 1, f1[1])
                        good = A.dims(i, *f1)
                        chi = [sum((-1) ** (t % 2) * c for t, c in d.items()) for d in (out, good[0])]
                        assert chi[0] == chi[1], "euler: %s" % chi
                    else:
                        out, into = A.dims(i, f1[0], f1[1] + 2)
                        A.solve(i, *f1, out, into)
            n += expect(name, tag, bad)[0]
        print("reading plant %-5s: caught by %s at %d/9" % (lab, tag, n))
    print("plants caught: %d/%d" % (sum(res), len(res)))
    return 0 if all(res) else 1


def mult(J, names):
    for name in names:
        _, _, f1, f2 = LNAS[name]
        A = lna(name)
        for f in (f1, f2):
            g = int(np.gcd(*f))
            js = ([(f[0] // g, f[1] // g)] if g > 1 else []) + [(j * f[0], j * f[1]) for j in range(1, J + 1)]
            keep = [i for i in range(1, A.n + 1) if not A.returns(i, *f1) and not A.returns(i, *f2)]
            for lab, w in (("S->", 0), ("->S", 1)):
                D = {pq: [A.dims(i, *pq)[w].get(0, 0) for i in keep] for pq in js}
                print("%-12s %-3s non-returning S_i, i = %s" % (name, lab, ",".join(map(str, keep))))
                for pq, v in D.items():
                    print("     (%d,%d) %s" % (*pq, " ".join(map(str, v))), flush=True)
    return 0


def lines(name, i, tries):
    """S_i -> nu^p S_i[-q] for (p, q) = (p', q') of LNAS: over F_2, F_3, F_5 random cocycles hit every class of H^0 Hom w.h.p.; 'terms differ' is
    an exact NO for that f.  Then the same call at a simple where the certificate holds in the other direction, as a check that it can say YES"""
    rel, _, f2, f1 = LNAS[name]
    for pr in (2, 3, 5):
        for back in (True, False):
            NU["P"] = pr
            try:
                A = NU["Alg"](rel)
                NU["ALG"], NU["NV"] = A, A.n
                X = NU["minimise"](NU["replace"](NU["stalk"]((i, i)), A))
                rng, tally = random.Random(pr), {}
                for _ in range(tries):
                    _, h, _, why = TC["test"](X, f1, f2, rng, back=back)
                    k = "dim Hom %d: %s" % (h, why.split(",")[0].split(" (")[0])
                    tally[k] = tally.get(k, 0) + 1
            finally:
                NU["P"] = 2 ** 31 - 1
            print("%s S%d F_%d %s f %s: %s" % (name, i, pr, "S->nu^p" if back else "nu^p->S", f1, tally), flush=True)
    return 0


def main(a):
    shard = (0, 1)
    if "--shard" in a:
        i = a.index("--shard")
        shard = tuple(map(int, a[i + 1].split("/")))
        del a[i:i + 2]
    solve, cert = "--nosolve" not in a, "--cert" in a
    a = [x for x in a if x not in ("--nosolve", "--cert")]
    mode, rest = a[0], a[1:]
    if mode == "table":
        return table(rest or list(LNAS), shard, solve, cert)
    if mode == "dual":
        return dual(rest or list(LNAS))
    if mode == "orth":
        return orth()
    if mode == "lines":
        return lines(rest[0], int(rest[1]), int(rest[2]))
    if mode == "plants":
        return plants()
    if mode == "mult":
        return mult(int(rest[0]), rest[1:] or list(LNAS))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
