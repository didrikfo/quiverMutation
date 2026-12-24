"""Round 162 toolsmith: K0 check for the certificate form of Lemma U (H-033).

Certificate form: a triangle S -> nu^p S[-q] -> C with C nu-periodic of the other slope, nu^p' C ~ C[q'].
nu acts on K0 by N = C^T C^-1 = -Phi (N[P_i] = [I_i]), so at K0 it needs
        F'F [S] = 0,   F = (-1)^q N^p - 1,   F' = (-1)^q' N^p' - 1.
In Phi: (-1)^q N^p = (-1)^(q-p) Phi^p, i.e. tau^p ~ [q-p].  Only the PARITY of q - p is visible.

All arithmetic is exact (Python integers).  Exit code 0 = every simple killed, 1 = some simple not killed,
2 = the calibration failed (a recorded returner is not returned by N): wrong algebra, wrong convention or wrong (p, q).

usage (repo root):
  .venv/bin/python workshop/rounds/162/toolsmith_k0cert.py check NAME p,q p',q' [--calib i-j:p,q ...]
  .venv/bin/python workshop/rounds/162/toolsmith_k0cert.py six | controls | unique | scan N
NAME is a digit string (n - 2 digits) or n:r for N_n(r) = kA_n/rad^r."""
import math
import sys
import numpy as np
import sympy as sp
from quivermutation import nakayama
from quivermutation.coxeterTables import lnaCartanMatrix

x = sp.symbols("x")
# (name, n:r or string, families (p, q) in nu, recorded returners {(p,q): intervals}); sources E-375, E-391, E-393;
# intervals from rounds/145/maverick_tau_*.out, 154/maverick_tau_N167_84.out, 154/maverick.md item 6
TAU = {"N_14(7)": "145/maverick_tau_N147_63.out", "N_16(7)": "154/maverick_tau_N167_84.out",
       "N_17(6)": "145/maverick_tau_N176_36.out", "0033440400": "145/maverick_tau_0033440400_90.out",
       "00334403330": "145/maverick_tau_00334403330_35.out"}
SIX = [("N_14(7)", "14:7", (7, 8), (9, 10)), ("N_16(7)", "16:7", (12, 14), (7, 8)), ("N_17(6)", "17:6", (4, 5), (18, 22)),
       ("0033440400", "0033440400", (5, 6), (9, 10)), ("00334403330", "00334403330", (5, 6), (7, 8)),
       ("0044055000", "0044055000", (5, 6), (9, 10))]
CI = [("N_15(3)", "15:3", (16, 18), (18, 20)), ("N_15(8)", "15:8", (9, 10), (8, 9)), ("N_14(5)", "14:5", (5, 6), (12, 14)),
      ("N_14(4)", "14:4", (11, 13), (12, 14)), ("N_14(6)", "14:6", (11, 13), (12, 14))]


def relOf(name):
    if ":" in name:
        n, r = map(int, name.split(":"))
        return [r] * (n - r) + [0] * (r - 2)
    return [int(c) for c in name]


class K0:
    def __init__(self, rel):
        self.rel, self.n = rel, len(rel) + 2
        for start, arrows in enumerate(rel, 1):          # a relation past the last vertex is a typo, not an algebra
            if arrows and start + arrows > self.n:
                raise ValueError("relation %d+%d leaves the quiver (n = %d): %s" % (start, arrows, self.n, rel))
        C = sp.Matrix(lnaCartanMatrix(self.n, tuple(rel)))   # column i = [P_i]
        self.N = np.array((C.T * C.inv()).tolist(), dtype=object)
        self.I = np.array(sp.eye(self.n).tolist(), dtype=object)
        self.pw = [self.I]
        self.fac = sp.factor_list(sp.Matrix((-self.N).tolist()).charpoly(x).as_expr())[1]

    def factor(self, p, q):
        while len(self.pw) <= p:
            self.pw.append(self.pw[-1].dot(self.N))
        return (-1) ** (q % 2) * self.pw[p] - self.I

    def indices(self):
        """[(cyclotomic index of Phi or None, multiplicity)]"""
        out = []
        for f, m in self.fac:
            P = sp.Poly(f, x)
            idx = None
            if P.is_cyclotomic:
                idx = next(k for k in range(1, 400) if sp.totient(k) == P.degree() and sp.cyclotomic_poly(k, x) == P.as_expr())
            out.append((idx, m))
        return sorted(out, key=lambda t: (t[0] is None, t[0] or 0))


def zeroCols(M):
    return [j + 1 for j in range(M.shape[1]) if not any(M[:, j])]


def recorded(name):
    if name == "0044055000":
        return {(9, 10): [(2, 4), (6, 9)], (5, 6): [(1, 5), (5, 10), (10, 12)]}
    out = {}
    for line in open("workshop/rounds/" + TAU[name]):
        if line.startswith("  returns ("):
            i, j = map(int, line.split("(")[1].split(")")[0].split(","))
            p, q = map(int, line.split("(p,q) = (")[1].split(")")[0].split(","))
            out.setdefault((p, q), []).append((i, j))
    return out


def calibrate(k, rows):
    """N^p[U] = (-1)^q [U] on recorded returners; (good, total)"""
    good = total = 0
    for (p, q), ivs in rows.items():
        F = k.factor(p, q)
        for i, j in ivs:
            v = np.array([1 if i <= t <= j else 0 for t in range(1, k.n + 1)], dtype=object)
            total += 1
            good += not any(F.dot(v))
    return good, total


def verdict(k, f1, f2):
    A, B = k.factor(*f1), k.factor(*f2)
    both = zeroCols(B.dot(A))
    return both, zeroCols(A), zeroCols(B)


def show(label, k, f1, f2, calib=None):
    both, a, b = verdict(k, f1, f2)
    miss = [i for i in range(1, k.n + 1) if i not in both]
    cal = ""
    if calib is not None:
        g, t = calibrate(k, calib)
        cal = " calib %d/%d" % (g, t)
    print("%-13s n=%d Phi-indices %s | %s x %s%s | product kills %d/%d%s | F alone %s | F' alone %s" % (
        label, k.n, " ".join(("%s^%d" % (i, m) if m > 1 else str(i)) if i else "noncyc" for i, m in k.indices()), f1, f2, cal,
        len(both), k.n, "" if not miss else " MISSED " + ",".join(map(str, miss)), a or "-", b or "-"))
    bad = calib is not None and g != t
    return 2 if bad else (0 if not miss else 1)


def minimalPairs(k, top):
    """all pairs {(p, s), (p', s')}, p <= p' <= top, s = parity of q - p (tau^p ~ [s]), whose product is 0 on K0 and which
    are minimal: neither factor alone is 0 on K0 and no pair with (p1 | p, p1' | p') different from it also works"""
    idx = [i for i, _ in k.indices()]
    if None in idx:
        return None
    # Phi has finite order here (checked), hence is semisimple: kernel of Phi^p - (-1)^s = sum of the index-i pieces, zeta_i^p = (-1)^s
    L = int(math.lcm(*idx))
    assert (k.factor(L, L % 2) == 0).all(), "Phi not semisimple"
    cover = {(p, s): frozenset(i for i in idx if (p % i == 0 if s == 0 else (2 * p) % i == 0 and p % i)) for p in range(1, top + 1) for s in (0, 1)}
    full = frozenset(idx)
    ok = [(a, b) for a in cover for b in cover if a <= b and cover[a] | cover[b] == full and cover[a] != full and cover[b] != full]
    s = set(ok)

    def dominated(a, b):
        for c, d in s:
            if (c, d) != (a, b) and any(u[0] % c[0] == 0 and v[0] % d[0] == 0 for u, v in ((a, b), (b, a))):
                return True
        return False
    return ok, [t for t in ok if not dominated(*t)]


def main(argv):
    mode = argv[0]
    if mode == "check":
        k = K0(relOf(argv[1]))
        f = [tuple(map(int, a.split(","))) for a in argv[2:4]]
        cal = None
        if "--calib" in argv:
            cal = {}
            for a in argv[argv.index("--calib") + 1:]:
                iv, pq = a.split(":")
                cal.setdefault(tuple(map(int, pq.split(","))), []).append(tuple(map(int, iv.split("-"))))
        return show(argv[1], k, f[0], f[1], cal)
    if mode == "six":
        return max(show(name, K0(relOf(s)), a, b, recorded(name)) for name, s, a, b in SIX)
    if mode == "controls":
        res = []

        def expect(label, want, got):
            res.append(want == got)
            print("   -> %s: exit %d, expected %d  %s" % (label, got, want, "ok" if want == got else "*** WRONG ***"))
        print("YES controls (CI types, E-399)")
        for name, s, a, b in CI:
            expect(name, 0, show(name, K0(relOf(s)), a, b))
        print("NO controls: noncyclotomic Phi, so not all of K0 is killed (none of it at N_16(8), where chi is irreducible)")
        for s in ("16:8", "30302"):
            expect(s, 1, show(s, K0(relOf(s)), (7, 8), (9, 10)))
        print("NO controls: planted parity error q -> q + 1 in either family, and one factor used twice")
        for name, s, a, b in SIX:
            k = K0(relOf(s))
            for lab, u, v in (("flip 1", (a[0], a[1] + 1), b), ("flip 2", a, (b[0], b[1] + 1)), ("1 twice", a, a), ("2 twice", b, b)):
                expect(name + " " + lab, 1, show(name, k, u, v))
        print("NO controls: half period where q/p is not reduced (slope is right, certificate length too short)")
        for name, s, u, v in (("N_16(7)", "16:7", (6, 7), (7, 8)), ("N_17(6)", "17:6", (4, 5), (9, 11))):
            expect(name + " half", 1, show(name, K0(relOf(s)), u, v))
        print("planted wrong algebra (the strings of rounds/161/scholar_k0.py for N_16(7), N_17(6)): must not pass")
        for name, s, a, b in (("N_16(7)", "66666666666000", (12, 14), (7, 8)), ("N_17(6)", "777777777000000", (4, 5), (18, 22))):
            try:
                expect(name + " as " + s, 2, show(s, K0(relOf(s)), a, b, recorded(name)))
            except ValueError as e:
                print("   -> refused:", e)
                res.append(True)
        print("controls as expected: %d/%d" % (sum(res), len(res)))
        return 0 if all(res) else 1
    if mode == "unique":
        for name, s, a, b in SIX + CI:
            k = K0(relOf(s))
            ok, mn = minimalPairs(k, 40)
            tot = 80 * 81 // 2
            rec = tuple(sorted(((a[0], (a[1] - a[0]) % 2), (b[0], (b[1] - b[0]) % 2))))
            print("%-12s pairs (p, s), p <= 40: %d of %d pass; minimal: %s; recorded %s %s" % (
                name, len(ok), tot, " ".join("%s+%s" % t for t in mn), rec, "IS minimal" if rec in mn else "passes, not minimal" if rec in ok else "FAILS"))
        return 0
    if mode == "scan":
        n = int(argv[1])
        tally, ex = {}, {}
        for rel in nakayama.allRelationLengths(n):
            rel = list(rel)
            k = K0(rel)
            idx = [i for i, _ in k.indices()]
            if None in idx:
                key = "noncyclotomic: NO for every pair"
            else:
                L = int(math.lcm(2, *idx))             # even, so N^L = Phi^L is unipotent
                U = k.factor(L, 0)
                # some pair kills all of K0 iff U^2 = 0 (every Jordan block of Phi has size <= 2): take p = L, p' = 2L;
                # conversely each factor is a polynomial in Phi with simple roots, so it lowers a block by at most 1
                if (U != 0).any():
                    V, b = U, 1                        # b = largest Jordan block
                    while (V != 0).any():
                        V, b = V.dot(U), b + 1
                    key = "cyclotomic, infinite order, largest block %d: %s" % (b, "some pair passes" if b <= 2 else "NO for every pair")
                    if b > 2:                          # ker(FF') is inside ker(U^2) for every pair
                        print("NO for every pair: %s block %d indices %s; simples some pair can kill: at most %d/%d" % (
                            "".join(map(str, rel)), b, " ".join("%d^%d" % t for t in k.indices()), len(zeroCols(U.dot(U))), n))
                else:
                    M = [i for i in idx if not any(j != i and j % i == 0 for j in idx)]
                    key = "finite order, %d maximal indices" % len(M)
            tally[key] = tally.get(key, 0) + 1
            ex.setdefault(key, "".join(map(str, rel)))
        for key in sorted(tally):
            print("n=%d %-66s %6d  e.g. %s" % (n, key, tally[key], ex[key]))
        return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
