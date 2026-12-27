"""Round 165 toolsmith, answer to the referee: the hypothesis of the direction lemma at the 99 non-returning simples, on the SECOND nu code.

Direction lemma (referee's (b)): X with End X = k, not nu-periodic; if u : nu^p X[-q] -> X has a cone of slope s' and u' : nu^p' X[-q'] -> X one of
slope s (s = q/p != s' = q'/p'), then no v : X -> nu^jp X[-jq] has a cone of slope s', and no v : X -> nu^jp' X[-jq'] one of slope s; and dually.
Hypothesis printed per LNA: certificate in the good direction for BOTH orders, and no return at the pairs used for u, u'.
Prediction printed next to it: 0 certificates in the other direction (one map each; a YES there would refute the lemma or the code).
Engine: rounds/163/theorist_sk.py (own nu, Hom, cone, iso test), fed the opposite string, so that it works over A itself.

usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/toolsmith_direction.py [--Q]      Q or F_32003; exit 0 = as predicted"""
import random
import sys
import time

sys.path.insert(0, "workshop/rounds/165")
Q = "--Q" in sys.argv
from toolsmith_hom import LNAS, load, opposite, seriesOf      # noqa: E402

SK = load("workshop/rounds/163/theorist_sk.py", "theorist_sk", ["x"] + ["--Q"] * Q)
assert (SK["p"] is None) == Q
# pairs (f, g) actually used: the two recorded ones, except the doubled pair where the recorded one has Hom = 0
USE = {name: [v[2], v[3]] for name, v in LNAS.items()}
USE["N_15(8)"] = [(9, 10), (16, 18)]
USE["N_17(6)"] = [(18, 22), (8, 10)]
TRIES = 3


class E:
    def __init__(self, rel):
        self.al, self.n, self.c = SK["A"](opposite(rel)), len(rel) + 2, {}

    def nuS(self, i, k):
        if (i, k) not in self.c:
            self.c[i, k] = SK["simple"](self.al, self.n + 1 - i) if k == 0 else SK["nu"](self.al, self.nuS(i, k - 1))
        return self.c[i, k]

    def ret(self, i, p, q):
        return SK["isiso"](self.al, SK["shift"](self.nuS(i, p), -q), self.nuS(i, 0), random.Random(i))

    def cert(self, i, f, g, back, tries=TRIES, zero=False):
        al, S, W = self.al, self.nuS(i, 0), SK["shift"](self.nuS(i, f[0]), -f[1])
        X, Z = (S, W) if back else (W, S)
        for s in range(tries):
            rng = random.Random(100 * i + s)
            m = SK["hom"](al, X, Z, rng)
            if zero:
                m = {t: 0 * M for t, M in m.items()}
            C = SK["cone"](al, X, Z, m)
            if not C[0] or SK["isiso"](al, SK["shift"](SK["pw"](al, C, g[0]), -g[1]), C, rng):
                return True
        return False


def main():
    fail, tot, t0 = 0, [0, 0, 0, 0], time.time()
    print("field %s; nr = simples with no return at the two pairs used (list); good = into, except out at N_16(7)" % ("Q" if Q else "F_32003"))
    for name, v in LNAS.items():
        e = E(v[0])
        assert seriesOf(v[0]) == v[1]
        f, g = USE[name]
        rets = {pq: [i for i in range(1, e.n + 1) if e.ret(i, *pq)] for pq in {f, g, v[2], v[3]}}
        nr = [i for i in range(1, e.n + 1) if not any(i in r for r in rets.values())]
        good = name == "N_16(7)"
        a = [sum(e.cert(i, x, y, good) for i in nr) for x, y in ((f, g), (g, f))]
        b = [sum(e.cert(i, x, y, not good, 1) for i in nr) for x, y in ((f, g), (g, f))]
        z = sum(e.cert(i, f, g, good, 1, True) for i in nr)
        tot = [x + y for x, y in zip(tot, [len(nr), min(a), sum(b), z])]
        fail += a != [len(nr)] * 2 or any(b) or z
        print("%-12s u %s u' %s | returns %s | nr %d | good direction %d %d | other direction %d %d | planted u = 0: %d" % (
            name, f, g, " ".join("%s:%d" % (k, len(r)) for k, r in sorted(rets.items())), len(nr), *a, *b, z), flush=True)
    print("TOTAL nr %d, both orders certify %d, other direction %d of %d tries, planted zero map %d  (%.0f s)" % (tot[0], tot[1], tot[2], 2 * tot[0], tot[3], time.time() - t0))
    e, nm = E(LNAS["N_15(3)"][0]), "N_15(3)"
    for f, g in (((9, 10), (8, 9)), ((8, 9), (9, 10)), ((8, 9), (18, 20))):
        for back in (False, True):
            ok = [i for i in range(1, 16) if e.cert(i, f, g, back)]
            print("%s reduced pairs f %s cone %s %s: %d/15 %s" % (nm, f, g, "out " if back else "into", len(ok), ok), flush=True)
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
