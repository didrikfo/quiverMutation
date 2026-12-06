"""Round 147 maverick: O-weak return check to k = m and the "width law" for mixed uniserials (prereg: maverick_prereg.md).

run  REL m [--prime p] : iterate nu (rounds/135 maverick_nu2) on every uniserial X = [a, e] of the LNA REL to k = m;
       print one line per uniserial: label (D / O / x from rounds/145 maverick_one_REL.out), p0, eps, then for every
       k the triple smin,smax,tot (shift s = -t over degrees t with H^t(nu^k X) != 0; tot = total cohomology dim)
       and the list of returns (k, q) (nu^k X ~ X[q]: one degree, dimension vector of X).
ana  FILE  [--plant=swap] : P1 (returns of O-only rows) and P2 (end increments at the two family rates, width growth).
       The rates are read from the D rows' first returns in the same file (fast = larger q/k), not typed in.
       --plant=swap exchanges the two rates (a wrong law; it must fail).
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/147/maverick_spread.py run 777777700000 126 > out
"""
import sys, re, time
from fractions import Fraction as F


def run(rel, m, prime=None):
    src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
    NU = {}
    exec(compile(src, "maverick_nu2", "exec"), NU)
    if prime: NU["P"] = prime
    lab = {}
    for l in open(f"workshop/rounds/145/maverick_one_{rel}.out"):
        g = re.search(r'\[(\d+)-(\d+)\] p0=(\d+) eps=([+-]1)\s+D:(\w) L2:\w O:(\w)', l)
        if g:
            a, e, p0, eps, d, o = g.groups()
            lab[(int(a), int(e))] = ("D" if d == "Y" else "O" if o == "Y" else "x", int(p0), eps)
    alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
    n, U = alg.n, alg.U
    print("REL", rel, "n", n, "P", NU["P"], "m", m, flush=True)
    t0 = time.time()
    for iv in [(x, e) for x in range(1, n + 1) for e in range(x, U[x] + 1)]:
        X = NU["minimise"](NU["replace"](NU["stalk"](iv), alg)); NU["check"](X)
        row, rets = [], []
        for k in range(1, m + 1):
            X = NU["nu"](X)
            H = NU["cohom"](X)
            ss = [-t for (_, t) in H]
            row.append(f"{min(ss)},{max(ss)},{sum(H.values())}")
            ts = {t for (_, t) in H}
            if len(ts) == 1 and H == {(v, list(ts)[0]): 1 for v in range(iv[0], iv[1] + 1)}:
                rets.append((k, -list(ts)[0]))
        L, p0, eps = lab[iv]
        print(f"U{iv[0]}-{iv[1]} {L} p0={p0} eps={eps} ret={rets} | " + " ".join(row), flush=True)
    print(f"done {time.time()-t0:.0f}s", flush=True)


def ana(fn, swap=False):
    rows = []
    for l in open(fn):
        if not l.startswith("U"):
            if l.startswith("REL"): head = l.split(); m = int(head[head.index("m") + 1])
            continue
        a, b = l.split(" | ")
        name, L, p0, eps, = a.split()[:4]
        rets = eval(a.split("ret=")[1])
        tr = [tuple(map(int, x.split(","))) for x in b.split()]
        rows.append((name, L, int(p0[3:]), rets, tr))
    print(f"{fn}: {len(rows)} uniserials, m = {m}")
    # family rates from D rows' first returns
    fams = sorted({r[3][0] for r in rows if r[1] == "D" and r[3]}, key=lambda kq: F(kq[1], kq[0]))
    fams = sorted({(k, q) for (k, q) in fams}, key=lambda kq: F(kq[1], kq[0]))
    rate = {}
    for k, q in fams: rate.setdefault(F(q, k), (k, q))
    rs = sorted(rate)
    slow, fast = rate[rs[0]], rate[rs[-1]]
    if swap: slow, fast = fast, slow
    print("family first returns (k, q) from D rows:", [rate[r] for r in rs], "fast", fast, "slow", slow,
          "(SWAPPED: planted wrong law)" if swap else "")
    # P1
    for L in ("D", "O", "x"):
        R = [r for r in rows if r[1] == L]
        if not R: continue
        nret = sum(1 for r in R if r[3])
        atm = sum(1 for r in R if r[3] and r[3][-1][0] == m)
        qs = sorted({r[3][-1] for r in R if r[3]})
        print(f"P1 {L}: {len(R)} rows, {nret} return at some k <= m, {atm} at k = m, last returns {qs}")
    # P2: for k >= m/2 - fast/slow period, exact increments
    lo = m // 2
    (kf, qf), (ks, qs_) = fast, slow
    P = m // 2
    rf, rsl = F(qf, kf), F(qs_, ks)
    print(f"P2: test window k in [{lo}, m]; smax(k+{kf})-smax(k) = {qf}, smin(k+{ks})-smin(k) = {qs_};"
          f" per {P}: smax +{rf*P}, smin +{rsl*P}, width +{(rf-rsl)*P}")
    for L in ("O", "x", "D"):
        R = [r for r in rows if r[1] == L]
        if not R: continue
        ok_max = ok_min = tot_max = tot_min = 0; wd = {}; allok = 0; bounded = 0
        for name, _, p0, rets, tr in R:
            T = {k + 1: v for k, v in enumerate(tr)}
            a = sum(T[k + kf][1] - T[k][1] == qf for k in range(lo, m - kf + 1)); ok_max += a; tot_max += m - kf - lo + 1
            b = sum(T[k + ks][0] - T[k][0] == qs_ for k in range(lo, m - ks + 1)); ok_min += b; tot_min += m - ks - lo + 1
            allok += (a == m - kf - lo + 1 and b == m - ks - lo + 1)
            d = (T[m][1] - T[m][0]) - (T[m - P][1] - T[m - P][0]); wd[d] = wd.get(d, 0) + 1
            ws = [T[k][1] - T[k][0] for k in range(lo, m + 1)]
            bounded += (max(ws) <= max(T[k][1] - T[k][0] for k in range(1, lo + 1)))
        print(f"P2 {L}: {len(R)} rows; smax increments OK {ok_max}/{tot_max}, smin OK {ok_min}/{tot_min};"
              f" rows with all OK {allok}/{len(R)}; width(m)-width(m-{P}) histogram {dict(sorted(wd.items()))};"
              f" rows whose width on [m/2,m] stays within its range on [1,m/2]: {bounded}")
    # k0: least k from which both end laws hold to m (non-D rows)
    h = {}
    for name, L, p0, rets, tr in rows:
        if L == "D": continue
        T = {k + 1: v for k, v in enumerate(tr)}
        bad = [k for k in range(1, m - kf + 1) if T[k + kf][1] - T[k][1] != qf] + \
              [k for k in range(1, m - ks + 1) if T[k + ks][0] - T[k][0] != qs_]
        k0 = max(bad) + 1 if bad else 1; h[k0] = h.get(k0, 0) + 1
    print("k0 histogram (mixed rows; law holds for all k >= k0 up to m):", dict(sorted(h.items())))
    # per-row detail for mixed rows: width at k = P/4 steps, tot cohomology
    for name, L, p0, rets, tr in rows:
        if L == "D": continue
        pts = [P // 2, P, 3 * P // 2, 2 * P]
        print("  ", name, L, "w@", pts, [tr[k - 1][1] - tr[k - 1][0] for k in pts if k <= m],
              "tot", [tr[k - 1][2] for k in pts if k <= m])


if __name__ == "__main__":
    a = sys.argv[1:]
    prime = None
    if "--prime" in a:
        i = a.index("--prime"); prime = int(a[i + 1]); del a[i:i + 2]
    if a[0] == "run": run(a[1], int(a[2]), prime)
    else: ana(a[1], "--plant=swap" in a)
