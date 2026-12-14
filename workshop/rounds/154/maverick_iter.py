"""Round 154 maverick: iterate nu on chosen uniserials of one LNA and print EVERY k <= K with a stalk return
nu^k X ~ X[s] (maverick_tau.py lists only rows returning at k = m exactly; this lists all k).
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/154/maverick_iter.py REL K a-e [a-e ...] [--prime p]
"""
import sys, time

src = open("workshop/rounds/135/maverick_nu2.py").read().split("\nif __name__ == '__main__':")[0]
NU = {}
exec(compile(src, "maverick_nu2", "exec"), NU)

a = sys.argv[1:]
if "--prime" in a:
    i = a.index("--prime"); NU["P"] = int(a[i + 1]); del a[i:i + 2]
rel, K = a[0], int(a[1])
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n
print("REL", rel, "P", NU["P"], "K", K, flush=True)
for w in a[2:]:
    iv = tuple(int(x) for x in w.split("-")); t0 = time.time()
    X = NU["minimise"](NU["replace"](NU["stalk"](iv), alg)); NU["check"](X)
    rs = []
    for k in range(1, K + 1):
        X = NU["nu"](X); H = NU["cohom"](X)
        ts = {t for (_, t) in H}
        if len(ts) == 1 and H == {(v, list(ts)[0]): 1 for v in range(iv[0], iv[1] + 1)}:
            rs.append((k, -list(ts)[0]))
    print("  U%d-%d returns (k, s): %s  (%.0f s)" % (iv[0], iv[1], rs, time.time() - t0), flush=True)
