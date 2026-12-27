"""Round 165 theorist (revision): how far does Proposition P + (R) reach?  Reads theorist_scan.py output (run WITHOUT --first).
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_cover.py count FILE..   # simples / algebras with a pair-case map of fixed class
                   ... theorist_cover.py retry FILE..   # ->S maps, slope of the law, fixed class, cone reported as not returning: 6 fresh maps each, p2 = K0 period and twice it
                   ... theorist_cover.py f061           # Hom^*(T S, S), Hom^*(S, T S) at the nine F-061 algebras, T = either recorded pair or its double
Columns of count: non-returning simples; with a pair-case fixed-class map; algebras; covered at every simple; certified; simples certified in both directions."""
import sys, json, random, collections
from fractions import Fraction as F
A = sys.argv[1:]; sys.argv = ["x"]; sys.path.insert(0, "workshop/rounds/165"); import theorist_scan as W; K = W.K
R = [json.loads(l) for f in A[1:] for l in open(f)]
if A[0] == "count":
    big = [r["rel"] for r in R if "big" in r]; R = [r for r in R if "big" not in r]; t = collections.Counter()
    for r in R:
        g = [any(x["pair"] and x["k0"] for x in rows) for rows in r["simples"].values()]; c = [{x["dir"] for x in rows if x["cone"]} for rows in r["simples"].values()]
        t["simples"] += len(g); t["simples covered"] += sum(g); t["algebras"] += 1; t["algebras covered"] += all(g); t["algebras certified"] += all(c)
        t["simples certified ->S"] += sum("->S" in d for d in c); t["simples certified S->"] += sum("S->" in d for d in c); t["both"] += sum(len(d) == 2 for d in c)
        for rows in r["simples"].values():
            for x in rows:
                if x["pair"] and x["k0"]: t["pair-case fixed-class maps"] += 1; t["of these, cone returns"] += bool(x["cone"])
                if x["dir"] == "->S" and x["k0"] and not x["pair"] and F(x["q1"], x["p1"]) in {1 + F(2, i) for i in r["idx"]}: t["not pair, ->S, law slope, fixed class: cone " + ("returns" if x["cone"] else "does not")] += 1
    print(len(R), "algebras; too big:", big)
    for k, v in t.items(): print("   %-70s %d" % (k, v))
if A[0] == "retry":
    n = 0; rng = random.Random(4243)
    for r in R:
        for i, rows in r["simples"].items():
            for x in rows:
                if x["dir"] == "->S" and x["k0"] and not x["cone"] and F(x["q1"], x["p1"]) in {1 + F(2, j) for j in r["idx"]}:
                    al = K.A(r["rel"]); S = K.simple(al, int(i)); T = K.shift(K.pw(al, S, x["p1"]), -x["q1"]); n += 1
                    for _ in range(6):
                        C = K.cone(al, T, S, K.hom(al, T, S, rng)); Y = K.pw(al, C, x["k0"][0]); q = [W.returns(al, C, Y, rng), W.returns(al, C, K.pw(al, Y, x["k0"][0]), rng)]
                        if q != [None, None]: print("   RETURNS", r["rel"], "S" + i, (x["p1"], x["q1"]), "p2 =", x["k0"][0], "or double:", q); break
    print("retried", n)
if A[0] == "f061":
    L = [("555555555000", (5, 6), (12, 14)), ("3333333333330", (16, 18), (18, 20)), ("8888888000000", (9, 10), (8, 9)), ("777777700000", (7, 8), (9, 10)), ("77777777700000", (12, 14), (7, 8)),
         ("666666666660000", (18, 22), (4, 5)), ("0033440400", (5, 6), (9, 10)), ("00334403330", (5, 6), (7, 8)), ("0044055000", (5, 6), (9, 10))]
    for rel, a, b in L:
        al = K.A(rel); rng = random.Random(1); T4 = [a, b, (2 * a[0], 2 * a[1]), (2 * b[0], 2 * b[1])]; N = 0; hit = collections.Counter(); un = 0; dims = collections.Counter()
        for i in range(1, al.n + 1):
            S = K.simple(al, i); O = [S]
            for k in range(max(p for p, _ in T4)): O.append(K.nu(al, O[-1]))
            if any(W.returns(al, S, O[p], rng) == q for p, q in (a, b)): continue
            N += 1; ok = []
            for p, q in T4:
                to = {t - q: m for t, m in W.mult(O[p], i).items()}; fr = {q - t: m for t, m in W.mult(O[p - 1], i).items()}
                pair = (to == {0: 1} and not fr) or (fr == {0: 1} and not to); hit[p, q] += pair; ok.append(pair)
                if (p, q) == a: dims["Hom*(TS,S) %s Hom*(S,TS) %s" % (to, fr)] += 1
            un += any(ok)
        print(rel, "non-periodic simples", N, "| pair case (degree 0) with T =", ", ".join("%s: %d" % (t, hit[t]) for t in T4), "| any of the four:", un, "| at the recorded T:", dict(dims), flush=True)
