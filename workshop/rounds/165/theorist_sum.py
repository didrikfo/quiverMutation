"""Round 165 theorist: tables from theorist_scan.py output.  usage: .venv/bin/python workshop/rounds/165/theorist_sum.py FILE [FILE ...]"""
import sys, json, collections
from fractions import Fraction as Fr
R = [json.loads(l) for f in sys.argv[1:] for l in open(f)]
T = collections.Counter(); per = collections.Counter(); D = collections.Counter(); law = collections.Counter(); bad = []; q = collections.Counter(); ab = collections.Counter()
two = collections.Counter(); why = collections.Counter(); slopeset = collections.defaultdict(collections.Counter)
for r in R:
    ix = tuple(r["idx"])
    if "big" in r: T[ix, "too big"] += 1; continue
    pred = {1 + Fr(2, i) for i in ix}
    ps = {Fr(b, a) for a, b in r["periodic"].values()}
    if len(ix) == 1:
        T["one index", "all simples return, %d slope(s)" % len(ps) if not r["simples"] else "%s simples do not return" % ("some" if r["periodic"] else "all")] += 1
        if r["simples"]: bad.append((r["rel"], ix, sorted(r["simples"])))
        continue
    cert = {}; dirs = set(); sl = set(ps)
    for i, rows in r["simples"].items():
        ok = [x for x in rows if x["cone"]]; cert[i] = ok; dd = {x["dir"] for x in ok}; dirs |= dd
        if len(dd) == 2: two["simple certified in both directions"] += 1
        for x in ok: sl |= {Fr(x["q1"], x["p1"]), Fr(x["cone"][1], x["cone"][0])}
        for x in rows:
            good = Fr(x["q1"], x["p1"]) in pred
            q[("pair" if x["pair"] else "not pair", "K0 fixed" if x["k0"] else "K0 not fixed", "slope 1+2/i" if good else "other slope", x["dir"], "cone returns" if x["cone"] else "cone does not")] += 1
            if x["cone"]:
                A = sum((-1) ** int(t) * m for t, m in x["a"].items()); B = sum((-1) ** int(t) * m for t, m in x["b"].items())
                ab[x["dir"], "a>b" if A > B else "a=b" if A == B else "a<b", "h=1" if x["h"] == 1 else "h>1"] += 1
    full = all(cert.values()); T[ix, "certified at every simple" if full else "NOT certified at %s simples" % ("some" if any(cert.values()) else "all non-returning")] += 1
    if not full: bad.append((r["rel"], ix, [i for i in cert if not cert[i]]))
    # one uniform (p1,q1,direction,slope of cone) for all non-returning simples
    com = None
    for i, ok in cert.items():
        k = {(x["p1"], x["q1"], x["dir"], Fr(x["cone"][1], x["cone"][0])) for x in ok}; com = k if com is None else com & k
    T[ix, "uniform (p1,q1,dir,slope)" if com is None or com else "no uniform one"] += 1
    D[ix, tuple(sorted(dirs))] += 1; law["slopes = {1+2/i, 1+2/j}" if sl == pred else "slopes %s, pred %s" % (sorted(map(str, sl)), sorted(map(str, pred)))] += 1
for name, C in (("algebras", T), ("directions seen", D), ("slope law", law), ("both", two), ("sign of chi", ab), ("maps tried", q)):
    print("==", name)
    for k in sorted(C, key=str): print("  %-95s %d" % (" | ".join(map(str, k)) if isinstance(k, tuple) else k, C[k]))
print("== not certified / not returning (first 25 of %d)" % len(bad))
for b in bad[:25]: print("  ", *b)
