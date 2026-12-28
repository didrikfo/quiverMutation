"""Round 166 skeptic: string guard for Theorem T's four algebras, and plants against it.
string(name)      the relation-length row of N_n(r), built from n and r (GLOSSARY: entry i = arrows of the relation starting at i)
guard(name, rel)  AssertionError unless rel is that string, character by character
usage (repo root): timeout 10m .venv/bin/python workshop/rounds/166/skeptic_guard.py"""
import re, sys
from itertools import combinations, product
NAMES = ("N_15(3)", "N_15(8)", "N_14(4)", "N_14(6)")
def string(name):
    n, r = map(int, re.fullmatch(r"N_(\d+)\((\d+)\)", name).groups()); return str(r) * (n - r) + "0" * (r - 2)
def guard(name, rel): assert rel == string(name), "string: %s is not %s = %s" % (rel, name, string(name))
def paths(rel):
    n = len(rel) + 2; R = [(i, i + int(c)) for i, c in enumerate(rel, 1) if c != "0" and i + int(c) <= n]
    return n, frozenset((a, b) for a in range(1, n + 1) for b in range(a, n + 1) if not any(a <= s and t <= b for s, t in R))
def illegal(rel): return any(c != "0" and i + int(c) > len(rel) + 2 for i, c in enumerate(rel, 1))
def neigh(d, k):
    for pos in combinations(range(len(d)), k):
        for cs in product("023456789", repeat=k):
            if all(d[i] != c for i, c in zip(pos, cs)): e = list(d); [e.__setitem__(i, c) for i, c in zip(pos, cs)]; yield "".join(e)
def refuses(f, *a):
    try: f(*a); return False
    except AssertionError: return True
if __name__ == "__main__":
    sys.path[:0] = ["workshop/rounds/163", "workshop/rounds/165"]; import theorist_sk as K, toolsmith_hom as TH
    sh = open("workshop/rounds/165/theorist_all.sh").read()
    for name in NAMES:
        d = string(name); n, r = map(int, re.findall(r"\d+", name)); n0, p0 = paths(d)
        assert n0 == n and p0 == {(a, b) for a in range(1, n + 1) for b in range(a, min(n, a + r - 1) + 1)}     # definition: every r-arrow path is zero
        guard(name, d); used = sorted({s.replace(",", "") for s in re.findall(r"(?:\d,){9,}\d", sh) if paths(s.replace(",", "")) == (n0, p0)})
        want = TH.kupisch(n, r); assert TH.seriesOf(d) == want
        print(name, d, "| strings of this algebra in round 165's theorist_all.sh:", used, used == [d])
        for k in (1, 2):
            N = list(neigh(d, k)); ill = [e for e in N if illegal(e)]; same = [e for e in N if paths(e) == (n0, p0)]
            print("   %d-digit misspellings %d: accepted by guard %d, by toolsmith's Kupisch guard %d | name the same algebra %d (all with a digit leaving the quiver: %s) | illegal %d, silently run by theorist_sk.A: %s" % (k, len(N),
                sum(not refuses(guard, name, e) for e in N), sum(not refuses(lambda e: TH.seriesOf(e) == want or (_ for _ in ()).throw(AssertionError()), e) for e in N), len(same), all(map(illegal, same)), len(ill), all(K.A(e).n == n for e in ill)))
        o = [m for m in NAMES if m != name]
        L = {"lost last 0": d[:-1], "extra 0": d + "0", "lost first digit": d[1:], "doubled digit": d[0] + d, "one relation too few": string("N_%d(%d)" % (n, r)).replace(str(r), "0", 1), "r + 1": string("N_%d(%d)" % (n, r + 1)), "r - 1": string("N_%d(%d)" % (n, r - 1))}
        L.update({"string of " + m: string(m) for m in o})
        print("   other mistakes refused by the guard:", {k: refuses(guard, name, e) for k, e in L.items()})
