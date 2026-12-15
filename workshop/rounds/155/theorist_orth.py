"""Round 155 theorist: the hypothesis check for Lemma O (slope orthogonality) and Lemma W (width lower bound).

Lemma O: if nu^p X ~ X[q], nu^p' Y ~ Y[q'] in D^b(A), gldim A < oo, and q/p != q'/p', then Hom(X, Y[i]) = 0 for
all i (both directions), so chi(X, Y) = chi(Y, X) = 0.  Lemma W: if a module Y_f of slope s_f and a module Y_s of
slope s_s have Hom^*(X, Y) != 0 or Hom^*(Y, X) != 0, then nu^k X has cohomology within a bounded distance of shift
s_f k and of shift s_s k, so the width of nu^k X is >= |s_f - s_s| k - C and X never returns.

This script is K0 only (exact, sympy).  Families are D's K0 families (p0 divides exactly one maximal index), as in
rounds/154 maverick_pieces.py; at the algebras listed in the submission they are the recorded nu returners.
For every non-family uniserial X it asks: is chi(X, Y) or chi(Y, X) nonzero for some member Y of each family?
(chi != 0 implies Hom^* != 0 in that direction, so Lemma W applies.)  chi(x, y) = x^T C^{-1} y.

Witnesses are also taken among nu^r Y (r < 2 max M + 2), the complexes in a family member's nu-orbit:
chi(X, nu^r Y) = [X]^T C^{-1} Phi^r [Y] up to sign.  Control: same-family pairs (chi != 0 on many, printed).
Usage (repo root): .venv/bin/python workshop/rounds/155/theorist_orth.py REL [REL ...]
"""
import sys
import sympy as sp

sys.path.insert(0, "workshop/rounds/154")
from maverick_pieces import analyse  # noqa: E402


def run(rel):
    n, C, Phi, I, M, pieces, rows = analyse(rel)
    Ci = C.inv()
    vec = lambda u: sp.Matrix([1 if u[0] <= i + 1 <= u[1] else 0 for i in range(n)])
    fam, other = {}, []
    for (u, p0, comp) in rows:
        Ds = [d for d in M if p0 is not None and d % p0[0] == 0]
        if len(Ds) == 1:
            fam.setdefault(Ds[0], []).append(u)
        else:
            other.append((u, 'mixed' if p0 is not None else 'aper'))
    chi = lambda x, y: (vec(x).T * Ci * vec(y))[0]
    print("REL %s n=%d M=%s families %s, non-family uniserials %d" % (
        rel, n, M, {d: len(L) for d, L in fam.items()}, len(other)))
    keys = sorted(fam)
    Pw = [sp.eye(n)]
    while len(Pw) < 2 * max(M) + 2:
        Pw.append(Phi * Pw[-1])
    cross = nz = 0
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            for x in fam[a]:
                for y in fam[b]:
                    cross += 2
                    nz += (chi(x, y) != 0) + (chi(y, x) != 0)
    same = sum(1 for d in keys for x in fam[d] for y in fam[d] if chi(x, y) != 0)
    same_tot = sum(len(fam[d]) ** 2 for d in keys)
    print("  Lemma O at K0: cross-family chi != 0 on %d of %d ordered pairs; same-family chi != 0 on %d of %d" % (
        nz, cross, same, same_tot))
    hit = {}
    for (u, kind) in other:
        h = tuple(sorted(d for d in keys if any(chi(u, y) != 0 or chi(y, u) != 0 for y in fam[d])))
        # witnesses nu^r Y (complexes in the family's nu-orbit): chi(X, nu^r Y) = [X]^T C^-1 Phi^r [Y] (sign irrelevant)
        hr = tuple(sorted(d for d in keys if any((vec(u).T * Ci * Pw[r] * vec(y))[0] != 0
                                                  for y in fam[d] for r in range(len(Pw)))))
        h = (h, hr)
        hit.setdefault((kind, h), []).append(u)
    for (kind, (h, hr)), L in sorted(hit.items(), key=str):
        tag = "BOTH -> Lemma W applies" if len(hr) == len(keys) and len(keys) >= 2 else "lemma silent"
        print("  %-5s chi != 0 to families: with uniserials %-8s with nu^r of them %-8s: %3d  %s  e.g. %s" % (
            kind, list(h), list(hr), len(L), tag, ["U%d-%d" % u for u in L[:6]]))
    return nz


if __name__ == "__main__":
    a = sys.argv[1:]
    for rel in [x for x in a if not x.startswith("--")]:
        run(rel)
