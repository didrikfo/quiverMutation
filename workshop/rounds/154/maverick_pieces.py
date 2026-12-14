"""Round 154 maverick: which K0 primary pieces does each periodic uniserial touch? (D vs slope reading S, H-033)

S (E-375 / r147): each eigen-piece of K0 carries one shift rate; X returns iff every piece it touches has one rate.
D (E-364/E-370): X returns iff its +-K0 period p0 divides a maximal cyclotomic index of chi.
If returners of two DIFFERENT D-families both touch the same primary piece (e.g. the Phi_2 piece), S in its
piece-level form is false or must be refined to a splitting of that piece.  This script is K0 only (exact, sympy).

For each irreducible factor f of chi with multiplicity m, the f-primary part of v is read as h_f(Phi) v with
h_f = chi / f^m (h_f(Phi) is invertible on that part and kills the others, and commutes with Phi).
Phi = -C C^{-T}, the rounds/145 maverick_k0scan convention; uniserial [a, e] numbered from 1 as there.

Usage (repo root): .venv/bin/python workshop/rounds/154/maverick_pieces.py REL [REL ...] [--plant]
  --plant : control. Replace one returner's vector by (its vector + a vector from another family's shared
            component); the overlap detector must then report the planted overlap (NO-to-"disjoint").
"""
import sys
import sympy as sp

sys.path.insert(0, "workshop/rounds/145")
from maverick_k0scan import cartan, rels_from_string  # noqa: E402


def cyclo_index(f, t):
    d = sp.degree(f, t)
    for k in range(1, 400):
        if sp.totient(k) == d and sp.expand(sp.cyclotomic_poly(k, t) - f) == 0:
            return k
    return None


def analyse(rel):
    n = len(rel) + 2
    C = sp.Matrix(cartan(n, rels_from_string(rel)).tolist())
    Phi = -C * C.inv().T
    t = sp.symbols('t')
    chi = Phi.charpoly(t).as_expr()
    facs = sp.factor_list(chi, t)[1]
    pieces = []
    for f, m in facs:
        k = cyclo_index(sp.Poly(f, t).as_expr(), t)
        h = sp.Poly(sp.cancel(chi / f**m), t)
        a_ = sp.Poly(sp.invert(h.as_expr(), sp.expand(f**m), t), t)
        h = sp.Poly(sp.rem((a_ * h).as_expr(), chi, t), t)     # the f-primary idempotent e_f(Phi): a true projection
        H = sp.zeros(n, n)
        for c in h.all_coeffs():
            H = H * Phi + c * sp.eye(n)
        pieces.append((k if k else 'nc%d' % sp.degree(f, t), m, H))
    unis = [(a, e) for a in range(n) for e in range(a, n) if C[a, e]]
    rows = []
    for (a, e) in unis:
        v = sp.Matrix([1 if a <= i <= e else 0 for i in range(n)])
        comp = {}
        for (k, m, H) in pieces:
            w = H * v
            if any(x != 0 for x in w):
                comp[k] = w
        p0 = None
        if all(isinstance(k, int) for k in comp):
            P = sp.eye(n)
            for q in range(1, 2000):
                P = Phi * P
                if P * v == v: p0 = (q, +1); break
                if P * v == -v: p0 = (q, -1); break
        rows.append(((a + 1, e + 1), p0, comp))
    I = {k: m for (k, m, _) in pieces if isinstance(k, int)}
    M = sorted(k for k in I if not any(j != k and j % k == 0 for j in I))
    return n, C, Phi, I, M, pieces, rows


def rank(vs):
    return sp.Matrix.hstack(*vs).rank() if vs else 0


def report(rel, plant=False):
    n, C, Phi, I, M, pieces, rows = analyse(rel)
    print("REL %s n=%d chi pieces %s  M=%s" % (rel, n, [(k, m) for (k, m, _) in pieces], M))
    fam = {}
    for (u, p0, comp) in rows:
        if p0 is None: continue
        Ds = [d for d in M if d % p0[0] == 0]
        tag = 'D' + ','.join(map(str, Ds)) if Ds else 'mixed'
        print("  U%d-%d p0=%s %-8s pieces=%s" % (u[0], u[1], p0, tag, sorted(comp, key=str)))
        if len(Ds) == 1:
            fam.setdefault(Ds[0], []).append((u, comp))
    if plant and len(fam) >= 2:
        (d1, L1), (d2, L2) = list(fam.items())[:2]
        shared = [k for k in I if any(k in c for _, c in L2)]
        if shared:
            k = shared[0]; w = next(c[k] for _, c in L2 if k in c)
            u, c = L1[0]; c = dict(c); c[k] = c.get(k, sp.zeros(n, 1)) + w; L1[0] = (u, c)
            print("  PLANT: added family-%d's Phi_%s part to %s of family %d" % (d2, k, u, d1))
    # per piece: span of each family's components and their overlap
    for (k, m, _) in pieces:
        spans = {d: [c[k] for _, c in L if k in c] for d, L in fam.items()}
        used = {d: s for d, s in spans.items() if s}
        if not used: continue
        dims = {d: rank(s) for d, s in used.items()}
        tot = rank([x for s in used.values() for x in s])
        piece_dim = (sp.degree(sp.cyclotomic_poly(k, sp.Symbol('t'))) * m) if isinstance(k, int) else '?'
        ov = sum(dims.values()) - tot
        if len(used) > 1:   # Euler form B(x, y) = x^T C^{-1} y on the family lines of the shared piece
            Ci = C.inv()
            reps = {d: s[0] for d, s in used.items()}
            for d1 in reps:
                for d2 in reps:
                    if str(d1) <= str(d2):
                        print("    Euler B(w_%s, w_%s) = %s, B^T = %s" % (d1, d2, (reps[d1].T * Ci * reps[d2])[0], (reps[d2].T * Ci * reps[d1])[0]))
            # control: Phi_k parts of the uniserials that are NOT single-family returners, against each family line
            fam_u = {u for L in fam.values() for (u, _) in L}
            others = [c[k] for (u, p0, c) in rows if u not in fam_u and k in c]
            orth = {d: sum(1 for x in others if (x.T * Ci * w)[0] == 0) for d, w in reps.items()}
            # same-family returners against their own line (must be non-orthogonal: B(w, w) != 0 on a line)
            print("    control: %d non-family uniserials touch Phi_%s; Euler-orthogonal to line w_d: %s" % (len(others), k, orth))
        print("  piece Phi_%s (dim %s): touched by families %s, span dims %s, joint span %d, overlap %d%s" % (
            k, piece_dim, sorted(used), dims, tot, ov, "   <== SHARED" if len(used) > 1 else ""))
    return fam


if __name__ == '__main__':
    a = sys.argv[1:]
    plant = '--plant' in a
    for rel in [x for x in a if not x.startswith('--')]:
        report(rel, plant)
