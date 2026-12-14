"""Skeptic, round 154 (T5 / H-023, agenda 1d): a HELD-OUT same-profile positive control for E-387's criterion.

Method (independent of E-387's move family; no move list, no REPAIR): flat degenerations of the child's ideal.
For a child B = kQ/I, an automorphism g of kQ fixing the vertices (here: identity, or one unipotent substitution
a -> a + lam q, q a path parallel to the arrow a, q != a) and an integer weight w on the arrows, the ideal
    I_w = in_w(g I)   (per slot e_x kQ e_y: the span of the lowest-w-weight parts of the elements of g I)
is the limit t -> 0 of t^w . g I, so it is an ideal of kQ with the SAME dimension in every slot (same Cartan, flat
limit; asserted per slot). B_w = kQ/I_w is a degeneration of B. Kept: B_w with the child's factorisation profile.
Truth (iso-free, as in E-387): delta = dim Der_E (experimentalist_bprime.derE). delta(B_w) != delta(B)  =>  B_w not
isomorphic to B (certified). Such a B_w is a dimension-preserving, same-profile wrong ideal: a B'-type plant.
Then, on every child that has one:
  T1 (the iso leg, E-385/E-387): iso_checked(End(T) Own engine, B_w) must say NO;
  T2 (the family leg, E-387): classify_step on the same step (frozen code, imported unchanged) must say B-PRIME.
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py controls
  timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py sample N LO HI [--tries K] [--seed S] [--sparse] [--family]
  timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py step N J [--tries K] [--family]
  timeout 10m .venv/bin/python -W ignore workshop/rounds/154/skeptic_degen.py walk CLASSNAME|N:INDEX F1F1F4F3 [--tries K] [--sparse]
"""
import sys, time, random, collections, itertools, warnings
sys.path.insert(0, 'workshop/rounds/153')
warnings.simplefilter('ignore')
from fractions import Fraction
import experimentalist_bprime as XB          # derE, rref, nullspace, classify_step, replay (frozen, unchanged)
from experimentalist_bprime import SL, E, R143, T, OwnEndT, iso_checked, rref, derE

def slot_space(A, xy):
    rows = A.I[xy]
    return rref(rows)[0] if rows else []

def subst_map(A, xy, a, q, lam):
    """matrix of the automorphism a -> a + lam q on the slot xy: path p -> sum of paths (columns = A.P[xy])."""
    B = A.P[xy]; ix = {p: i for i, p in enumerate(B)}; M = []
    for p in B:
        terms = {(): Fraction(1)}
        for b in p:
            opts = [((b,), Fraction(1))] + ([(q, Fraction(lam))] if b == a else [])
            terms2 = collections.defaultdict(Fraction)
            for pre, c in terms.items():
                for s, d in opts: terms2[pre + s] += c * d
            terms = terms2
        v = [Fraction(0)] * len(B)
        for path, c in terms.items():
            if c: v[ix[path]] += c
        M.append(v)
    return M     # row p = image of p

def initial_space(V, B, w):
    """in_w(span V): echelon with columns sorted by weight (ties by index), keep the lowest-weight part of each row."""
    wt = [sum(w[arr] for arr in p) for p in B]
    order = sorted(range(len(B)), key=lambda i: (wt[i], i))
    Vp = [[r[i] for i in order] for r in V]
    R, piv = rref(Vp)
    out = []
    for row, pc in zip(R, piv):
        lw = wt[order[pc]]
        v = [Fraction(0)] * len(B)
        for j, i in enumerate(order):
            if row[j] != 0 and wt[i] == lw: v[i] = row[j]
        out.append(v)
    return rref(out)[0]

def gens_from_slots(A, S):
    """minimal-ish generating relations of the ideal whose slot subspaces are S (slots short to long)."""
    L = {xy: max(len(p) for p in A.P[xy]) for xy in S}
    rels = []
    for xy in sorted(S, key=lambda k: (L[k], k)):
        x, y = xy; B = A.P[xy]; ix = {p: i for i, p in enumerate(B)}; rows = []
        for r in rels:
            p0 = next(iter(r)); a, b = p0[0][0], p0[-1][1]
            for u in A.P.get((x, a), []):
                for w in A.P.get((b, y), []):
                    v = [Fraction(0)] * len(B)
                    for p, c in r.items(): v[ix[u + p + w]] += c
                    rows.append(v)
        basis = rref(rows)[0] if rows else []
        for v in S[xy]:
            nb = rref(basis + [v])[0]
            if len(nb) > len(basis):
                basis = nb; rels.append({B[i]: c for i, c in enumerate(v) if c != 0})
        assert len(basis) == len(S[xy]), 'not an ideal: slot %s' % (xy,)
    return rels

def canon(S): return tuple(sorted((xy, tuple(tuple(r) for r in V)) for xy, V in S.items() if V))

SPARSE = [False]   # --sparse
def degenerations(nodes, arrows, rels, tries, rng):
    A = SL.Alg(nodes, arrows, rels)
    slots = [xy for xy in A.P if xy[0] != xy[1] and A.P[xy]]
    I0 = {xy: slot_space(A, xy) for xy in slots}
    par = [(a, q) for a in arrows for q in A.P[(a[0], a[1])] if q != (a,)]
    seen = {canon(I0)}; out = []
    plans = [None] * (tries // 2) + [rng.choice(par) if par else None for _ in range(tries - tries // 2)]
    for g in plans:
        if SPARSE[0] and rng.random() < 0.7:   # gentle limits: weight on one or two arrows only (a4's B' is one)
            sup = rng.sample(arrows, min(len(arrows), rng.choice((1, 1, 2))))
            w = {a: (rng.choice((-2, -1, 1, 2)) if a in sup else 0) for a in arrows}
        else:
            w = {a: rng.choice((-2, -1, 0, 1, 2)) for a in arrows}
        lam = rng.choice((1, -1, 2))
        S = {}
        for xy in slots:
            V = I0[xy]
            if not V: S[xy] = []; continue
            if g is not None:
                M = subst_map(A, xy, g[0], g[1], lam)
                V = [[sum(r[i] * M[i][j] for i in range(len(r)) if r[i]) for j in range(len(r))] for r in V]
            S[xy] = initial_space(V, A.P[xy], w)
            assert len(S[xy]) == len(I0[xy])
        c = canon(S)
        if c in seen: continue
        seen.add(c)
        out.append((('g=%s->+%s%s' % (g[0][:2], lam, [b[:2] for b in g[1]]) if g else 'g=id') + ' w=%s' % [w[a] for a in arrows],
                    gens_from_slots(A, S)))
    return out

def run_step(tag, Apar, k, ch, tries, rng, tally, family=False, show=3):
    t0 = time.time()
    nodes, arrows, rels = E.child_data(ch)
    with T.nolib(): Eo = OwnEndT(Apar, k).table().rad()
    C0 = E.alg_cartan(nodes, arrows, rels); P0 = R143.profile_alg(nodes, arrows, rels); d0 = derE(nodes, arrows, rels)
    res = collections.Counter(); notes = []
    D = degenerations(nodes, arrows, rels, tries, rng)
    for how, R2 in D:
        assert E.alg_cartan(nodes, arrows, R2) == C0, 'flat limit changed Cartan'
        if R143.profile_alg(nodes, arrows, R2) != P0: res['profile differs'] += 1; continue
        d = derE(nodes, arrows, R2)
        with T.nolib(): v = iso_checked(Eo, nodes, arrows, R2, 60)
        ve = v.split('(')[0].split(':')[0]
        if d != d0 and ve == 'ISO': cl = 'MISS (iso says ISO, delta differs)'
        elif d != d0: cl = 'certified NO (delta %d vs %d), iso %s' % (d, d0, v.split('(')[0])
        elif ve == 'ISO': cl = 'ISO'
        else: cl = 'uncertified NO, iso %s' % v.split('(')[0]
        res[cl] += 1
        if not cl.startswith('ISO') and len(notes) < show:
            notes.append('%s  %s  changed/added gens: %s' % (cl, how, [r for r in R2 if r not in rels]))
    cert = sum(v for kk, v in res.items() if kk.startswith('certified'))
    tally['children'] += 1; tally['degenerations'] += len(D)
    for kk, v in res.items(): tally[kk.split(' (')[0] if kk.startswith('certified') else kk] += v
    if cert: tally['children with a certified same-profile degeneration'] += 1
    mx = max(len(v) for v in SL.Alg(nodes, arrows, rels).P.values())
    print('%s maxpaths %d delta0 %d  degenerations %d  %s  [%.1f s]' % (tag, mx, d0, len(D), dict(res), time.time() - t0), flush=True)
    for s in notes: print('     ', s, flush=True)
    if family and cert:
        out = collections.Counter()
        v = XB.classify_step(Apar, k, ch, 10 ** 6, random.Random(1), '   E-387 family on ' + tag, out)
        print('   E-387 criterion verdict:', v, flush=True)
        tally[('E-387 verdict on children with a certified degeneration', v.split(' (')[0])] += 1
    return cert

def main():
    a = sys.argv[1:]
    tries = int(a[a.index('--tries') + 1]) if '--tries' in a else 40
    seed = int(a[a.index('--seed') + 1]) if '--seed' in a else 154
    SPARSE[0] = '--sparse' in a
    tally = collections.Counter(); t0 = time.time()
    if a[0] == 'controls':
        for w, dd in (('a', 4), ('a', 5), ('b', 5)):
            for d, mv, Apar, k, ch in R143.steps(w):
                if d == dd: run_step('CONTROL %s%d %s' % (w, d, mv), Apar, k, ch, tries, random.Random(seed), tally, '--family' in a)
    elif a[0] in ('sample', 'step'):
        import json
        n = int(a[1]); S = json.load(open('workshop/rounds/153/experimentalist_bprime_sample_n%d.json' % n))['other']
        js = range(int(a[2]), min(int(a[3]), len(S))) if a[0] == 'sample' else [int(a[2])]
        for j in js:
            li, moves, d = S[j]; Apar, k, ch = XB.replay(n, li, moves)
            run_step('n%d #%d LNA%d %s d%d' % (n, j, li, ''.join('F%d' % m for m in moves), d), Apar, k, ch, tries,
                     random.Random(seed * 100003 + j), tally, '--family' in a or a[0] == 'step')
    elif a[0] == 'walk':      # walk CLASSNAME F1F1F4F3 : the last move is the step under test
        from quivermutation import nakayama as nk
        if ':' in a[1]:    # N:INDEX into LinearNakayamaAlgebra.allOfLength(N), as skeptic_hunt.py prints it
            nn, ii = map(int, a[1].split(':')); Apar = nk.LinearNakayamaAlgebra.allOfLength(nn)[ii]
        else: Apar = nk.LinearNakayamaAlgebra.fromClassName(a[1])
        mv = [int(x) for x in a[2].split('F')[1:]]
        for k in mv[:-1]: Apar = XB.J.child_of(Apar, k)
        run_step('walk %s %s' % (a[1], a[2]), Apar, mv[-1], XB.J.child_of(Apar, mv[-1]), tries, random.Random(seed), tally,
                 True, show=10)
    print('total %.0f s' % (time.time() - t0))
    for kk, v in sorted(tally.items(), key=str): print('  ', v, kk)

if __name__ == '__main__':
    main()
