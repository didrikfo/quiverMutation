"""Experimentalist, round 153 (T5 / H-023, agenda 1b of round 152): classify the 'other' children of E-385 (rig() could not
read them: two diamonds, or a slot with 3-8 paths) on a RANDOM sample, with B'-type same-profile plants.

For a sampled step (parent A, vertex k, library child ch = kQ_c / I_c), on the child's own quiver Q_c:
  candidates  = ideals I' of kQ_c obtained from the library relations by ONE change of one relation (the B' recipe,
                generalised): RECOEF (new coefficients on the same support, from {1, -1, 2}), SWAP (one path of the support
                replaced by another path of the same slot), EXTEND (+-1 times a further path of the slot), KILL (drop one
                term), IDENT (monomial p -> p - q), DROP (the relation); also PAIRS of these on two relations with a
                common extension slot; each followed by REPAIR (missing slot dimensions completed by the child's ideal
                vectors, or by monomials first, in path order or reverse); admissible only (terms of length >= 2);
  stratum     = the candidates with the child's Cartan matrix AND factorisation profile (round-143 profile_alg / profile_E);
  invariant   = delta(B) = dim Der_E(B) = dim { derivations D of B with D(e_i) = 0 } (= dim HH^1(B) + n - 1 for a
                connected acyclic quiver), computed here from the presentation by exact linear algebra; an isomorphism
                invariant, written for this round, sharing no code with the iso test;
  test        = iso_checked(End(T) on the Own engine, B)  (round-145/134 code: Cartan, irr, Groebner, associativity;
                'ISO' is a proof).
Pre-registered truth and NO criterion: see workshop/rounds/153/experimentalist.md ('Pre-registration').
usage (repo root):
  timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py controls
  timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py collect N NLNA DEPTH SEED   (writes the sample file)
  timeout 10m .venv/bin/python -W ignore workshop/rounds/153/experimentalist_bprime.py classify N LO HI [--cap C] [--profno]
"""
import sys, time, json, random, itertools, collections, warnings
sys.path.insert(0, 'workshop/rounds/151'); sys.path.insert(0, 'workshop/rounds/149'); sys.path.insert(0, 'workshop/rounds/145')
sys.path.insert(0, '.')
warnings.simplefilter('ignore')
from fractions import Fraction
import networkx as nx
import skeptic_lines as SL
import toolsmith_ownendt as T
from toolsmith_ownendt import E, J, R143, OwnEndT, iso_checked
from quivermutation import nakayama as nk, mutation, procedure

def key_of(A):
    nodes = sorted(A.quiver.nodes); arrows = [(x, y, kk) for x, y, kk in A.quiver.edges(keys=True)]
    rels = [dict(r) for r in procedure.relationsFrom(A)]
    return (tuple(nodes), tuple(sorted(arrows)), tuple(sorted(tuple(sorted(r.items())) for r in rels)))

# ---------------------------------------------------------------- exact linear algebra (own)
def rref(rows):
    M = [list(r) for r in rows if any(r)]; piv = []; r = 0
    if not M: return [], []
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; inv = Fraction(1) / M[r][c]; M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv

def nullspace(rows, ncol):
    R, piv = rref(rows); free = [c for c in range(ncol) if c not in piv]; out = []
    for f in free:
        v = [Fraction(0)] * ncol; v[f] = Fraction(1)
        for i, pc in enumerate(piv): v[pc] = -R[i][f]
        out.append(v)
    return out

def derE(nodes, arrows, rels):
    """dim of { D in Der(kQ/I) : D(e_i) = 0 }: D is given by D(a) in e_s (kQ/I) e_t; Leibniz; D(r) in I for every generator."""
    A = SL.Alg(nodes, arrows, rels); unk = {}
    for a in arrows:
        for q in A.P[(a[0], a[1])]: unk[(a, q)] = len(unk)
    nu = len(unk); cons = []; ann = {}
    for r in rels:
        p0 = next(iter(r)); x, y = p0[0][0], p0[-1][1]; B = A.P[(x, y)]; ix = {p: i for i, p in enumerate(B)}
        if (x, y) not in ann: ann[(x, y)] = nullspace(A.I[(x, y)], len(B)) if A.I[(x, y)] else [[Fraction(int(i == j)) for i in range(len(B))] for j in range(len(B))]
        V = [[Fraction(0)] * nu for _ in B]
        for p, c in r.items():
            for i, a in enumerate(p):
                for q in A.P[(a[0], a[1])]:
                    V[ix[p[:i] + q + p[i + 1:]]][unk[(a, q)]] += Fraction(c)
        for f in ann[(x, y)]:
            cons.append([sum(f[b] * V[b][u] for b in range(len(B)) if f[b]) for u in range(nu)])
    rk = len(rref(cons)[0]) if cons else 0
    inI = sum(len(rref(A.I[(a[0], a[1])])[0]) if A.I[(a[0], a[1])] else 0 for a in arrows)
    return nu - rk - inI

# ---------------------------------------------------------------- the B'-recipe candidates
COEF = (1, -1, 2)
PROFNO = [False]   # --profno: also run iso_checked on the profile-changing plants
def candidates(nodes, arrows, rels):
    P = {}
    def slot(x, y):
        if (x, y) not in P: P[(x, y)] = SL.paths(arrows, x, y)
        return P[(x, y)]
    out = []
    for i, r in enumerate(rels):
        p0 = next(iter(r)); S = [q for q in slot(p0[0][0], p0[-1][1]) if len(q) >= 2]
        sup = sorted(r); rest = [q for q in S if q not in r]
        if len(sup) >= 2:
            for cs in itertools.product(COEF, repeat=len(sup) - 1):
                new = {sup[0]: 1}; new.update({p: c for p, c in zip(sup[1:], cs)})
                if all(Fraction(new[p]) * r[sup[0]] == Fraction(r[p]) for p in sup): continue   # proportional = same ideal
                out.append(('RECOEF', i, new))
            for p in sup: out.append(('KILL', i, {q: c for q, c in r.items() if q != p}))
        else:
            (p, c), = r.items()
            for q in rest: out.append(('IDENT', i, {p: 1, q: -1}))
        for p in sup:
            for q in rest:
                new = dict(r); c = new.pop(p); new[q] = c; out.append(('SWAP', i, new))
        if len(sup) >= 2:
            for q in rest:
                for c in (1, -1): new = dict(r); new[q] = c; out.append(('EXTEND', i, new))
        out.append(('DROP', i, {}))
    res = []
    for kind, i, new in out:
        R2 = [new if j == i else rr for j, rr in enumerate(rels)]
        res.append((kind, R2))
    # PAIRS: one change on each of two relations whose slots have a common extension (X ~> both starts, both ends ~> Y),
    # so the ideal closure can glue them, as the two relations of a4's second free class are glued; a single change then breaks Cartan)
    reach = lambda a, b: a == b or nx.has_path(G, a, b)
    G = nx.MultiDiGraph(); G.add_nodes_from(nodes); G.add_edges_from(arrows)
    ends = [(next(iter(r))[0][0], next(iter(r))[-1][1]) for r in rels]
    by = collections.defaultdict(list)
    for kind, i, new in out: by[i].append((kind, new))
    for i, j in itertools.combinations(range(len(rels)), 2):
        (x1, y1), (x2, y2) = ends[i], ends[j]
        if not any(reach(X, x1) and reach(X, x2) and reach(y1, Y) and reach(y2, Y) and reach(X, Y) for X in nodes for Y in nodes): continue
        for (k1, n1), (k2, n2) in itertools.product(by[i], by[j]):
            R2 = [n1 if t == i else n2 if t == j else rr for t, rr in enumerate(rels)]
            res.append(('PAIR:%s+%s' % (k1, k2), R2))
    return res

def repair_fn(nodes, arrows, rels):
    """REPAIR (the B' completion): after a change, walk the slots from short to long (every sub-slot first); where the
    candidate ideal is smaller than the child's in a slot, add child ideal vectors of that slot as new generators until the
    dimensions agree; where it is larger, reject.  B' at a4 needs this (its slot (1, 9) holds an extra generator)."""
    A = SL.Alg(nodes, arrows, rels); G = nx.MultiDiGraph(); G.add_nodes_from(nodes); G.add_edges_from(arrows)
    L = {(x, y): max(len(p) for p in A.P[(x, y)]) for (x, y) in A.P if x != y and A.P[(x, y)]}
    order = sorted(L, key=lambda xy: L[xy]); tgt = {xy: (len(rref(A.I[xy])[0]) if A.I[xy] else 0) for xy in order}
    def fix(R2, mode='child'):
        R2 = [dict(r) for r in R2 if r]
        for (x, y) in order:
            B = A.P[(x, y)]; ix = {p: i for i, p in enumerate(B)}; rows = []
            for r in R2:
                p0 = next(iter(r)); a, b = p0[0][0], p0[-1][1]
                for u in A.P.get((x, a), []):
                    for w in A.P.get((b, y), []):
                        v = [Fraction(0)] * len(B)
                        for p, c in r.items(): v[ix[u + p + w]] += Fraction(c)
                        rows.append(v)
            basis = rref(rows)[0] if rows else []
            if len(basis) > tgt[(x, y)]: return None
            if len(basis) < tgt[(x, y)]:
                mono = [[Fraction(int(i == j)) for i in range(len(B))] for j in range(len(B))]
                pool = A.I[(x, y)] if mode == 'child' else (mono if mode == 'mono' else mono[::-1]) + A.I[(x, y)]
            else: pool = []
            for v in pool:
                if len(basis) == tgt[(x, y)]: break
                nb = rref(basis + [v])[0]
                if len(nb) > len(basis):
                    basis = nb; R2.append({B[i]: c for i, c in enumerate(v) if c != 0})
        return R2
    return fix

def classify_step(A, k, ch, cap, rng, tag, out, verbose=True):
    t0 = time.time()
    nodes, arrows, rels = E.child_data(ch)
    with T.nolib(): Eo = OwnEndT(A, k).table().rad()
    v0 = iso_checked(Eo, nodes, arrows, rels, 60)
    C0 = E.alg_cartan(nodes, arrows, rels); P0 = R143.profile_alg(nodes, arrows, rels); PE = R143.profile_E(Eo)
    d0 = derE(nodes, arrows, rels)
    out[('child iso_checked', v0.split('(')[0])] += 1; out[('child profile == End(T) profile', P0 == PE)] += 1
    cands = candidates(nodes, arrows, rels)
    seen = {tuple(sorted(tuple(sorted(r.items())) for r in rels))}; uniq = []
    fix = repair_fn(nodes, arrows, rels); nrej = 0; rep = []
    for kind, R2 in cands:
        for mode in ('child', 'mono', 'monorev'):
            R3 = fix(R2, mode)
            if R3 is None: nrej += 1; continue
            rep.append((kind if len(R3) == len([r for r in R2 if r]) else kind + '+REPAIR' + ('' if mode == 'child' else '(%s)' % mode), R3))
    out['candidates rejected by repair (an ideal slot too large)'] += nrej
    for kind, R2 in rep:
        kk = tuple(sorted(tuple(sorted(r.items())) for r in R2))
        if kk not in seen: seen.add(kk); uniq.append((kind, R2))
    capped = len(uniq) > cap
    if capped: uniq = rng.sample(uniq, cap)
    out['candidates generated'] += len(uniq); out['steps capped'] += capped
    res = collections.Counter(); notes = []
    for kind, R2 in uniq:
        if E.alg_cartan(nodes, arrows, R2) != C0: res['cartan differs'] += 1; continue
        if R143.profile_alg(nodes, arrows, R2) != P0:
            res['profile differs'] += 1
            if PROFNO[0]:   # truth NO (profile is an invariant of label-preserving isos); the old, profile-changing power
                with T.nolib(): v = iso_checked(Eo, nodes, arrows, R2, 60)
                out[('profile-changing plant, iso_checked', v.split('(')[0].split(':')[0])] += 1
                if v.startswith('ISO'): print('PLANT-MISS (profile differs, iso says ISO)', tag, kind, flush=True)
            continue
        d = derE(nodes, arrows, R2)
        with T.nolib(): v = iso_checked(Eo, nodes, arrows, R2, 60)
        vs = v.split('(')[0]; ve = vs.split(':')[0]
        truth = 'NO(cert)' if d != d0 else 'open'
        if ve == 'ISO' and truth == 'NO(cert)': cl = 'MISS: iso says ISO, delta differs'
        elif ve == 'ISO': cl = 'ISO (proved iso)'
        elif truth == 'NO(cert)': cl = 'NO, certified (delta %+d)' % (d - d0)
        elif ve == 'NO': cl = 'NO, uncertified (delta equal)'
        else: cl = 'UNDECIDED'
        res[cl] += 1; out[('stratum plant', kind, cl if not cl.startswith('NO, cert') else 'NO, certified', vs if ve == 'NO' else '')] += 1
        if cl.startswith('MISS') or cl.startswith('NO, uncert') or cl == 'UNDECIDED' or (truth == 'NO(cert)' and len(notes) < 1):
            notes.append('%s %s d=%d d0=%d %s' % (kind, cl, d, d0, [r for r in R2 if r not in rels]))
    nst = sum(v for kk, v in res.items() if kk not in ('cartan differs', 'profile differs'))
    cert = sum(v for kk, v in res.items() if kk.startswith('NO, cert')); unc = res['NO, uncertified (delta equal)']
    verdict = ('B-PRIME (certified non-iso same-profile ideal)' if cert else
               'OPEN (only uncertified NO)' if unc or res['UNDECIDED'] else 'NONE FOUND (stratum candidates all iso)')
    out[('child class', verdict)] += 1
    mx = max(len(v) for v in SL.Alg(nodes, arrows, rels).P.values())
    if verbose:
        print('%s  maxpaths %d  rels %d  delta0 %d  child %s  cands %d%s  stratum %d  %s  %s  [%.1f s]'
              % (tag, mx, len(rels), d0, v0, len(uniq), ' (capped)' if capped else '', nst, dict(res), verdict, time.time() - t0), flush=True)
        for s in notes[:4]: print('      ', s, flush=True)
    return verdict

# ---------------------------------------------------------------- controls (E-378 truths)
def controls():
    out = collections.Counter(); rng = random.Random(153)
    for w, dd, truth in (('a', 4, 'B-PRIME (E-377/E-378: exactly one other orbit B\', a degeneration)'),
                         ('a', 5, 'NONE FOUND (E-377: determined by Cartan + profile)'),
                         ('b', 5, 'NONE FOUND (E-377: determined by Cartan + profile)')):
        for d, mv, A, k, ch in R143.steps(w):
            if d == dd:
                v = classify_step(A, k, ch, 10 ** 6, rng, 'CONTROL %s%d %s' % (w, d, mv), out)
                print('   expected:', truth, '| got:', v, flush=True)
    # delta itself: square ab = cd (commutative, delta known by hand) vs monomial square ab = 0 = cd
    sq = [(1, 2, 0), (1, 3, 0), (2, 4, 0), (3, 4, 0)]; a, b, c, dd = sq
    print('delta: commutative square', derE([1, 2, 3, 4], sq, [{(a, c): 1, (b, dd): -1}]), '(hand: 4 arrow scalings, 1 constraint -> 3)',
          '| zero square', derE([1, 2, 3, 4], sq, [{(a, c): 1}, {(b, dd): 1}]), '(hand: 4)',
          '| Kronecker', derE([1, 2], [(1, 2, 0), (1, 2, 1)], []), '(hand: gl2 = 4)')
    for kk, v in sorted(out.items(), key=str): print('  ', v, kk)

# ---------------------------------------------------------------- sampling
def is_other(nodes, arrows, rels):
    A = SL.Alg(nodes, arrows, rels); mx = max(len(v) for v in A.P.values())
    if mx <= 1: return False
    if mx >= 3: return True
    try: SL.analyse(nodes, arrows, rels); return False
    except AssertionError: return True

def collect(n, nlna, depth, seed):
    L = nk.LinearNakayamaAlgebra.allOfLength(n); rng = random.Random(seed)
    idx = sorted(rng.sample(range(len(L)), min(nlna, len(L)))); t0 = time.time()
    steps = {}; nsteps = collections.Counter()
    def go(A, d, moves, li, seenA):
        kA = key_of(A)
        if seenA.get(kA, 99) <= d: return
        seenA[kA] = d
        for k in sorted(A.quiver.nodes):
            if not mutation.mutationIsPossibleAtVertex(A, k): continue
            ch = J.child_of(A, k)
            if ch is None or not nx.is_directed_acyclic_graph(ch.quiver): continue
            nsteps[d] += 1
            kc = key_of(ch)
            if kc not in steps and is_other(*E.child_data(ch)): steps[kc] = (li, moves + [k], d)
            if d < depth: go(ch, d + 1, moves + [k], li, seenA)
    for li in idx: go(L[li], 1, [], li, {})
    S = sorted(steps.values()); rng.shuffle(S)
    fn = 'workshop/rounds/153/experimentalist_bprime_sample_n%d.json' % n
    json.dump(dict(n=n, seed=seed, depth=depth, lnas=idx, steps_walked=dict(nsteps), other=S), open(fn, 'w'))
    print('n = %d: %d random LNAs (seed %d; deciles %s), depth %d, steps walked %s, distinct other children %d, %.0f s -> %s'
          % (n, len(idx), seed, collections.Counter(10 * i // len(L) for i in idx), depth, dict(nsteps), len(S), time.time() - t0, fn))

def replay(n, li, moves):
    A = nk.LinearNakayamaAlgebra.allOfLength(n)[li]
    for k in moves[:-1]: A = J.child_of(A, k)
    return A, moves[-1], J.child_of(A, moves[-1])

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'controls': controls()
    elif a[0] == 'collect': collect(int(a[1]), int(a[2]), int(a[3]), int(a[4]))
    elif a[0] == 'classify':
        PROFNO[0] = '--profno' in a
        n, lo, hi = int(a[1]), int(a[2]), int(a[3]); cap = int(a[a.index('--cap') + 1]) if '--cap' in a else 150
        S = json.load(open('workshop/rounds/153/experimentalist_bprime_sample_n%d.json' % n))['other']
        out = collections.Counter(); t0 = time.time()
        for j in range(lo, min(hi, len(S))):
            li, moves, d = S[j]; A, k, ch = replay(n, li, moves)
            classify_step(A, k, ch, cap, random.Random(1000 + j), 'n%d #%d LNA%d %s d%d' % (n, j, li, ''.join('F%d' % m for m in moves), d), out)
        print('n = %d sample %d..%d, cap %d, %.0f s' % (n, lo, hi, cap, time.time() - t0))
        for kk, v in sorted(out.items(), key=str): print('  ', v, kk)
