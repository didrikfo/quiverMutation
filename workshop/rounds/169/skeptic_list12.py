"""Round 169 (skeptic): the key-kept plants of skeptic_plant12.py census N, one line each: LNA, path, J, SNF tails, canonicalKey class of the
parent (letters), whether the child is on an LNA after <= D library steps, pure F or pure R (never mixed: skeptic_mixed.py), with refuseNonTilting on (cross rows only, D = argv[2])."""
import sys, json, glob
sys.path.insert(0, 'workshop/rounds/169'); from skeptic_plant12 import *
sys.path.insert(0, 'workshop/rounds/129'); import theorist_jsilt as TJ
from quivermutation import fingerprint
def name(L):
    r = {}
    for p in search._renumberedLine(L).rels: r[p[0][0]] = p[0][-1] - p[0][0]
    return ''.join(str(r.get(i, 0)) for i in range(1, N - 1))
def sym(A):   # SNF(C + C^T) again: library Cartan matrix, sympy Smith form
    import sympy; from sympy.matrices.normalforms import smith_normal_form
    C = sympy.Matrix(invariants.integerCartanMatrix(A)); S = smith_normal_form(C + C.T, domain=sympy.ZZ)
    return sorted(abs(int(S[i, i])) for i in range(N))
N = int(sys.argv[1]); D = int(sys.argv[2]); ids = {}; done = set()
for f in sorted(glob.glob(HERE + 'skeptic_census_%d_*.jsonl' % N)):
    for l in list(open(f))[1:]:
        r = json.loads(l); A = TJ.deser(r['parent']); a = (repr(fingerprint.canonicalKey(A)), )
        i = ids.setdefault(a, len(ids)); lines = ''
        if r['cross'] and D and i not in done:
            done.add(i); got = []
            with contextlib.redirect_stdout(io.StringIO()):
                for X, back in ((child(A, r['v']), r['path'][-1][0] == 'R'), (op(child(A, r['v'])), r['path'][-1][0] == 'F')):
                    # the stored parent of an R step is already the opposite: `back` = X is the opposite of the true child (referee, round 169)
                    g = []; search.mutationSearchDepthFirst(copy.deepcopy(X), D, printOutput=False, collected=g, visited=fingerprint.Visited(), refuseNonTilting=True)
                    got += [name(op(x[0]) if back else x[0]) for x in g]
            lines = sorted(set(got))[:6]
        print(f[-8:-6], r['lna'], ' '.join(r['path']), 'J', r['J'], r['s0'], '->', r['s1'], 'parent type', i, 'arrows', len(r['parent']['arrows']), lines, 'sympy', *([x for x in sym(X) if x > 1] for X in (A, child(A, r['v']))) if r['cross'] else '', flush=True)
