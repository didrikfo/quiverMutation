"""Round 149 (toolsmith), T10 / F-057 / H-023 (E-376 exit replay).

modes (repository root):
  find NAME SIDE D     re-walk round 147's flag-OFF ball (same walk, same visitor rules as 147/toolsmith_t10d12.py `ball`)
                       and record, for every cross-SNF node, the mutation path that first reached it; writes
                       workshop/rounds/149/toolsmith_exit_paths.jsonl (one line per cross node). ~5 min at D = 7.
  replay               for every recorded path: replay it from the LNA root with `theorist_jsilt.child_of` (library
                       quiverMutationAtVertex + reducePathAlgebra), check the end node's canonicalKey equals the recorded
                       one, and run round 129's Hom-complex test (theorist_jsilt.test: J, isTiltingAtVertex, H[m] =
                       dim Hom(T, T[m]) for m = -2,-1,1,2, approximation, End0 vs child Cartan) on EVERY step; also the SNF
                       tail before/after each step.
usage: timeout 10m .venv/bin/python -W ignore workshop/rounds/149/toolsmith_exit.py find 3040500030 root 7
"""
import sys, os, json, time, copy, warnings
sys.path.insert(0, '.'); sys.path.insert(0, 'workshop/rounds/141'); sys.path.insert(0, 'workshop/rounds/147')
sys.path.insert(0, 'workshop/rounds/129')
warnings.simplefilter('ignore')
import toolsmith_t10d12 as t147          # installs the Cartan memo (no verdict change, E-376)
import experimentalist_h032 as e141
from quivermutation import search, pathAlgebra, fingerprint, procedure
from quivermutation import nakayama as nk

PATHS = 'workshop/rounds/149/toolsmith_exit_paths.jsonl'

def find(name, side, D):
    L = nk.LinearNakayamaAlgebra.fromClassName(name)
    s = pathAlgebra.dualPathAlgebra(L) if side == 'dual' else L
    snf0 = e141.snfOf(L); keys = {}; cross = []; t0 = time.time()
    def visit(A, path):
        B = pathAlgebra.dualPathAlgebra(A) if side == 'dual' else A
        k = fingerprint.canonicalKey(B)
        if k is None or k in keys: return
        snf = e141.snfOf(A); keys[k] = snf == snf0
        if snf != snf0:
            rec = dict(name=name, side=side, D=D, path=['F%d' % v for v in path], depth=len(path), snf=list(snf[-3:]),
                       root_snf=list(snf0[-3:]), key=repr(k),
                       arrows=sorted([list(e) for e in A.quiver.edges(keys=True)], key=repr),
                       rels=[sorted([[list(map(list, p)), str(c)] for p, c in r.items()], key=repr) for r in procedure.relationsFrom(A)])
            cross.append(rec); print(json.dumps({x: rec[x] for x in ('name', 'side', 'path', 'snf', 'root_snf')}), flush=True)
    search.mutationSearchDepthFirst(copy.deepcopy(s), D, printOutput=False, visitor=visit, visited=fingerprint.Visited(),
                                    refuseNonTilting=False)
    print('%s %s D%d flag off: nodes %d cross %d secs %.0f' % (name, side, D, len(keys), len(cross), time.time() - t0))
    with open(PATHS, 'a') as f:
        for r in cross: f.write(json.dumps(r) + '\n')

def replay():
    import theorist_jsilt as J
    sys.path.insert(0, 'workshop/rounds/149'); import toolsmith_si as S
    from quivermutation import mutation
    seen = set()
    for line in open(PATHS):
        r = json.loads(line)
        if (r['name'], r['side'], tuple(r['path'])) in seen: continue
        seen.add((r['name'], r['side'], tuple(r['path'])))
        X = nk.LinearNakayamaAlgebra.fromClassName(r['name'])
        if r['side'] == 'dual': X = pathAlgebra.dualPathAlgebra(X)
        print('== %s %s path %s (recorded SNF tail %s, root %s)' % (r['name'], r['side'], ' '.join(r['path']), r['snf'], r['root_snf']))
        for d, st in enumerate(r['path'], 1):
            k = int(st[1:])
            assert mutation.mutationIsPossibleAtVertex(X, k)
            ch = J.child_of(X, k); t0 = time.time()
            res = J.test(X, k, ch)
            print('  d%d %-4s SNF %s -> %s  ' % (d, st, e141.snfOf(X)[-3:], e141.snfOf(ch)[-3:]), end='')
            J.show('', res); f = S.fosse(X, k)
            print('      own engine (149/toolsmith_si.py): J %d S_i %d dim e_kLe_k %d (%.0f s)' % (f['J'], f['S'], f['eii'], time.time() - t0), flush=True)
            if d == len(r['path']):   # the exit step: End(T) certificate (149/toolsmith_si.py certify)
                c = S.certify(X, k, ch)
                print('      certify(exit step): certified %s (J %d S %d) End^0(T) vs child: %s, vs child^op: %s, nonassoc %d' % (
                    c['certified'], c['J'], c['S'], c['iso'], c['iso_opp'].split(':')[0], c['nonassoc']), flush=True)
            X = ch
        B =pathAlgebra.dualPathAlgebra(X) if r['side'] == 'dual' else X
        print('  end node canonicalKey == recorded:', repr(fingerprint.canonicalKey(B)) == r['key'])

if __name__ == '__main__':
    A = sys.argv[1:]
    if A[0] == 'find': find(A[1], A[2], int(A[3]))
    elif A[0] == 'replay': replay()
