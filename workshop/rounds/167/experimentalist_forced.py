"""Round 167: on the known-NO pairs tied on h, does any product cell have a nonzero target, and does any column h(k) hold two degrees?
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/167/experimentalist_forced.py"""
import re, sys, itertools
sys.path.insert(0, 'workshop/rounds/167'); import experimentalist_prod as E
from quivermutation import coxeterTables as ct, freeMoves
X = E.X; D = 'workshop/rounds/167/experimentalist_prod_'
for f, pat in (('cand', r'\] (\d+) \[\d+\] (\d+) NO-PAIR h\S+ same'), ('f055', r'size=\d+ (\d+) (\d+) CROSS h\S+ same')):
    W = re.findall(pat, open(D + f + '.out').read()); names = sorted({w for p in W for w in p}); cells = multi = 0; low = []
    for w in names:
        L = X.alg(w); h = X.dims(L, 7); cells += len(E.prod(L, 6)); multi += any(len(h[-a]) > 1 for a in range(1, 7))
    print(f, len(W), 'tied pairs,', len(names), 'LNAs; product cells with nonzero target (a+b<=6):', cells, '; LNAs with a several-degree column (k>=-6):', multi, flush=True)
for N in (8, 9, 10):
    keys = ct.lnaKeys(N); reps = sorted(min(map(tuple, o)) for o in freeMoves.derivedOrbits(N, free=True, edges=True, doubles=True)[1].values())
    H = {r: X.dims(X.LNA(r, N), 4) for r in reps}
    for W in (2, 3):
        T = [(a, b) for a, b in itertools.combinations(reps, 2) if keys[a] != keys[b] and all(H[a][-k] == H[b][-k] for k in range(1, W + 1))]
        c = sum(any(E.prod(X.LNA(r, N), W) for r in p) for p in T)
        print('ties', N, 'W', W, len(T), 'pairs; with a nonzero target:', c, '; several-degree:', sum(any(len(H[a][-k]) > 1 for k in range(1, W + 1)) for a, b in T), flush=True)
