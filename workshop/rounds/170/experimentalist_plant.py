"""Round 170 experimentalist, answer to the referee: planted errors for experimentalist_exactlat.py `exact` that can fail either
way.  The enumeration bound is multiplied by k on the 20 within-quipu controls (truth YES); a NO is then a false NO.
Also prints the diagonal of S: it is 2, so a solution column has M(x) >= S(x,x) = 2 and k = 1/2 was vacuous.
usage (repo root): timeout 10m .venv/bin/python -W ignore workshop/rounds/170/experimentalist_plant.py
"""
import time, collections
import experimentalist_exactlat as E
KS = [E.F(1), E.F(999, 1000), E.F(995, 1000), E.F(99, 100)]
tally = collections.Counter(); diag = set()
for N, size, a, b, a2, A, B, A2, cls in E.rows():
    t = time.time(); diag |= {A2.S[i][i] for i in range(N)}; res = []
    for k in KS:
        y = E.exact(A, A2, k)["yes"]; res.append("YES" if y else "no"); tally[(str(k), y)] += 1
    print(f"N={N} size={size} a={E.dig(a)} a2={E.dig(a2)} " + " ".join(f"{float(k)}:{r}" for k, r in zip(KS, res)) + f" {time.time() - t:.1f}s", flush=True)
print("diagonal entries of S on the a2 side:", sorted(map(int, diag)))
for k in KS: print(f"SUMMARY bound x {float(k)}: still YES {tally[(str(k), True)]}, false NO {tally[(str(k), False)]}")
