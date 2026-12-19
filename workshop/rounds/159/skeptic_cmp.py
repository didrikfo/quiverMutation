"""Round 159 skeptic: compare skeptic_nu3.py (repetitive-algebra nu) with the recorded nu-code first returns.
Reads a recorded maverick_tau output (lines "returns (a, b) first (p,q) = (P, Q)": nu^P U_[a,b] ~ U[Q], computed by
the termwise-nu + cone code of rounds/135, k <= m) and recomputes every uniserial with skeptic_nu3 (J = 320 Omega
steps, i.e. first returns with P + Q <= 320). Reports the returning sets and (P, Q) object by object.
Usage (repo root): timeout 10m .venv/bin/python workshop/rounds/159/skeptic_cmp.py REL RECORDED_OUT [--prime p]"""
import sys, re, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import skeptic_nu3 as S

a = sys.argv[1:]
if '--prime' in a: i = a.index('--prime'); S.PR = int(a[i + 1]); del a[i:i + 2]
rel, rec = a[0], a[1]
want = {}
for line in open(rec):
    m = re.search(r"returns \((\d+), (\d+)\) first \(p,q\) = \((\d+), (\d+)\)", line)
    if m: x, y, p, q = map(int, m.groups()); want[(x, y)] = (p, q)
alg = S.Alg(rel); t0 = time.time(); got = {}
for name, x, y in S.objects(alg, 'U'):
    r, j, peak, why = S.first_return(alg, x, y, 320, 4000)
    if r: got[(x, y)] = r
agree = sum(1 for k in want if got.get(k) == want[k])
only_rec = sorted(k for k in want if k not in got); only_me = sorted(k for k in got if k not in want)
diff = sorted(k for k in want if k in got and got[k] != want[k])
print(f"{rel} p={S.PR}: recorded {len(want)} returning uniserials, nu3 {len(got)}; agree object-by-object {agree}; "
      f"only recorded {only_rec}; only nu3 {only_me}; different (p,q) {[(k, want[k], got[k]) for k in diff]}  [{time.time()-t0:.0f}s]")
print("  nu3 returns: " + " ".join(f"{x}-{y}:{c},{d}" for (x, y), (c, d) in sorted(got.items())))
