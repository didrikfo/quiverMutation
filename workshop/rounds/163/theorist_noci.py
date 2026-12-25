"""Round 163 theorist: can a codim-2 graded CI with Serre functor (1)[1] be a model?  Its operators are chi : id -> nu^{-d}[d+2], and on every
S != 0 some chi has no zero power, which forces 1 + 2/d in [s_min, s_max] (theorist.md, Corollary N).  Prints, for each simple S, the integers d
in that range with Hom(nu^{ad} S[-a(d+2)], S) != 0 for a = 1..3.  An empty list at one S excludes the model.
usage (repo root): timeout 5m .venv/bin/python workshop/rounds/163/theorist_noci.py REL p1,q1 p2,q2 [prime, default 2^31-1]"""
import sys, math
src = open("workshop/rounds/163/theorist_cert.py").read().split('\nif __name__ == "__main__":')[0]
exec(compile(src, "theorist_cert", "exec"))
if len(sys.argv) > 4: NU["P"] = int(sys.argv[4])
rel = sys.argv[1]; s = sorted(Fr(int(x.split(",")[1]), int(x.split(",")[0])) for x in sys.argv[2:4])
lo, hi = math.ceil(2 / (s[1] - 1)), math.floor(2 / (s[0] - 1))
alg = NU["Alg"](rel); NU["ALG"] = alg; NU["NV"] = alg.n; res = {}
for i in range(1, alg.n + 1):
    X = NU["minimise"](NU["replace"](NU["stalk"]((i, i)), alg)); pw = {0: X}
    for k in range(1, 3 * hi + 1): pw[k] = NU["nu"](pw[k - 1])
    res[i] = [d for d in range(lo, hi + 1) if all(hom0(shift(pw[a * d], -a * (d + 2)), X)[2] for a in (1, 2, 3))]
print(("" if len(sys.argv) < 5 else "F_%d " % NU["P"]) + "REL %s d in [%d, %d]: %s -> %s" % (rel, lo, hi, res, "MODEL EXCLUDED at S" + str([i for i in res if not res[i]]) if any(not v for v in res.values()) else "not excluded"), flush=True)
