"""Round 165 theorist (revision): theorist_twist.py over another field.  usage (repo root): timeout 10m .venv/bin/python workshop/rounds/165/theorist_twistp.py PRIME|Q STRING(,-sep) E p1,q1
Same code (theorist_twist.py, theorist_sk.py), other field; Q = exact fractions, a full basis of every Hom^* (no random coefficients except in the isomorphism test)."""
import sys, numpy as np
f, rest = sys.argv[1], sys.argv[2:]; sys.path.insert(0, "workshop/rounds/163"); sys.argv = ["x"] + (["--Q"] if f == "Q" else []); import theorist_sk as K
if f != "Q": K.p = int(f)
src = open("workshop/rounds/165/theorist_twist.py").read().replace("M % K.p", "K.red(M)").replace("dtype=np.int64", "dtype=K.DT")
assert "% K.p" not in src
print("field", f, end="  "); sys.argv = ["x"] + rest; exec(compile(src, "theorist_twist.py", "exec"))
