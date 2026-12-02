"""Round 143 referee items 1 and 3.  Usage: experimentalist_rows.py ORIG.jsonl NEW.jsonl [NEW.jsonl ..]
(1) per shard idx: is the reached set (and each recorded sequence) of the new run identical to ORIG's?
(3) for the union of ORIG's reached LNAs: relations, overlap, runs linked by overlap >= 2 (round 133's
    definition, rounds/133/experimentalist_runpair.py), and the three predicates of the submission's sentence:
    G2  some consecutive pair (s,x)(s+2,y) with overlap s+x-(s+2) = 2      (gap-2 overlap-2 pair)
    R44 some consecutive pair inside a run with lengths (4,4) or (4,5)      ((4,4)/(4,5) run)
    T33 some run of exactly three relations containing a gap-1 (3,3) pair  (E-343's lowering category)"""
import sys, json
sys.path.insert(0, "workshop/rounds/133")
from experimentalist_runpair import runs, has33
from quivermutation import overlap as ov, lnaMoves as lm

def load(fs):
    d = {}
    for f in fs:
        for line in open(f):
            if line.startswith("{"):
                x = json.loads(line); d[x["idx"]] = x
    return d

orig, new = load(sys.argv[1:2]), load(sys.argv[2:])
same_set = sum(set(orig[i]["reached"]) == set(new[i]["reached"]) for i in orig if i in new)
same_seq = sum(orig[i]["reached"] == new[i]["reached"] for i in orig if i in new)
print(f"shards orig {len(orig)} new {len(new)}; identical reached set {same_set}, identical sets+sequences {same_seq}")
print("new run shard secs:", sorted(x["secs"] for x in new.values()), "sum", round(sum(x["secs"] for x in new.values()), 1))

names = sorted({n for x in orig.values() for n in x["reached"]})
print("LNA | ov | relations (start,len) | runs (len) | G2 R44 T33")
cnt = [0, 0, 0, 0]
for n in names:
    r = [int(c) for c in n]; rel = lm.relationsOf(r); rs = runs(rel)
    g2 = any(s2 == s + 2 and x == 4 for (s, x), (s2, y) in zip(rel, rel[1:]))
    r44 = any(any((p[1], q[1]) in ((4, 4), (4, 5)) for p, q in zip(run, run[1:])) for run in rs)
    t33 = any(len(run) == 3 and has33(run) for run in rs)
    cnt[0] += g2; cnt[1] += r44; cnt[2] += t33; cnt[3] += (g2 or r44)
    print(n, "|", ov.maxOverlap(r), "|", rel, "|", [len(x) for x in rs], "|", int(g2), int(r44), int(t33))
print(f"rows {len(names)}: G2 {cnt[0]}, R44 {cnt[1]}, G2 or R44 {cnt[3]}, T33 {cnt[2]}")
