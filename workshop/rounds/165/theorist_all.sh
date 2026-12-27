#!/bin/bash
# Round 165 theorist: everything in theorist.md.  usage (repo root): bash workshop/rounds/165/theorist_all.sh DIR   (DIR: scratch directory for lists and JSON; about 55 min on 4 cores)
D=$1; W=workshop/rounds/165; P="timeout 10m .venv/bin/python"
for n in 7 8 9 10 11 12 13; do $P $W/theorist_k0sel.py $n $D/k$n.txt; done
$P $W/theorist_scan.py $D/k10.txt $D/s10.json --multi
for i in 0 1 2 3; do $P $W/theorist_scan.py $D/k11.txt $D/s11_$i.json --multi --shard $i/4 & done; wait
for i in 0 1 2; do $P $W/theorist_scan.py $D/k12.txt $D/s12_$i.json --multi --first --sample 600 --shard $i/3 & done; wait
.venv/bin/python - $D <<X
import random, collections, sys
D = sys.argv[1]; g = collections.defaultdict(list); L = open(D + "/k13.txt").readlines()
for l in L:
    if l.split()[1].count(",") == 1: g[l.split()[1]].append(l)
r = random.Random(165); out = []
for k in sorted(g): out += r.sample(g[k], min(24, len(g[k])))
r.shuffle(out); open(D + "/k13_s.txt", "w").writelines(out)
open(D + "/k13_3.txt", "w").writelines(l for l in L if l.split()[1].count(",") == 2)
open(D + "/k13_1216.txt", "w").writelines(l for l in L if l.split()[1] == "12,16")
X
for i in 0 1 2; do $P $W/theorist_scan.py $D/k13_s.txt $D/s13_$i.json --multi --first --shard $i/3 & done; wait
$P $W/theorist_scan.py $D/k13_3.txt $D/s133.json --multi --sample 12
for i in 0 1; do $P $W/theorist_scan.py $D/k10.txt $D/oa$i.json --one --shard $i/2 & done; wait
for n in 7 8 9; do $P $W/theorist_scan.py $D/k$n.txt $D/o$n.json --one --sample 200 & done; wait
for n in 11 12 13; do $P $W/theorist_scan.py $D/k$n.txt $D/o$n.json --one --sample 100 & done; wait
$P $W/theorist_sum.py $D/s11_?.json          # and the other JSON files likewise: theorist_scan.out
shuf -n 12 --random-source=<(yes) $D/k13_3.txt > $D/t3.txt
$P $W/theorist_tower.py $D/t3.txt 3,4 4,5 5,6 -D 2
$P $W/theorist_tower.py $D/k13_1216.txt 2,2 6,7 8,11 -D 2
$P $W/theorist_tower.py 8,8,8,8,8,8,8,8,0,0,0,0,0,0 7,8 12,14 -D 2          # NO control N_16(8)
for a in "8,8,8,8,8,8,8,0,0,0,0,0,0 2 9,10" "8,8,8,8,8,8,8,0,0,0,0,0,0 2 8,9" "3,3,3,3,3,3,3,3,3,3,3,3,0 all 9,10" "4,4,4,4,4,4,4,4,4,4,0,0 all 12,14" "6,6,6,6,6,6,6,6,0,0,0,0 all 12,14" "5,5,5,5,5,5,5,5,5,0,0,0 all 6,7"; do $P $W/theorist_twist.py $a; done
for a in "3,0,3,3,0,2,3,0 10" "3,3,0,3,3,0,3,0 10" "3,0,0,3,3,0,0,3,0 12" "3,4,5,0,4,0,3,0 18" "5,0,5,0,5,0,0,0 18"; do $P $W/theorist_oneidx.py $a; done
# revision: full scans (no --first) at n = 12, 13; coverage of the pair case; Theorem T's hypothesis over Q
awk '$2 ~ /^[0-9]+,[0-9]+$/' $D/k13.txt > $D/k13two.txt
for i in 0 1 2 3; do $P $W/theorist_scan.py $D/k12.txt $D/n12_$i.json --multi --sample 400 --seed 1651 --shard $i/4 --cap 520 & done; wait
for i in 0 1 2 3; do $P $W/theorist_scan.py $D/k13two.txt $D/n13_$i.json --multi --sample 400 --seed 1651 --shard $i/4 --cap 480 & done; wait
$P $W/theorist_scan.py $D/k13_1216.txt $D/n1216.json --multi
for f in s10 s11_? n12_? n13_? n1216 s133; do $P $W/theorist_cover.py count $D/$f.json; done
$P $W/theorist_cover.py retry $D/s11_?.json; $P $W/theorist_cover.py f061
for a in "8,8,8,8,8,8,8,0,0,0,0,0,0 2 9,10" "8,8,8,8,8,8,8,0,0,0,0,0,0 2 8,9" "3,3,3,3,3,3,3,3,3,3,3,3,0 1-2 9,10" "4,4,4,4,4,4,4,4,4,4,0,0 2 12,14" "6,6,6,6,6,6,6,6,0,0,0,0 2 12,14" "5,5,5,5,5,5,5,5,5,0,0,0 2 6,7"; do $P $W/theorist_twistp.py Q $a; done
