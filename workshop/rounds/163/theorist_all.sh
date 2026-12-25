#!/bin/bash
# Round 163 theorist: every table row of theorist.md. usage (repo root): bash workshop/rounds/163/theorist_all.sh > workshop/rounds/163/theorist_cert.out
S="timeout 9m .venv/bin/python workshop/rounds/163/theorist_cert.py"
echo "== A. certificates, both orders, both directions"
while read rel a b; do for o in "$a $b" "$b $a"; do $S $rel $o; $S $rel $o --back; done; done <<X
555555555000 5,6 12,14
3333333333330 16,18 18,20
8888888000000 8,9 9,10
777777700000 7,8 9,10
77777777700000 12,14 7,8
666666666660000 4,5 18,22
0033440400 5,6 9,10
00334403330 5,6 7,8
0044055000 5,6 9,10
X
echo "== B. constants against k <= 60"
$S 555555555000 5,6 12,14 --env 60
$S 555555555000 12,14 5,6 --env 60
$S 8888888000000 9,10 8,9 --env 60
$S 777777700000 7,8 9,10 --env 60
$S 77777777700000 12,14 7,8 --back --env 60
$S 666666666660000 18,22 4,5 --env 60
$S 0033440400 5,6 9,10 --env 60
$S 00334403330 5,6 7,8 --env 60
$S 0044055000 5,6 9,10 --env 60
echo "== C. NO controls: zero map, wrong pairs, N_16(8)"
for o in "5,6 12,14 --plant=zero" "12,14 5,6 --plant=zero" "5,6 5,6" "12,14 12,14" "5,6 9,10" "5,6 12,15" "5,7 12,14"; do $S 555555555000 $o; done
$S 88888888000000 12,14 7,8; $S 88888888000000 12,14 7,8 --back
echo "== D. other primes (tries 40)"
for p in 2 3 1000003; do
$S 555555555000 5,6 12,14 --prime $p --tries 40
$S 777777700000 7,8 9,10 --prime $p --tries 40
$S 77777777700000 12,14 7,8 --back --prime $p --tries 40
$S 666666666660000 18,22 4,5 --prime $p --tries 40
$S 0033440400 5,6 9,10 --prime $p --tries 40
$S 00334403330 5,6 7,8 --prime $p --tries 40
$S 0044055000 5,6 9,10 --prime $p --tries 40
done
echo "== E. N_15(3) constants (added in the response to the referee)"
$S 3333333333330 16,18 18,20 --env 60
