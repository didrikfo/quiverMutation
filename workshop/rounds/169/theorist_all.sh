#!/bin/bash
# Round 169 theorist: every run behind theorist.md. usage (repo root): bash workshop/rounds/169/theorist_all.sh > workshop/rounds/169/theorist_all.out
H="timeout 9m .venv/bin/python workshop/rounds/169/theorist_half.py"; K="timeout 9m .venv/bin/python workshop/rounds/169/theorist_k2.py"; Z="timeout 9m .venv/bin/python workshop/rounds/169/theorist_zeta.py"
A="3333333333330 16,18 9,10 8,9"; B="8888888000000 16,18 9,10 8,9"; C="444444444400 12,14 11,13 6,7"; D="666666660000 12,14 11,13 6,7"; E="555555555000 12,14 5,6 6,7"
echo "== 1. the frozen table, F_P"
$H $A 8,9,16,18 250; $H $B 8,9,16,18 250; $H $C 6,11,12,22 250; $H $D 6,11,12,22 250; $H $E 5,6,10,12 250
$H 777777700000 7,8 9,10 7,8 7,9,14,18 150; $H 777777700000 9,10 7,8 9,10 7,9,14,18 150
echo "== 2. second prime, second seed"
$H $A 8,9,16,18 60 --prime 32003 --seed 2; $H $C 6,11,12,22 60 --prime 32003 --seed 2; $H $E 5,6,10,12 60 --prime 32003 --seed 2
echo "== 3. control: zero map in place of f"
$H $B 8,9,16,18 0 --plant=zero; $H $D 6,11,12,22 0 --plant=zero
echo "== 4. T'K_2(X) ~ K_2(X) on uniserials"
$K $A 8,9,16,18 0; $K $B 8,9,16,18 0; $K $C 6,11,12,22 0; $K $D 6,11,12,22 0; $K $E 5,6,10,12 0
echo "== 5. f.T'f against zeta_X at the projectives"
$Z $A; $Z $B; $Z $C; $Z $D
echo "== 6. hypotheses of Proposition P on the samples of 1"
for a in "$C" "$D"; do timeout 9m .venv/bin/python workshop/rounds/169/theorist_prop.py $a 6,11,12,22 250; done
