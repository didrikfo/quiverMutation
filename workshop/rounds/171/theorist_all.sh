# Round 171 theorist, everything; repo root; about 7 min at most (measured: 2 min 15 s, then 4 min for the shapes), no command over 3 min
B="timeout 10m .venv/bin/python workshop/rounds/171/theorist_bimod.py"; R="timeout 10m .venv/bin/python workshop/rounds/171/theorist_rowb.py"
echo "== T'K_2 ~ K_2 as bimodules"
for p in 32003 1000003 2147483647; do for r in 444444444400 666666660000; do $B $r 11,13 6,7 --prime $p; done; done
for r in 3333333333330 8888888000000; do $B $r 9,10 8,9; done
echo "== controls"
$B 555555555000 5,6 6,7; $B 444444444400 11,13 6,8; $B 444444444400 11,13 3,3; $B 444444444400 11,13 5,6; $B 444444444400 12,14 6,7
for s in zero sign; do $B 444444444400 11,13 6,7 --plant=$s; done
echo "== row b and two-way"
for r in 444444444400 666666660000; do $R $r 250 --seed 5; $R $r 60 --seed 6 --prime 32003; done
$R 444444444400 20 --seed 5 --plant=zero
echo "== shapes of a"; for r in 444444444400 666666660000; do timeout 10m .venv/bin/python workshop/rounds/171/theorist_shapes.py $r 800 --seed 7; done
