#!/bin/bash
# Round 157 toolsmith: E-392's 16 ball shards with J beside the certificate (4 at a time, each under 10 min).
# usage (repo root): bash workshop/rounds/157/toolsmith_d4j_shards.sh 10   (or 11)
n=$1; if [ "$n" = 10 ]; then nr=400; st=50; else nr=200; st=25; fi
for lo in $(seq 0 $st $((nr - st))); do
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py ball $n $nr 155 $lo $((lo + st)) \
    > workshop/rounds/157/toolsmith_d4j_n${n}_$lo.out 2>&1 &
  if (( (lo / st) % 4 == 3 )); then wait; fi
done
wait
