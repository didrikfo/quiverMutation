#!/bin/bash
# Round 157 toolsmith: n = 12 key-kept steps, depth D (default 4), 94 balls (47 LNAs x root/dual) in 8 shards of 12, 4 at a time.
# usage (repo root): bash workshop/rounds/157/toolsmith_d4j_n12.sh 4
D=${1:-4}
for lo in 0 12 24 36 48 60 72 84; do
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py n12 $D $lo $((lo + 12)) \
    > workshop/rounds/157/toolsmith_d4j_n12_d${D}_$lo.out 2>&1 &
  if [ $lo = 36 ]; then wait; fi
done
wait
