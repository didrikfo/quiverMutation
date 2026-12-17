#!/bin/bash
# Round 157 toolsmith: n = 12 key-kept steps at depth 5, 14-class only (SNF tail (1,1,20); 28 balls), 7 shards of 4, 4 at a time.
# usage (repo root): bash workshop/rounds/157/toolsmith_d4j_n12d5.sh
for lo in 0 4 8 12 16 20 24; do
  timeout 10m .venv/bin/python -W ignore workshop/rounds/157/toolsmith_d4j.py n12 5 $lo $((lo + 4)) --tail 20 \
    > workshop/rounds/157/toolsmith_d4j_n12_d5t20_$lo.out 2>&1 &
  if [ $lo = 12 ]; then wait; fi
done
wait
