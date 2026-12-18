#!/bin/sh
# 5 alternating repeats of the no-simulator timing runs; one line per run: bits variant rep cpu_ns_per_step wall_ns_per_step
: > time_reps.txt
for rep in 1 2 3 4 5; do
 for b in 24 28 32 36; do
  for v in 0 1; do
   if [ $((rep % 2)) -eq 0 ]; then vv=$((1-v)); else vv=$v; fi
   line=$(./dprho $b 3 60 20261218 $vv 0 2>&1 >/dev/null)
   cpu=$(echo "$line" | sed 's/.* ns\/step \([0-9.]*\) wall.*/\1/'); wall=$(echo "$line" | sed 's/.*wall_ns\/step \([0-9.]*\) mem.*/\1/')
   echo "$b $vv $rep $cpu $wall" >> time_reps.txt
  done
 done
done
