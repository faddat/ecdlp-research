#!/bin/sh
# usage: run_all.sh  -> results_*.jsonl
for b in 24 28 32 36; do for v in 0 1; do
  ./dprho $b 3 60 20261218 $v 1 > res_sim_${b}_${v}.jsonl 2> res_sim_${b}_${v}.err
  ./dprho $b 3 60 20261218 $v 0 > res_time_${b}_${v}.jsonl 2> res_time_${b}_${v}.err
done; done
for b in 32 36; do for d in 1 2 4 6; do for v in 0 1; do
  ./dprho $b $d 50 777 $v 1 > res_sweep_${b}_${d}_${v}.jsonl 2> res_sweep_${b}_${d}_${v}.err
done; done; done
