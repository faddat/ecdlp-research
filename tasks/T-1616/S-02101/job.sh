#!/bin/zsh
# usage: job.sh RULE NJL FIRST LAST  (RULE 1 random different jump, 2 index+1); class walk, W=64, lags 2-4, cap 16 sqrt(r) additions
cd "$(dirname "$0")"
LWIN=4 CAPX=16 ./rho12 inst_all.txt $3 $4 1 $2 $1 64 out/r_$1_$2_$3.txt
