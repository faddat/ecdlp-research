#!/bin/zsh
# usage: job.sh NJL DB FIRST LAST -> out/r_NJL_DB_FIRST.txt ; negation walk, window L=12, random different jump escape, W=64, cap 30 sqrt(r) additions
cd "$(dirname "$0")"
DBO=$2 CAPX=30 ./rho13 instances.txt $3 $4 1 $1 12 64 out/r_$1_$2_$3.txt
