#!/bin/zsh
# usage: job.sh DB FIRST LAST -> out/r_DB_FIRST.txt ; negation walk J=256, window L=16, random different jump escape, cap 30 sqrt(r) additions
cd "$(dirname "$0")"
DBO=$1 CAPX=30 ./rho13 instances.txt $2 $3 1 8 16 64 out/r_$1_$2.txt
