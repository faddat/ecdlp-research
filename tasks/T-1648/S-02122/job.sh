#!/bin/zsh
# usage: job.sh NJL FIRST LAST -> out/r_NJL_FIRST.txt ; order-6 class walk, window L=12, random different jump escape, W=64, DB fixed by formula (9 at 44 bits), cap 40 sqrt(r)
cd "$(dirname "$0")"
LWIN=12 CAPX=40 ./rho14 inst_all.txt $2 $3 1 $1 1 64 out/r_$1_$2.txt
