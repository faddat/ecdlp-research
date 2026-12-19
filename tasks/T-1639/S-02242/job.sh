#!/bin/zsh
# usage: job.sh NJL FIRST LAST -> out/r_NJL_FIRST.txt ; negation walk, escape index+1 (ESCR=1), lags 2-4, W=64, cap 30 sqrt(r) additions
cd "$(dirname "$0")"
ESCR=1 CAPX=30 ./rho10 instances.txt $2 $3 1 $1 4 64 out/r_$1_$2.txt
