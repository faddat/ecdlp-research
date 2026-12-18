#!/bin/zsh
# usage: job.sh ESC NJL FIRST LAST (ESC 1 random different jump, 2 index+1); G6 class walk (variant 1), W=64, lags 2-4, cap 16 sqrt(r) additions
cd "$(dirname "$0")"
LWIN=4 CAPX=16 ./rho12 instances.txt $3 $4 1 $2 $1 64 out/r_$1_$2_$3.txt
