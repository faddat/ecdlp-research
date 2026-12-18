#!/bin/zsh
# usage: job.sh RULE FIRST LAST  (RULE 1 random different jump, 2 index+1); class walk, J=64, lags 2-4, cap 30 sqrt(r/6) additions
cd "$(dirname "$0")"
LWIN=4 CAPX=12.2474 ./rho11 inst_all.txt $2 $3 1 6 $1 64 out/r_$1_$2.txt
