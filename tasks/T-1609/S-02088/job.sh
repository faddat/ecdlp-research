#!/bin/zsh
# usage: job.sh RULE FIRST LAST -> out/r_RULE_FIRST.txt ; J=256, window lags 2-4, cap 30 sqrt(r) additions
cd "$(dirname "$0")"
ESCR=$1 CAPX=30 ./rho10 instances.txt $2 $3 1 8 4 64 out/r_$1_$2.txt
