#!/bin/zsh
# usage: job.sh ESCR VARIANT FIRST LAST  (J=256, window lags 2-4, W=16, DB by size rule, cap 40*2^DB steps without DP)
cd "$(dirname "$0")"
ESCR=$1 ./rho16 instances.txt $3 $4 $2 8 4 16 out/e$1_v$2_$3.txt
