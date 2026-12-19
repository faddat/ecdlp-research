#!/bin/zsh
# usage: job.sh J DB FIRST LAST : order-6 class walk (variant 1) on j=0 curves, random different jump escape (esc 1), window lags 2-4, W=64, global cap 30 sqrt(r)
cd "$(dirname "$0")"
DBO=$2 LWIN=4 CAPX=30 ./rho18 instances.txt $3 $4 1 $1 1 64 out/o6_J$1_DB$2_$3.txt
