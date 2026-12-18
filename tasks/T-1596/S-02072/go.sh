#!/bin/zsh
# usage: go.sh NJL FIRST LAST   (negation-map walk, W=64, escape lags 2-4 with a random different jump, CAPX=30 sqrt(r) additions cap)
cd "$(dirname "$0")"
CAPX=30 ./rho8 instances.txt $2 $3 1 $1 1 64 out/res_j$1_$2.txt
echo done > out/fin_j$1_$2.flag
