#!/bin/zsh
# usage: go.sh SBITS FIRST LAST   (class walk, J=256, window L=4, W=64; SBITS=0 = full coefficients; CAPX caps a run at 100 sqrt(r) additions)
cd "$(dirname "$0")"
SBITS=$1 LWIN=4 CAPX=100 ./rho6 instances.txt $2 $3 1 8 1 64 out/res_s$1_$2.txt
echo done > out/fin_s$1_$2.flag
