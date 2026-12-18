#!/bin/zsh
# usage: go.sh NJL LWIN FIRST LAST TAG   (class walk variant 1, escape on, W=64; CAPX caps a run at 60 sqrt(r) additions)
cd "$(dirname "$0")"
LWIN=$2 CAPX=60 ./rho5 inst_all.txt $3 $4 1 $1 1 64 out/res_$5.txt
echo done > out/fin_$5.flag
