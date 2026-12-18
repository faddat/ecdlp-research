#!/bin/zsh
cd "$(dirname "$0")"
nj=$1
for rg in "0 100" "200 300" "400 500"; do
  CAPX=100 ./rho4 instances.txt ${=rg} 0 $nj 1 64 out_$nj.txt
done
echo done > fin_$nj.flag
